"""Full-residue template model (plan §2.1, §4.2): every heavy atom of each template slot, and
matching of designed residue atoms onto them.

``extract_slot_backbones`` (``app.services.structures``) reads only the validated backbone; local
rebuild also needs the side chains of the residues it keeps.

Residue and atom names are **not** trusted to identify chemistry (decision Q17): PEP-EDIT monomers
carry PDB names that often differ from the Chemical Component Dictionary, or reuse CCD codes of other
compounds. Matching is done on the element + connectivity graph and checked against the template
geometry (stereocentres, planarity); names only break ties between symmetric matches.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Tuple

from rdkit import Chem

from app.lib.embedding.validate import graph_stereo
from app.services.structures import (
    _chain_id,
    _read_structure,
    _residue_index,
)

XYZ = Tuple[float, float, float]

BACKBONE_NAMES = ("N", "CA", "C", "O")
TERMINAL_NAMES = ("OXT",)

# Same residue under another name (selenomethionine, force-field protonation variants). Used only to
# label reports and for backbone-only template residues; never to decide that two residues are the same.
RESNAME_ALIASES: Dict[str, str] = {
    "MSE": "MET",
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS",
    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS",
}

_BOND_SLACK = 0.45  # Å added to the sum of covalent radii when inferring template bonds
_PT = Chem.GetPeriodicTable()


def normalize_resname(name: Optional[str]) -> str:
    name = (name or "").strip().upper()
    return RESNAME_ALIASES.get(name, name)


@dataclass
class TemplateResidue:
    chain_id: str
    resid: int
    icode: str
    resname: str
    observed: bool
    atoms: Dict[str, XYZ] = field(default_factory=dict)       # heavy atoms by PDB name
    elements: Dict[str, str] = field(default_factory=dict)    # PDB name -> element symbol
    chirality: Optional[str] = None
    break_before: bool = False

    @property
    def label(self) -> str:
        return f"{self.chain_id}:{self.resname}{self.resid}{self.icode}"

    def to_dict(self) -> Dict[str, Any]:
        return {"chain_id": self.chain_id, "resid": self.resid, "icode": self.icode,
                "resname": self.resname, "observed": self.observed, "n_atoms": len(self.atoms),
                "chirality": self.chirality, "break_before": self.break_before}


def extract_slot_residues(pdb_text: str, chain_id: str, slots: List[Dict[str, Any]]) -> List[TemplateResidue]:
    """One :class:`TemplateResidue` per slot, in slot order, with **all** heavy atoms.

    Alternate locations are resolved per atom name: highest occupancy, then first in the file.
    Unresolved slots, and slots missing from the coordinates, have no atoms.
    """
    st = _read_structure(pdb_text)
    index = _residue_index(st)
    chain_key = _chain_id(chain_id)
    out: List[TemplateResidue] = []
    for slot in slots:
        icode = slot.get("icode") or ""
        tres = TemplateResidue(
            chain_id=str(chain_id), resid=int(slot["resid"]), icode=icode,
            resname=(slot.get("resname") or "").strip().upper(),
            observed=bool(slot.get("observed", True)), break_before=bool(slot.get("break_before")),
        )
        out.append(tres)
        if not tres.observed:
            continue
        res = index.get((chain_key, tres.resid, icode))
        if res is None:
            tres.observed = False
            continue
        best: Dict[str, Any] = {}
        for atom in res:
            if atom.element.name.upper() in ("H", "D"):
                continue
            name = atom.name.strip()
            if name not in best or atom.occ > best[name].occ:
                best[name] = atom
        tres.atoms = {n: (float(a.pos.x), float(a.pos.y), float(a.pos.z)) for n, a in best.items()}
        tres.elements = {n: a.element.name.capitalize() for n, a in best.items()}
        tres.chirality = template_alpha_chirality(tres)
    return out


# ---------------------------------------------------------------------------
# Template residue graph (bonds inferred from distances)
# ---------------------------------------------------------------------------

def _dist(a: XYZ, b: XYZ) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def _rcov(symbol: str) -> float:
    try:
        return float(_PT.GetRcovalent(_PT.GetAtomicNumber(symbol)))
    except Exception:  # noqa: BLE001 - unknown element symbol
        return 0.77


def template_bonds(tmpl: TemplateResidue, names: Optional[Iterable[str]] = None) -> List[Tuple[str, str]]:
    """Covalent bonds inside a template residue: distance <= sum of covalent radii + 0.45 Å."""
    names = list(tmpl.atoms if names is None else names)
    out: List[Tuple[str, str]] = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            limit = _rcov(tmpl.elements.get(a, "C")) + _rcov(tmpl.elements.get(b, "C")) + _BOND_SLACK
            if 0.4 < _dist(tmpl.atoms[a], tmpl.atoms[b]) <= limit:
                out.append((a, b))
    return out


def template_path_length(tmpl: TemplateResidue, start: str, end: str, *, avoid: Iterable[str] = ()) -> Optional[int]:
    """Number of bonds on the shortest path between two template atoms (None if not connected)."""
    if start not in tmpl.atoms or end not in tmpl.atoms:
        return None
    blocked = set(avoid)
    adj: Dict[str, List[str]] = {}
    for a, b in template_bonds(tmpl):
        if a in blocked or b in blocked:
            continue
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    seen, queue = {start: 0}, deque([start])
    while queue:
        cur = queue.popleft()
        if cur == end:
            return seen[cur]
        for nxt in adj.get(cur, ()):
            if nxt not in seen:
                seen[nxt] = seen[cur] + 1
                queue.append(nxt)
    return None


def template_alpha_chirality(tmpl: TemplateResidue) -> Optional[str]:
    """"L"/"D" from the signed volume (N-CA).((C-CA)x(X-CA)), X being the single heavy substituent of CA
    found from the bond graph (not from its name). None when undetermined: no or several substituents
    (glycine, alpha,alpha-disubstituted residues), missing backbone atoms or a flat centre."""
    n, ca, c = (tmpl.atoms.get(k) for k in ("N", "CA", "C"))
    if n is None or ca is None or c is None:
        return None
    subs = [b if a == "CA" else a for a, b in template_bonds(tmpl) if "CA" in (a, b)]
    subs = [x for x in subs if x not in ("N", "C")]
    if len(subs) != 1:
        return None
    x = tmpl.atoms[subs[0]]
    v1 = [n[k] - ca[k] for k in range(3)]
    v2 = [c[k] - ca[k] for k in range(3)]
    v3 = [x[k] - ca[k] for k in range(3)]
    cross = (v2[1] * v3[2] - v2[2] * v3[1], v2[2] * v3[0] - v2[0] * v3[2], v2[0] * v3[1] - v2[1] * v3[0])
    volume = sum(v1[k] * cross[k] for k in range(3))
    if abs(volume) < 0.5:
        return None
    return "L" if volume > 0 else "D"


# ---------------------------------------------------------------------------
# Designed residue <-> template residue chemistry match
# ---------------------------------------------------------------------------

MAX_EVALUATED_MATCHES = 24
PLANAR_MAX_HEIGHT = 0.25     # Å: sp2/aromatic centre above the plane of its 3 heavy neighbours
PYRAMIDAL_MIN_HEIGHT = 0.20  # Å: sp3 centre with 3 heavy neighbours (tetrahedral: ~0.5 Å)


@dataclass
class AtomMatch:
    coords: Dict[int, XYZ]           # designed atom index -> template xyz
    method: str                      # "full" | "template_subset" | "design_subset" | "failed"
    unmatched_design: List[int]      # designed heavy atoms without a template partner
    unmatched_template: List[str]    # template atoms without a designed partner
    issues: List[Dict[str, Any]] = field(default_factory=list)   # geometry incompatible with the design
    name_agreement: float = 0.0      # fraction of matched atoms whose names agree (information only)


def _atom_name(mol: Chem.Mol, idx: int) -> str:
    info = mol.GetAtomWithIdx(idx).GetPDBResidueInfo()
    return info.GetName().strip() if info is not None else ""


def _skeleton(elements: List[int], bonds: List[Tuple[int, int]]) -> Chem.Mol:
    """Element-only graph (all bonds single, no hydrogens) for substructure matching."""
    rw = Chem.RWMol()
    for z in elements:
        atom = Chem.Atom(int(z))
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)
    for a, b in bonds:
        rw.AddBond(int(a), int(b), Chem.BondType.SINGLE)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    return mol


def _height_above_plane(center: XYZ, p1: XYZ, p2: XYZ, p3: XYZ) -> float:
    u = [p2[k] - p1[k] for k in range(3)]
    v = [p3[k] - p1[k] for k in range(3)]
    nrm = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    length = sum(x * x for x in nrm) ** 0.5
    if length < 1e-6:
        return 0.0
    return abs(sum(nrm[k] * (center[k] - p1[k]) for k in range(3))) / length


def geometry_issues(design: Chem.Mol, design_idx: List[int], coords: Dict[int, XYZ],
                    stereo_reference: Dict[int, str]) -> List[Dict[str, Any]]:
    """Template coordinates that contradict the designed chemistry, for atoms whose heavy
    neighbours are all matched:

    - ``stereo_mismatch``: a designed stereocentre (graph R/S) gets the other handedness;
    - ``hybridization_mismatch``: an sp2/aromatic centre is pyramidal, or an sp3 centre is flat
      (e.g. phenylalanine template vs cyclohexylalanine design).
    """
    issues: List[Dict[str, Any]] = []
    eligible = []
    for i in design_idx:
        nbrs = [nb.GetIdx() for nb in design.GetAtomWithIdx(i).GetNeighbors() if nb.GetAtomicNum() > 1]
        if i in coords and all(n in coords for n in nbrs):
            eligible.append((i, nbrs))

    centres = [i for i, _ in eligible if i in stereo_reference]
    if centres:
        probe = Chem.Mol(design)
        probe.RemoveAllConformers()
        conf = Chem.Conformer(probe.GetNumAtoms())
        for i, xyz in coords.items():
            conf.SetAtomPosition(i, xyz)
        probe.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(probe)
        found = dict(Chem.FindMolChiralCenters(probe, includeUnassigned=True, useLegacyImplementation=False))
        for i in centres:
            if found.get(i) != stereo_reference[i]:
                issues.append({"code": "stereo_mismatch", "atom": i, "expected": stereo_reference[i],
                               "found": found.get(i)})

    for i, nbrs in eligible:
        atom = design.GetAtomWithIdx(i)
        if atom.GetSymbol() not in ("C", "N") or len(nbrs) != 3 or atom.GetTotalDegree() > 4:
            continue
        hyb = atom.GetHybridization()
        planar = atom.GetIsAromatic() or hyb in (Chem.HybridizationType.SP2, Chem.HybridizationType.SP)
        pyramidal = hyb == Chem.HybridizationType.SP3 and atom.GetSymbol() == "C"
        h = _height_above_plane(coords[i], *(coords[n] for n in nbrs))
        if (planar and h > PLANAR_MAX_HEIGHT) or (pyramidal and h < PYRAMIDAL_MIN_HEIGHT):
            issues.append({"code": "hybridization_mismatch", "atom": i,
                           "expected": "planar" if planar else "pyramidal", "height": round(h, 2)})
    return issues


def match_residue(design: Chem.Mol, design_atom_idx: List[int], tmpl: TemplateResidue, *,
                  stereo_reference: Optional[Dict[int, str]] = None) -> AtomMatch:
    """Pair the designed residue's heavy atoms with template atoms by chemistry.

    The template graph (bonds inferred from distances) is matched on elements and connectivity:

    - ``full``: same atoms and bonds as the design;
    - ``template_subset``: the template lacks some designed atoms (incomplete template, or a
      designed side chain that extends the template's);
    - ``design_subset``: the template has extra atoms;
    - ``failed``: neither graph contains the other.

    Among equivalent matches, the one agreeing with the most atom names, then without geometry
    issues (:func:`geometry_issues`), is kept. A template OXT absent from the design is ignored.
    ``stereo_reference`` is ``validate.graph_stereo(design)``; computed when omitted.
    """
    design_idx = [i for i in design_atom_idx if design.GetAtomWithIdx(i).GetAtomicNum() > 1]
    if not tmpl.observed or not tmpl.atoms or not design_idx:
        return AtomMatch({}, "failed", list(design_idx), list(tmpl.atoms))
    d_names = {i: _atom_name(design, i) for i in design_idx}
    tmpl_names = [n for n in tmpl.atoms if not (n in TERMINAL_NAMES and n not in d_names.values())]

    pos = {idx: k for k, idx in enumerate(design_idx)}
    d_bonds = [
        (pos[b.GetBeginAtomIdx()], pos[b.GetEndAtomIdx()])
        for b in design.GetBonds()
        if b.GetBeginAtomIdx() in pos and b.GetEndAtomIdx() in pos
    ]
    d_skel = _skeleton([design.GetAtomWithIdx(i).GetAtomicNum() for i in design_idx], d_bonds)
    t_pos = {n: k for k, n in enumerate(tmpl_names)}
    t_bonds = [(t_pos[a], t_pos[b]) for a, b in template_bonds(tmpl, tmpl_names)]
    t_skel = _skeleton([_PT.GetAtomicNumber(tmpl.elements.get(n, "C")) for n in tmpl_names], t_bonds)

    candidates: List[Dict[int, str]] = []
    method = "failed"
    matches = d_skel.GetSubstructMatches(t_skel, uniquify=False, useChirality=False, maxMatches=2000)
    if matches:
        same_size = len(tmpl_names) == len(design_idx) and len(t_bonds) == len(d_bonds)
        method = "full" if same_size else "template_subset"
        candidates = [{design_idx[d]: tmpl_names[t] for t, d in enumerate(m)} for m in matches]
    else:
        matches = t_skel.GetSubstructMatches(d_skel, uniquify=False, useChirality=False, maxMatches=2000)
        if matches:
            method = "design_subset"
            candidates = [{design_idx[d]: tmpl_names[t] for d, t in enumerate(m)} for m in matches]
    if not candidates:
        return AtomMatch({}, "failed", list(design_idx), list(tmpl_names))

    def agreement(m: Dict[int, str]) -> int:
        return sum(d_names[i] == n for i, n in m.items())

    unique: List[Dict[int, str]] = []
    for m in sorted(candidates, key=agreement, reverse=True):
        if m not in unique:
            unique.append(m)
        if len(unique) >= MAX_EVALUATED_MATCHES:
            break
    if stereo_reference is None:
        stereo_reference = graph_stereo(design)
    reference = {i: lab for i, lab in stereo_reference.items() if i in pos}

    best: Optional[Tuple[Dict[int, str], List[Dict[str, Any]]]] = None
    for m in unique:
        coords = {i: tmpl.atoms[n] for i, n in m.items()}
        issues = geometry_issues(design, design_idx, coords, reference)
        if best is None or len(issues) < len(best[1]):
            best = (m, issues)
        if not issues:
            break
    pairs, issues = best
    return AtomMatch(
        coords={i: tmpl.atoms[n] for i, n in pairs.items()},
        method=method,
        unmatched_design=[i for i in design_idx if i not in pairs],
        unmatched_template=[n for n in tmpl_names if n not in pairs.values()],
        issues=issues,
        name_agreement=round(agreement(pairs) / len(pairs), 3) if pairs else 0.0,
    )


def match_residue_atoms(design: Chem.Mol, design_atom_idx: List[int],
                        tmpl: TemplateResidue) -> Dict[int, XYZ]:
    """Designed atom index -> template coordinates (plan §2.1). See :func:`match_residue`."""
    return match_residue(design, design_atom_idx, tmpl).coords
