"""Full-residue template model (plan §2.1, §4.2): every heavy atom of each template slot, and
matching of designed residue atoms onto them.

``extract_slot_backbones`` (``app.services.structures``) reads only the validated backbone; local
rebuild also needs the side chains of the residues it keeps.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Tuple

from rdkit import Chem

from app.services.structures import (
    _chain_id,
    _read_structure,
    _residue_index,
    _template_chirality,
)

XYZ = Tuple[float, float, float]

BACKBONE_NAMES = ("N", "CA", "C", "O")
TERMINAL_NAMES = ("OXT",)

# Same residue under another name: selenomethionine and the force-field protonation variants.
# gemmi's parent codes are not used on purpose: they map DAL, AIB and MAA to ALA, which would hide
# D/L, Aib and N-methyl changes.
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
        tres.chirality = _template_chirality(res)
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


# ---------------------------------------------------------------------------
# Designed residue <-> template residue atom matching
# ---------------------------------------------------------------------------

@dataclass
class AtomMatch:
    coords: Dict[int, XYZ]           # designed atom index -> template xyz
    method: str                      # "name" | "graph" | "failed"
    unmatched_design: List[int]      # designed heavy atoms without a template partner
    unmatched_template: List[str]    # template atoms without a designed partner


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


def _graph_match(design: Chem.Mol, design_idx: List[int], tmpl: TemplateResidue,
                 tmpl_names: List[str]) -> Optional[Dict[int, str]]:
    """Element + connectivity match; the template must be a subgraph of the design or the reverse.
    Among the matches, the one agreeing with the most atom names wins."""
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
    d_names = [_atom_name(design, i) for i in design_idx]

    candidates: List[Dict[int, str]] = []
    for match in d_skel.GetSubstructMatches(t_skel, uniquify=False, useChirality=False, maxMatches=2000):
        candidates.append({design_idx[d]: tmpl_names[t] for t, d in enumerate(match)})
    if not candidates:
        for match in t_skel.GetSubstructMatches(d_skel, uniquify=False, useChirality=False, maxMatches=2000):
            candidates.append({design_idx[d]: tmpl_names[t] for d, t in enumerate(match)})
    if not candidates:
        return None
    return max(candidates, key=lambda m: sum(d_names[pos[i]] == n for i, n in m.items()))


def match_residue(design: Chem.Mol, design_atom_idx: List[int], tmpl: TemplateResidue) -> AtomMatch:
    """Pair the designed residue's heavy atoms with template atoms.

    Atom names are tried first (with the same element). If a template atom finds no partner that
    way, the element-and-connectivity graph of the residue is matched instead (template bonds are
    inferred from distances). A terminal OXT absent from the design is ignored.
    """
    design_idx = [i for i in design_atom_idx if design.GetAtomWithIdx(i).GetAtomicNum() > 1]
    if not tmpl.observed or not tmpl.atoms:
        return AtomMatch({}, "failed", list(design_idx), [])
    d_names = {i: _atom_name(design, i) for i in design_idx}
    tmpl_names = [
        n for n in tmpl.atoms
        if not (n in TERMINAL_NAMES and n not in d_names.values())
    ]

    pairs: Dict[int, str] = {}
    for i, name in d_names.items():
        if name in tmpl_names and name not in pairs.values():
            if tmpl.elements.get(name, "").upper() == design.GetAtomWithIdx(i).GetSymbol().upper():
                pairs[i] = name
    method = "name"
    if set(pairs.values()) != set(tmpl_names):
        graph = _graph_match(design, design_idx, tmpl, tmpl_names)
        if graph is not None:
            pairs, method = graph, "graph"
        elif not pairs:
            return AtomMatch({}, "failed", list(design_idx), list(tmpl_names))
        else:
            method = "failed"
    return AtomMatch(
        coords={i: tmpl.atoms[n] for i, n in pairs.items()},
        method=method,
        unmatched_design=[i for i in design_idx if i not in pairs],
        unmatched_template=[n for n in tmpl_names if n not in pairs.values()],
    )


def match_residue_atoms(design: Chem.Mol, design_atom_idx: List[int],
                        tmpl: TemplateResidue) -> Dict[int, XYZ]:
    """Designed atom index -> template coordinates (plan §2.1). See :func:`match_residue`."""
    return match_residue(design, design_atom_idx, tmpl).coords
