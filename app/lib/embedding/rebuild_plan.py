"""Rebuild plan for local rebuild (mode A, plan §4.2–§4.5): which designed residues keep their
template coordinates, which are rebuilt, in which fragments, cut where and anchored on what.

Pure chemistry: no Flask or Mongo. Fragment extraction, embedding and grafting live in
``fragments.py``, ``graft.py`` and ``modes/local_rebuild.py`` (PR 8).

Residues are addressed by their **global index**, the position of the monomer in
``pp_mol.monomers`` (PDB residue number - 1). ``ResidueUnit.index`` is the position inside its chain.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

from rdkit import Chem

from app.lib.embedding.template_model import (
    BACKBONE_NAMES,
    XYZ,
    TemplateResidue,
    _dist,
    _rcov,
    match_residue,
    normalize_resname,
    template_bonds,
    template_path_length,
)
from app.lib.embedding.validate import graph_stereo
from app.services.structures import _STANDARD_AA

ANCHOR_ATOM_SETS = ("backbone", "backbone_cb", "flank_heavy")
MAX_BOUNDARY_EXTENSION = 2          # extra residues tried outward before a synthetic cap (§4.4)
PRESENT_LINK_TOLERANCE = 0.5        # Å over the ideal bond length for a link to count as present
PRO_LIKE = ("PRO", "HYP", "DPR")
_SKIPPED_SLOT_STATUSES = ("masked", "unresolved", "not_amino_acid", "unconstrained")


class ResidueAction(str, Enum):
    KEEP = "keep"
    REBUILD_SIDECHAIN = "rebuild_sidechain"
    REBUILD_FULL = "rebuild_full"
    UNMAPPED = "unmapped"


@dataclass
class ChainMapping:
    """Template data for one mapped BILN chain, as built by ``build_template_mapping``."""
    chain: int
    template_chain_id: str
    offset: int
    positions: List[Dict[str, Any]]        # build_slot_mapping records, slot j <-> designed residue offset + j
    slot_backbones: List[Dict[str, Any]]   # extract_slot_backbones output (validated N/CA/C/O)
    residues: List[TemplateResidue]        # extract_slot_residues output (all heavy atoms)


@dataclass
class ResidueUnit:
    chain: int
    index: int
    label: str
    atom_indices: List[int]                       # heavy atoms of the designed residue
    backbone: Dict[str, int]
    action: ResidueAction = ResidueAction.UNMAPPED
    reasons: List[str] = field(default_factory=list)
    backbone_unchanged: bool = False
    # Rebuilt, but every matched template atom is kept: only the atoms the template lacks are placed
    # (reason ``missing_atoms`` without geometry issues, e.g. a designed OXT absent from the template).
    keep_matched: bool = False
    template: Optional[TemplateResidue] = None
    template_coords: Dict[int, XYZ] = field(default_factory=dict)   # matched atoms
    global_index: int = 0
    resname: str = ""
    chirality: Optional[str] = None
    slot_status: Optional[str] = None
    details: Dict[str, Any] = field(default_factory=dict)
    atom_names: Dict[int, str] = field(default_factory=dict)        # design idx -> PDB atom name (labels only)
    # Atoms bonded to the previous / next residue of the chain, and their heavy neighbours inside this
    # residue (amino acids: N with CA [+ Pro CD / N-methyl C]; C with O and CA). They define the cuts.
    n_link: Optional[int] = None
    n_link_neighbours: List[int] = field(default_factory=list)
    c_link: Optional[int] = None
    c_link_neighbours: List[int] = field(default_factory=list)
    cb_atoms: List[int] = field(default_factory=list)               # heavy substituents of CA (graph)

    @property
    def is_target(self) -> bool:
        return self.action != ResidueAction.KEEP

    def fixed_coords(self) -> Dict[int, XYZ]:
        """Template coordinates local rebuild keeps: every matched atom of a kept residue or of a
        ``keep_matched`` one, the backbone of a rebuilt residue whose backbone is unchanged, nothing
        otherwise."""
        if self.action == ResidueAction.KEEP or self.keep_matched:
            return dict(self.template_coords)
        if not self.backbone_unchanged:
            return {}
        bb = set(self.backbone.get(n) for n in BACKBONE_NAMES)
        return {i: xyz for i, xyz in self.template_coords.items() if i in bb}

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chain": self.chain, "index": self.index, "global_index": self.global_index,
            "label": self.label, "resname": self.resname, "action": self.action.value,
            "reasons": list(self.reasons), "details": dict(self.details),
            "backbone_unchanged": self.backbone_unchanged, "keep_matched": self.keep_matched,
            "slot_status": self.slot_status,
            "template": self.template.label if self.template is not None else None,
            "n_atoms": len(self.atom_indices), "n_template_atoms": len(self.template_coords),
            "n_fixed_atoms": len(self.fixed_coords()),
        }


@dataclass
class CrosslinkInfo:
    atoms: Tuple[int, int]
    residues: Tuple[int, int]                      # global residue indices
    status: str                                    # present | new | compatible | incompatible | unchecked
    template_distance: Optional[float] = None
    allowed_distance: Optional[float] = None
    handling: Optional[str] = None                 # None (both ends kept) | internal | merged | anchored
    anchored_atoms: List[int] = field(default_factory=list)


@dataclass
class FragmentSpec:
    fragment_id: str
    chains: List[int]
    residue_indices: List[int]                     # window residues (global indices), N->C per chain
    target_residues: List[int]                     # residues whose atoms will be grafted
    n_boundary: List[int] = field(default_factory=list)    # real boundary atoms (design idx)
    c_boundary: List[int] = field(default_factory=list)
    synthetic_caps: List[Dict[str, Any]] = field(default_factory=list)   # ACE/NME fallbacks
    crosslinks: List[CrosslinkInfo] = field(default_factory=list)
    anchors: Dict[int, XYZ] = field(default_factory=dict)  # design idx -> template xyz


@dataclass
class RebuildPlan:
    mode: str
    requested_mode: str
    route_reasons: List[str]
    units: List[ResidueUnit]
    fragments: List[FragmentSpec]
    crosslinks: List[CrosslinkInfo]
    circular_chains: List[int]
    rebuild_fraction: float
    max_rebuild_fraction: float
    flank_size: int
    anchor_atom_set: str
    errors: List[Dict[str, Any]] = field(default_factory=list)
    warnings: List[Dict[str, Any]] = field(default_factory=list)
    atom_labels: Dict[int, str] = field(default_factory=dict)

    @property
    def blocking(self) -> bool:
        return bool(self.errors) and self.mode == "local_rebuild"

    def to_dict(self) -> Dict[str, Any]:
        by_g = {u.global_index: u for u in self.units}
        lab = self.atom_labels.get

        def res_labels(gs: Iterable[int]) -> List[str]:
            return [by_g[g].label for g in gs]

        def link(x: CrosslinkInfo) -> Dict[str, Any]:
            return {"atoms": [lab(a) for a in x.atoms], "residues": res_labels(x.residues),
                    "status": x.status, "template_distance": x.template_distance,
                    "allowed_distance": x.allowed_distance, "handling": x.handling,
                    "anchored_atoms": [lab(a) for a in x.anchored_atoms]}

        counts = {a.value: 0 for a in ResidueAction}
        for u in self.units:
            counts[u.action.value] += 1
        return {
            "mode": self.mode,
            "requested_mode": self.requested_mode,
            "route_reasons": list(self.route_reasons),
            "blocking": self.blocking,
            "errors": list(self.errors),
            "warnings": list(self.warnings),
            "n_residues": len(self.units),
            "n_targets": sum(1 for u in self.units if u.is_target),
            "counts": counts,
            "rebuild_fraction": round(self.rebuild_fraction, 3),
            "max_rebuild_fraction": self.max_rebuild_fraction,
            "flank_size": self.flank_size,
            "anchor_atom_set": self.anchor_atom_set,
            "circular_chains": list(self.circular_chains),
            "residues": [u.to_dict() for u in self.units],
            "fragments": [
                {
                    "fragment_id": s.fragment_id,
                    "chains": list(s.chains),
                    "residues": res_labels(s.residue_indices),
                    "targets": res_labels(s.target_residues),
                    "residue_indices": list(s.residue_indices),
                    "target_indices": list(s.target_residues),
                    "n_boundary": [lab(a) for a in s.n_boundary],
                    "c_boundary": [lab(a) for a in s.c_boundary],
                    "synthetic_caps": [{**c, "atoms": [lab(a) for a in c.get("atoms", [])]}
                                       for c in s.synthetic_caps],
                    "crosslinks": [link(x) for x in s.crosslinks],
                    "n_anchors": len(s.anchors),
                    "anchors": [lab(a) for a in sorted(s.anchors)],
                }
                for s in self.fragments
            ],
            "crosslinks": [link(x) for x in self.crosslinks],
        }


# ---------------------------------------------------------------------------
# Residue classification (§4.2)
# ---------------------------------------------------------------------------

def _heavy_atoms_by_residue(rd_mol: Chem.Mol, monomers: Sequence[Dict[str, Any]]) -> List[List[int]]:
    """Heavy atoms of each monomer, by PDB residue number (global index + 1), cross-checked
    against the monomer offsets (offset range used when residue info is missing)."""
    by_num: Dict[int, List[int]] = {}
    for atom in rd_mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if atom.GetAtomicNum() > 1 and info is not None:
            by_num.setdefault(info.GetResidueNumber(), []).append(atom.GetIdx())
    offsets = [int(m["offset"]) for m in monomers] + [rd_mol.GetNumAtoms()]
    out: List[List[int]] = []
    for g in range(len(monomers)):
        atoms = by_num.get(g + 1, [])
        if offsets[g] not in atoms:
            atoms = [i for i in range(offsets[g], offsets[g + 1])
                     if i < rd_mol.GetNumAtoms() and rd_mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
        out.append(sorted(atoms))
    return out


def _pdb_atom_name(rd_mol: Chem.Mol, idx: int) -> str:
    info = rd_mol.GetAtomWithIdx(idx).GetPDBResidueInfo()
    return info.GetName().strip() if info is not None else ""


def _residue_name(rd_mol: Chem.Mol, atoms: List[int]) -> str:
    for i in atoms:
        info = rd_mol.GetAtomWithIdx(i).GetPDBResidueInfo()
        if info is not None:
            return info.GetResidueName().strip().upper()
    return ""


def _ca_substituents(rd_mol: Chem.Mol, unit: ResidueUnit) -> List[int]:
    ca = unit.backbone.get("CA")
    if ca is None:
        return []
    skip = {unit.backbone.get("N"), unit.backbone.get("C")}
    members = set(unit.atom_indices)
    return [nb.GetIdx() for nb in rd_mol.GetAtomWithIdx(ca).GetNeighbors()
            if nb.GetAtomicNum() > 1 and nb.GetIdx() in members and nb.GetIdx() not in skip]


def _link_neighbours(rd_mol: Chem.Mol, unit: ResidueUnit, atom: int) -> List[int]:
    """Heavy neighbours of a link atom inside its residue: double-bonded first, then CA, then index."""
    members = set(unit.atom_indices)
    ca = unit.backbone.get("CA")
    out = []
    for bond in rd_mol.GetAtomWithIdx(atom).GetBonds():
        other = bond.GetOtherAtomIdx(atom)
        if other in members and rd_mol.GetAtomWithIdx(other).GetAtomicNum() > 1:
            out.append((bond.GetBondType() != Chem.BondType.DOUBLE, other != ca, other))
    return [o for *_k, o in sorted(out)]


def set_link(rd_mol: Chem.Mol, prev: ResidueUnit, nxt: ResidueUnit) -> bool:
    """Record the bond joining ``prev`` to ``nxt`` in the chain: C-N when both are amino acids and
    bonded that way, otherwise the bond involving prev's C or next's N, otherwise the first bond."""
    nxt_atoms = set(nxt.atom_indices)
    bonds = sorted(
        (a, b.GetOtherAtomIdx(a))
        for a in prev.atom_indices
        for b in rd_mol.GetAtomWithIdx(a).GetBonds()
        if b.GetOtherAtomIdx(a) in nxt_atoms
    )
    if not bonds:
        return False
    c, n = prev.backbone.get("C"), nxt.backbone.get("N")
    a, b = next(
        (pair for pair in bonds if pair == (c, n)),
        next((pair for pair in bonds if pair[0] == c or pair[1] == n), bonds[0]),
    )
    prev.c_link, prev.c_link_neighbours = a, _link_neighbours(rd_mol, prev, a)
    nxt.n_link, nxt.n_link_neighbours = b, _link_neighbours(rd_mol, nxt, b)
    return True


def assign_links(rd_mol: Chem.Mol, units: Sequence[ResidueUnit]) -> None:
    by_g = {u.global_index: u for u in units}
    for members in _layout(units).values():
        for g1, g2 in zip(members, members[1:]):
            set_link(rd_mol, by_g[g1], by_g[g2])


def _reaches_without(rd_mol: Chem.Mol, start: int, goal: int, allowed: Set[int], avoid: int) -> bool:
    seen, queue = {start}, deque([start])
    while queue:
        cur = queue.popleft()
        if cur == goal:
            return True
        for nb in rd_mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if j in allowed and j != avoid and j not in seen:
                seen.add(j)
                queue.append(j)
    return False


def _design_n_substitution(rd_mol: Chem.Mol, unit: ResidueUnit) -> Optional[str]:
    """"H", "alkyl" (N-methyl...) or "ring" (Pro-like) for the designed residue."""
    n_idx, ca_idx = unit.backbone.get("N"), unit.backbone.get("CA")
    if n_idx is None or ca_idx is None:
        return None
    members = set(unit.atom_indices)
    subs = [nb.GetIdx() for nb in rd_mol.GetAtomWithIdx(n_idx).GetNeighbors()
            if nb.GetAtomicNum() > 1 and nb.GetIdx() in members and nb.GetIdx() != ca_idx]
    if not subs:
        return "H"
    if any(_reaches_without(rd_mol, s, ca_idx, members, n_idx) for s in subs):
        return "ring"
    return "alkyl"


def _template_n_substitution(tmpl: TemplateResidue) -> Optional[str]:
    if "N" not in tmpl.atoms:
        return None
    subs = [b if a == "N" else a for a, b in template_bonds(tmpl) if "N" in (a, b) and {a, b} != {"N", "CA"}]
    subs = [s for s in subs if s not in ("C",)]
    resname = normalize_resname(tmpl.resname)
    if subs:
        if any(template_path_length(tmpl, s, "CA", avoid=["N"]) is not None for s in subs):
            return "ring"
        return "alkyl"
    if resname in PRO_LIKE:
        return "ring"            # side chain missing from the template
    has_sidechain = any(n not in BACKBONE_NAMES + ("OXT",) for n in tmpl.atoms)
    if has_sidechain or resname in _STANDARD_AA:
        return "H"
    return None


def _template_is_alpha(tmpl: TemplateResidue) -> Optional[bool]:
    if not all(n in tmpl.atoms for n in ("N", "CA", "C")):
        return None
    return template_path_length(tmpl, "N", "C") == 2


def backbone_class_changes(rd_mol: Chem.Mol, unit: ResidueUnit, tmpl: TemplateResidue) -> List[str]:
    """Reasons why the designed backbone differs from the template's (empty when same class)."""
    reasons: List[str] = []
    d_sub = _design_n_substitution(rd_mol, unit)
    if _template_is_alpha(tmpl) is False:
        reasons.append("backbone_type_change")
    if unit.chirality in ("L", "D") and tmpl.chirality in ("L", "D") and unit.chirality != tmpl.chirality:
        reasons.append("chirality_change")
    t_sub = _template_n_substitution(tmpl)
    if d_sub is not None and t_sub is not None and d_sub != t_sub:
        reasons.append("proline_change" if "ring" in (d_sub, t_sub) else "n_methylation_change")
    unit.details.update({"designed_chirality": unit.chirality, "template_chirality": tmpl.chirality,
                         "designed_n": d_sub, "template_n": t_sub})
    return reasons


def _set(unit: ResidueUnit, action: ResidueAction, reasons: List[str], *, backbone_unchanged: bool,
         coords: Optional[Dict[int, XYZ]] = None, keep_matched: bool = False) -> None:
    unit.action, unit.reasons, unit.backbone_unchanged = action, list(reasons), backbone_unchanged
    unit.keep_matched = keep_matched
    unit.template_coords = dict(coords or {})


SIDECHAIN_REASONS = {
    "template_subset": "missing_atoms",
    "design_subset": "extra_template_atoms",
    "failed": "sidechain_changed",
}
ISSUE_REASONS = {"stereo_mismatch": "stereo_changed", "hybridization_mismatch": "geometry_changed"}


def _match_details(unit: ResidueUnit, match: Any, tmpl: TemplateResidue) -> None:
    unit.details.update({
        "atom_match": match.method,
        "template_resname": tmpl.resname,
        "name_agreement": match.name_agreement,
    })
    if match.unmatched_design:
        unit.details["atoms_without_template"] = [unit.atom_names.get(i) or str(i) for i in match.unmatched_design]
    if match.issues:
        unit.details["geometry_issues"] = [
            {**issue, "atom": unit.atom_names.get(issue["atom"]) or str(issue["atom"])} for issue in match.issues
        ]


def _classify_mapped(rd_mol: Chem.Mol, unit: ResidueUnit, position: Dict[str, Any],
                     slot_backbone: Dict[str, Any], tmpl: TemplateResidue,
                     stereo_reference: Dict[int, str]) -> None:
    """Action of a designed residue placed on a template slot (§4.2, decision Q17).

    Residue and atom names never decide: the residue is kept only when its heavy-atom graph matches
    the template residue's exactly and the template geometry agrees with its stereocentres and
    hybridisation. Monomers without an alpha-amino-acid backbone are kept on the same condition.
    """
    status = position.get("status")
    unit.slot_status, unit.template = status, tmpl
    if status == "not_amino_acid":
        if tmpl.observed and tmpl.atoms:
            match = match_residue(rd_mol, unit.atom_indices, tmpl, stereo_reference=stereo_reference)
            _match_details(unit, match, tmpl)
            if match.method == "full" and not match.issues:
                _set(unit, ResidueAction.KEEP, [], backbone_unchanged=True, coords=match.coords)
                return
        _set(unit, ResidueAction.REBUILD_FULL, ["not_amino_acid"], backbone_unchanged=False)
        return
    if status in _SKIPPED_SLOT_STATUSES:
        _set(unit, ResidueAction.REBUILD_FULL, [status], backbone_unchanged=False)
        return
    validated = {
        unit.backbone[name]: tuple(xyz)
        for name, xyz in (slot_backbone.get("atoms") or {}).items()
        if name in unit.backbone
    }
    changes = backbone_class_changes(rd_mol, unit, tmpl)
    if changes:
        _set(unit, ResidueAction.REBUILD_FULL, changes, backbone_unchanged=False)
        return
    if status == "partial":
        _set(unit, ResidueAction.REBUILD_FULL, ["partial_backbone"], backbone_unchanged=True, coords=validated)
        return
    match = match_residue(rd_mol, unit.atom_indices, tmpl, stereo_reference=stereo_reference)
    _match_details(unit, match, tmpl)
    coords = {**match.coords, **validated}
    if match.method == "full" and not match.issues:
        _set(unit, ResidueAction.KEEP, [], backbone_unchanged=True, coords=coords)
        return
    issue_reasons = sorted({ISSUE_REASONS[i["code"]] for i in match.issues})
    if match.method == "full":
        reasons = issue_reasons
    elif match.method == "template_subset":
        reasons = [SIDECHAIN_REASONS[match.method]] + issue_reasons
    else:
        reasons = [SIDECHAIN_REASONS[match.method]]
    # The template only lacks designed atoms: keep what it has and place the rest (decision Q1/Q2).
    keep_matched = match.method == "template_subset" and not match.issues
    _set(unit, ResidueAction.REBUILD_SIDECHAIN, reasons, backbone_unchanged=True, coords=coords,
         keep_matched=keep_matched)


def classify_residues(
    rd_mol: Chem.Mol,
    pp_mol: Any,
    mappings: Dict[int, ChainMapping],
    options: Any = None,
    *,
    backbone_by_chain: Dict[int, List[Dict[str, Any]]],
) -> List[ResidueUnit]:
    """One :class:`ResidueUnit` per designed monomer, in ``pp_mol.monomers`` order (§4.2).

    ``backbone_by_chain`` is ``get_backbones(pp_mol, add_chirality=True)`` (without offsets);
    ``mappings`` holds the mapped BILN chains. ``options`` is unused (kept for the plan signature).
    Also sets the inter-residue link atoms of consecutive residues (:func:`assign_links`).
    """
    monomers = list(pp_mol.monomers)
    atoms_by_res = _heavy_atoms_by_residue(rd_mol, monomers)
    stereo_reference = graph_stereo(rd_mol)
    n_chains = len({int(m["m_chainID"]) for m in monomers})
    position_in_chain: Dict[int, int] = {}
    units: List[ResidueUnit] = []
    for g, mono in enumerate(monomers):
        c = int(mono["m_chainID"])
        i = position_in_chain.get(c, 0)
        position_in_chain[c] = i + 1
        bb = (backbone_by_chain.get(c) or [])[i] if i < len(backbone_by_chain.get(c) or []) else {}
        label = f"{mono.get('m_abbr', '?')}{i + 1}" + (f"/{c + 1}" if n_chains > 1 else "")
        unit = ResidueUnit(
            chain=c, index=i, label=label, atom_indices=atoms_by_res[g],
            backbone={k: int(bb[k]) for k in BACKBONE_NAMES if bb and bb.get(k) is not None},
            global_index=g, resname=_residue_name(rd_mol, atoms_by_res[g]),
            chirality=(bb or {}).get("chirality"),
            atom_names={a: _pdb_atom_name(rd_mol, a) for a in atoms_by_res[g]},
        )
        unit.cb_atoms = _ca_substituents(rd_mol, unit)
        units.append(unit)
        mapping = mappings.get(c)
        j = i - mapping.offset if mapping is not None else None
        if mapping is None:
            unit.reasons = ["no_chain_mapping"]
        elif j < 0 or j >= len(mapping.positions):
            unit.reasons = ["outside_mapping"]
        else:
            _classify_mapped(rd_mol, unit, mapping.positions[j], mapping.slot_backbones[j],
                             mapping.residues[j], stereo_reference)
    assign_links(rd_mol, units)
    return units


# ---------------------------------------------------------------------------
# Chain topology and crosslinks (§4.4)
# ---------------------------------------------------------------------------

def _layout(units: Sequence[ResidueUnit]) -> Dict[int, List[int]]:
    """chain -> global indices ordered by position in the chain."""
    out: Dict[int, List[ResidueUnit]] = {}
    for u in units:
        out.setdefault(u.chain, []).append(u)
    return {c: [u.global_index for u in sorted(lst, key=lambda u: u.index)] for c, lst in out.items()}


def find_circular_chains(rd_mol: Chem.Mol, units: Sequence[ResidueUnit]) -> Set[int]:
    """Chains closed head-to-tail: the first residue's N is bonded to the last residue's C. The
    closing bond becomes the link between the last and the first residue."""
    by_g = {u.global_index: u for u in units}
    out: Set[int] = set()
    for c, members in _layout(units).items():
        if len(members) < 3:
            continue
        first, last = by_g[members[0]], by_g[members[-1]]
        n, cc = first.backbone.get("N"), last.backbone.get("C")
        if n is not None and cc is not None and rd_mol.GetBondBetweenAtoms(n, cc) is not None:
            out.add(c)
            last.c_link, last.c_link_neighbours = cc, _link_neighbours(rd_mol, last, cc)
            first.n_link, first.n_link_neighbours = n, _link_neighbours(rd_mol, first, n)
    return out


def _chain_links(units: Sequence[ResidueUnit]) -> Set[frozenset]:
    """Bonds recorded as chain links (consecutive residues, and the head-to-tail closure)."""
    by_g = {u.global_index: u for u in units}
    out: Set[frozenset] = set()
    for members in _layout(units).values():
        chain = [by_g[g] for g in members]
        for u, v in list(zip(chain, chain[1:])) + [(chain[-1], chain[0])]:
            if u is not v and u.c_link is not None and v.n_link is not None:
                out.add(frozenset((u.c_link, v.n_link)))
    return out


def _nearest_fixed(rd_mol: Chem.Mol, unit: ResidueUnit, start: int) -> Tuple[Optional[int], float]:
    """Closest atom (graph walk inside the residue) with fixed template coordinates, and the
    summed ideal bond lengths to reach it."""
    fixed = unit.fixed_coords()
    members = set(unit.atom_indices)
    seen = {start: 0.0}
    queue = deque([start])
    best: Tuple[Optional[int], float] = (None, 0.0)
    while queue:
        cur = queue.popleft()
        if cur in fixed and (best[0] is None or seen[cur] < best[1]):
            best = (cur, seen[cur])
        for nb in rd_mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if j in members and j not in seen:
                seen[j] = seen[cur] + _bond_length(rd_mol, cur, j)
                queue.append(j)
    return best


def _bond_length(rd_mol: Chem.Mol, a: int, b: int) -> float:
    return _rcov(rd_mol.GetAtomWithIdx(a).GetSymbol()) + _rcov(rd_mol.GetAtomWithIdx(b).GetSymbol())


def find_crosslinks(rd_mol: Chem.Mol, units: Sequence[ResidueUnit],
                    circular_chains: Set[int]) -> List[CrosslinkInfo]:
    """Every inter-residue bond other than the chain links, checked against the template.

    - ``present``: both crossing atoms keep template coordinates and sit at bonding distance;
    - ``new``: both keep coordinates but are not bonded in the template (the link is new);
    - ``compatible``: within reach of the fixed atoms nearest to each end;
    - ``incompatible``: farther apart than 2 x (bond path length) + 2 Å (decision Q7);
    - ``unchecked``: one end has no fixed atom in its residue.
    """
    owner = {a: u for u in units for a in u.atom_indices}
    links = _chain_links(units)
    out: List[CrosslinkInfo] = []
    for bond in rd_mol.GetBonds():
        a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        u1, u2 = owner.get(a1), owner.get(a2)
        if u1 is None or u2 is None or u1 is u2:
            continue
        if frozenset((a1, a2)) in links:
            continue
        if u1.global_index > u2.global_index:
            (u1, a1), (u2, a2) = (u2, a2), (u1, a1)
        info = CrosslinkInfo(atoms=(a1, a2), residues=(u1.global_index, u2.global_index), status="unchecked")
        r1, l1 = _nearest_fixed(rd_mol, u1, a1)
        r2, l2 = _nearest_fixed(rd_mol, u2, a2)
        if r1 is not None and r2 is not None:
            ideal = _bond_length(rd_mol, a1, a2)
            d = _dist(u1.fixed_coords()[r1], u2.fixed_coords()[r2])
            allowed = 2.0 * (l1 + l2 + ideal) + 2.0
            info.template_distance, info.allowed_distance = round(d, 2), round(allowed, 2)
            if r1 == a1 and r2 == a2 and d <= ideal + PRESENT_LINK_TOLERANCE:
                info.status = "present"
            elif d > allowed:
                info.status = "incompatible"
            elif r1 == a1 and r2 == a2:
                info.status = "new"
            else:
                info.status = "compatible"
        out.append(info)
    return out


def apply_new_crosslinks(units: Sequence[ResidueUnit], crosslinks: Sequence[CrosslinkInfo]) -> None:
    """A link the template does not have between two fixed atoms: rebuild both ends (§4.4). A
    ``keep_matched`` end releases its side chain (or its backbone, when the crossing atom is one)."""
    by_g = {u.global_index: u for u in units}
    for x in crosslinks:
        if x.status != "new":
            continue
        for g, atom in zip(x.residues, x.atoms):
            u = by_g[g]
            if u.action != ResidueAction.KEEP and not u.keep_matched:
                continue
            u.keep_matched = False
            if atom in u.backbone.values():
                u.action, u.backbone_unchanged = ResidueAction.REBUILD_FULL, False
            else:
                u.action = ResidueAction.REBUILD_SIDECHAIN
            u.reasons = u.reasons + ["new_crosslink"]


# ---------------------------------------------------------------------------
# Windows and merging (§4.3)
# ---------------------------------------------------------------------------

def _segments(local: Iterable[int], n: int, circular: bool) -> List[List[int]]:
    """Contiguous runs of chain positions; on a circular chain a run may wrap past the end."""
    idx = sorted(set(local))
    if not idx:
        return []
    runs = [[idx[0]]]
    for j in idx[1:]:
        if j == runs[-1][-1] + 1:
            runs[-1].append(j)
        else:
            runs.append([j])
    if circular and len(runs) > 1 and runs[0][0] == 0 and runs[-1][-1] == n - 1:
        runs[0] = runs.pop() + runs[0]
    return runs


def _fill_single_gaps(local: Set[int], n: int, circular: bool) -> Set[int]:
    local = set(local)
    while True:
        runs = _segments(local, n, circular)
        pairs = list(zip(runs, runs[1:]))
        if circular and len(runs) > 1:
            pairs.append((runs[-1], runs[0]))
        gaps = [(a[-1] + 1) % n for a, b in pairs if (b[0] - a[-1] - 1) % n == 1]
        if not gaps:
            return local
        local.update(gaps)


def _chain_distance(a: int, b: int, n: int, circular: bool) -> int:
    d = abs(a - b)
    return min(d, n - d) if circular else d


def _ordered_globals(local_by_chain: Dict[int, Set[int]], layout: Dict[int, List[int]],
                     circular_chains: Set[int]) -> List[int]:
    out: List[int] = []
    for c in sorted(local_by_chain):
        n = len(layout[c])
        for run in _segments(local_by_chain[c], n, c in circular_chains):
            out.extend(layout[c][j] for j in run)
    return out


def _locals(gs: Iterable[int], units_by_g: Dict[int, ResidueUnit]) -> Dict[int, Set[int]]:
    out: Dict[int, Set[int]] = {}
    for g in gs:
        u = units_by_g[g]
        out.setdefault(u.chain, set()).add(u.index)
    return out


def build_windows(units: Sequence[ResidueUnit], flank_size: int, *,
                  circular_chains: Set[int] = frozenset()) -> List[FragmentSpec]:
    """One window ``[i-k, i+k]`` per residue to rebuild, clipped to the chain (one-sided at the
    termini, so unmapped tails extend to the chain end) or wrapped on circular chains."""
    layout = _layout(units)
    specs: List[FragmentSpec] = []
    for u in units:
        if not u.is_target:
            continue
        n, circ = len(layout[u.chain]), u.chain in circular_chains
        local = set()
        for d in range(-flank_size, flank_size + 1):
            j = u.index + d
            if circ:
                local.add(j % n)
            elif 0 <= j < n:
                local.add(j)
        specs.append(FragmentSpec(
            fragment_id="", chains=[u.chain],
            residue_indices=_ordered_globals({u.chain: local}, layout, circular_chains),
            target_residues=[u.global_index],
        ))
    return specs


def _union(specs: Sequence[FragmentSpec], units_by_g: Dict[int, ResidueUnit], layout: Dict[int, List[int]],
           circular_chains: Set[int], *, fill: bool) -> FragmentSpec:
    residues = {g for s in specs for g in s.residue_indices}
    local = _locals(residues, units_by_g)
    if fill:
        local = {c: _fill_single_gaps(v, len(layout[c]), c in circular_chains) for c, v in local.items()}
    ordered = _ordered_globals(local, layout, circular_chains)
    targets = {g for s in specs for g in s.target_residues}
    seen_links: List[CrosslinkInfo] = []
    for s in specs:
        for x in s.crosslinks:
            if all(x is not y for y in seen_links):
                seen_links.append(x)
    return FragmentSpec(
        fragment_id="", chains=sorted(local),
        residue_indices=ordered,
        target_residues=[g for g in ordered if g in targets],
        n_boundary=[a for s in specs for a in s.n_boundary],
        c_boundary=[a for s in specs for a in s.c_boundary],
        synthetic_caps=[c for s in specs for c in s.synthetic_caps],
        crosslinks=seen_links,
    )


def merge_windows(specs: Sequence[FragmentSpec], units: Sequence[ResidueUnit], *,
                  circular_chains: Set[int] = frozenset()) -> List[FragmentSpec]:
    """Merge windows that overlap or are separated by at most one residue (transitively); the
    gap residue joins the merged window."""
    units_by_g = {u.global_index: u for u in units}
    layout = _layout(units)
    groups: List[List[FragmentSpec]] = [[s] for s in specs]
    locals_: List[Dict[int, Set[int]]] = [_locals(s.residue_indices, units_by_g) for s in specs]

    def near(a: Dict[int, Set[int]], b: Dict[int, Set[int]]) -> bool:
        for c in set(a) & set(b):
            n, circ = len(layout[c]), c in circular_chains
            if any(_chain_distance(x, y, n, circ) <= 2 for x in a[c] for y in b[c]):
                return True
        return False

    merged = True
    while merged:
        merged = False
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                if near(locals_[i], locals_[j]):
                    groups[i].extend(groups.pop(j))
                    li, lj = locals_[i], locals_.pop(j)
                    for c, v in lj.items():
                        li.setdefault(c, set()).update(v)
                    merged = True
                    break
            if merged:
                break
    return [_union(g, units_by_g, layout, circular_chains, fill=True) for g in groups]


# ---------------------------------------------------------------------------
# Boundary atoms and cap fallback (§4.4)
# ---------------------------------------------------------------------------

def _n_side_atoms(prev: ResidueUnit) -> List[int]:
    return [prev.c_link] + list(prev.c_link_neighbours) if prev.c_link is not None else []


def _c_side_atoms(nxt: ResidueUnit) -> List[int]:
    return [nxt.n_link] + list(nxt.n_link_neighbours) if nxt.n_link is not None else []


def _side_problem(neighbour: ResidueUnit, inner: ResidueUnit, atoms: List[int]) -> Optional[str]:
    if neighbour.action != ResidueAction.KEEP:
        return "neighbour_rebuilt"
    if inner.template is not None and inner.template.break_before:
        return "template_break"
    if not atoms:
        return "no_link"
    if any(a not in neighbour.template_coords for a in atoms):
        return "missing_atoms"
    return None


def _n_side_problem(prev: ResidueUnit, first: ResidueUnit) -> Optional[str]:
    return _side_problem(prev, first, _n_side_atoms(prev))


def _c_side_problem(nxt: ResidueUnit) -> Optional[str]:
    return _side_problem(nxt, nxt, _c_side_atoms(nxt))


def assign_boundaries(spec: FragmentSpec, units: Sequence[ResidueUnit], *,
                      circular_chains: Set[int] = frozenset(),
                      max_extension: int = MAX_BOUNDARY_EXTENSION) -> bool:
    """Set the real boundary atoms of every window segment: the atom of the neighbouring residue
    bonded to the window, plus its heavy neighbours in that residue. For amino acids this is C, O, CA
    on the N side and N, CA (+ Pro CD or the N-methyl carbon) on the C side (Q5); other monomers are
    cut the same way at their link atom.

    A segment that cannot be cut on a side is extended outward by up to ``max_extension``
    residues; past that a synthetic ACE/NME cap is recorded. Termini of linear chains keep their
    real end groups. Returns True when the window was extended.
    """
    units_by_g = {u.global_index: u for u in units}
    layout = _layout(units)
    local = _locals(spec.residue_indices, units_by_g)
    targets = set(spec.target_residues)
    spec.n_boundary, spec.c_boundary, spec.synthetic_caps = [], [], []
    extended = False
    for c in sorted(local):
        n, circ = len(layout[c]), c in circular_chains
        at = lambda j: units_by_g[layout[c][j % n]]  # noqa: E731
        for run in _segments(local[c], n, circ):
            if circ and len(run) >= n:
                continue
            lo, hi, ext = run[0], run[-1], 0
            while circ or lo > 0:
                problem = _n_side_problem(at(lo - 1), at(lo))
                if problem is None:
                    spec.n_boundary.extend(_n_side_atoms(at(lo - 1)))
                    break
                if ext < max_extension and (lo - 1) % n not in local[c]:
                    lo, ext, extended = lo - 1, ext + 1, True
                    local[c].add(lo % n)
                    if at(lo).is_target:
                        targets.add(at(lo).global_index)
                    continue
                spec.synthetic_caps.append({"cap": "ACE", "side": "N", "residue": at(lo).label, "reason": problem,
                                            "atoms": _n_side_atoms(at(lo - 1))})
                break
            ext = 0
            while circ or hi < n - 1:
                problem = _c_side_problem(at(hi + 1))
                if problem is None:
                    spec.c_boundary.extend(_c_side_atoms(at(hi + 1)))
                    break
                if ext < max_extension and (hi + 1) % n not in local[c]:
                    hi, ext, extended = hi + 1, ext + 1, True
                    local[c].add(hi % n)
                    if at(hi).is_target:
                        targets.add(at(hi).global_index)
                    continue
                spec.synthetic_caps.append({"cap": "NME", "side": "C", "residue": at(hi).label, "reason": problem,
                                            "atoms": _c_side_atoms(at(hi + 1))})
                break
    if extended:
        spec.residue_indices = _ordered_globals(local, layout, circular_chains)
        spec.target_residues = [g for g in spec.residue_indices if g in targets]
    return extended


def attach_crosslinks(rd_mol: Chem.Mol, specs: List[FragmentSpec], units: Sequence[ResidueUnit],
                      crosslinks: Sequence[CrosslinkInfo], *,
                      circular_chains: Set[int] = frozenset()) -> List[FragmentSpec]:
    """Merge windows joined by a crosslink (``merged``); anchor the path from the crossing atom
    to the CA of a kept partner residue (``anchored``)."""
    units_by_g = {u.global_index: u for u in units}
    layout = _layout(units)
    specs = list(specs)
    merged_links: List[CrosslinkInfo] = []
    while True:
        owner = {g: k for k, s in enumerate(specs) for g in s.residue_indices}
        pair = next(
            ((x, owner[x.residues[0]], owner[x.residues[1]]) for x in crosslinks
             if x.residues[0] in owner and x.residues[1] in owner and owner[x.residues[0]] != owner[x.residues[1]]),
            None,
        )
        if pair is None:
            break
        x, k1, k2 = pair
        merged_links.append(x)
        joined = _union([specs[k1], specs[k2]], units_by_g, layout, circular_chains, fill=False)
        specs = [s for k, s in enumerate(specs) if k not in (k1, k2)] + [joined]

    owner = {g: k for k, s in enumerate(specs) for g in s.residue_indices}
    for x in crosslinks:
        k1, k2 = owner.get(x.residues[0]), owner.get(x.residues[1])
        if k1 is None and k2 is None:
            x.handling = None
            continue
        if k1 == k2:
            x.handling = "merged" if any(x is y for y in merged_links) else "internal"
            spec = specs[k1]
        else:
            spec = specs[k1 if k1 is not None else k2]
            side = 1 if k1 is not None else 0
            partner, atom = units_by_g[x.residues[side]], x.atoms[side]
            ca = partner.backbone.get("CA")
            path = list(Chem.GetShortestPath(rd_mol, atom, ca)) if ca is not None and ca != atom else [atom]
            members = set(partner.atom_indices)
            x.handling = "anchored"
            x.anchored_atoms = [a for a in path if a in members and a in partner.template_coords]
        if all(x is not y for y in spec.crosslinks):
            spec.crosslinks.append(x)
    return specs


# ---------------------------------------------------------------------------
# Anchors (§4.5)
# ---------------------------------------------------------------------------

def select_anchors(spec: FragmentSpec, units: Sequence[ResidueUnit],
                   anchor_atom_set: str) -> Dict[int, XYZ]:
    """Anchored atoms of a fragment, design idx -> template xyz.

    Boundary atoms and crosslink anchors always; for the window residues kept as is, the backbone
    (``backbone``), plus CB (``backbone_cb``) or every matched heavy atom (``flank_heavy``); for
    rebuilt residues, every matched atom when ``keep_matched``, else their backbone only when it is
    unchanged. Atoms without template coordinates are never anchors.
    """
    if anchor_atom_set not in ANCHOR_ATOM_SETS:
        raise ValueError(f"unknown anchor_atom_set {anchor_atom_set!r}")
    owner = {a: u for u in units for a in u.atom_indices}
    by_g = {u.global_index: u for u in units}
    anchors: Dict[int, XYZ] = {}

    def add(unit: ResidueUnit, atoms: Iterable[Optional[int]]) -> None:
        fixed = unit.fixed_coords()
        for a in atoms:
            if a is not None and a in fixed:
                anchors[a] = fixed[a]

    for a in spec.n_boundary + spec.c_boundary + [a for x in spec.crosslinks for a in x.anchored_atoms]:
        if a in owner:
            add(owner[a], [a])
    targets = set(spec.target_residues)
    for g in spec.residue_indices:
        u = by_g[g]
        backbone = [u.backbone.get(n) for n in BACKBONE_NAMES]
        if g in targets:
            if u.keep_matched:
                add(u, u.atom_indices)
            elif u.backbone_unchanged:
                add(u, backbone)
        elif anchor_atom_set == "flank_heavy":
            add(u, u.atom_indices)
        else:
            extra: List[Optional[int]] = []
            if anchor_atom_set == "backbone_cb":
                extra = list(u.cb_atoms)
            add(u, backbone + extra)
    return anchors


# ---------------------------------------------------------------------------
# Whole plan
# ---------------------------------------------------------------------------

def _atom_labels(units: Sequence[ResidueUnit]) -> Dict[int, str]:
    return {a: f"{u.label}:{u.atom_names.get(a) or a}" for u in units for a in u.atom_indices}


def build_rebuild_plan(
    rd_mol: Chem.Mol,
    pp_mol: Any,
    mappings: Dict[int, ChainMapping],
    template_options: Any,
    *,
    backbone_by_chain: Dict[int, List[Dict[str, Any]]],
) -> RebuildPlan:
    """Classification, crosslinks, windows, boundaries, anchors and routing (plan §4.1 steps 1–3).

    ``template_options`` is a ``TemplateOptions`` (``flank_size``, ``anchor_atom_set``,
    ``max_rebuild_fraction``, ``template_mode``). ``rd_mol`` is the designed molecule; only its
    heavy atoms are used.
    """
    units = classify_residues(rd_mol, pp_mol, mappings, template_options, backbone_by_chain=backbone_by_chain)
    circular = find_circular_chains(rd_mol, units)
    crosslinks = find_crosslinks(rd_mol, units, circular)
    apply_new_crosslinks(units, crosslinks)

    flank = int(template_options.flank_size)
    specs = merge_windows(build_windows(units, flank, circular_chains=circular), units, circular_chains=circular)
    for _ in range(len(units) + 1):
        extended = [assign_boundaries(s, units, circular_chains=circular) for s in specs]
        if not any(extended):
            break
        merged = merge_windows(specs, units, circular_chains=circular)
        if len(merged) == len(specs):
            break
        specs = merged
    specs = attach_crosslinks(rd_mol, specs, units, crosslinks, circular_chains=circular)
    specs.sort(key=lambda s: min(s.residue_indices))
    for k, spec in enumerate(specs, start=1):
        spec.fragment_id = f"F{k}"
        spec.anchors = select_anchors(spec, units, template_options.anchor_atom_set)
    labels = _atom_labels(units)
    by_g = {u.global_index: u for u in units}
    n_targets = sum(1 for u in units if u.is_target)
    fraction = n_targets / len(units) if units else 0.0
    max_fraction = float(template_options.max_rebuild_fraction)
    requested = str(template_options.template_mode)
    reasons: List[str] = []
    if requested == "global_restrained":
        reasons.append("requested")
    if fraction > max_fraction:
        reasons.append("rebuild_fraction_above_max")
    layout = _layout(units)
    unmapped = sorted(c for c, members in layout.items()
                      if all(by_g[g].action == ResidueAction.UNMAPPED for g in members))
    if unmapped:
        reasons.append("unmapped_chain")
    mode = "global_restrained" if reasons else "local_rebuild"

    errors = [
        {
            "code": "crosslink_incompatible_with_template", "severity": "error",
            "residues": [by_g[g].label for g in x.residues],
            "template_distance": x.template_distance, "allowed_distance": x.allowed_distance,
            "message": (
                f"Crosslink {labels.get(x.atoms[0])}–{labels.get(x.atoms[1])} is not in the template: "
                f"its ends are {x.template_distance} Å apart there (at most {x.allowed_distance} Å can be "
                "closed). Use template_mode='global_restrained' or change the mapping."
            ),
        }
        for x in crosslinks if x.status == "incompatible"
    ]
    warnings = [
        {
            "code": "cap_fallback", "severity": "warning", "fragment_id": s.fragment_id, **cap,
            "atoms": [labels.get(a) for a in cap.get("atoms", [])],
            "message": (
                f"Fragment {s.fragment_id}: no anchored {cap['side']}-side cut next to {cap['residue']} "
                f"({cap['reason']}); a synthetic {cap['cap']} cap will be used."
            ),
        }
        for s in specs for cap in s.synthetic_caps
    ]
    if unmapped:
        warnings.append({
            "code": "unmapped_chain", "severity": "info", "chains": unmapped,
            "message": "Chain(s) " + ", ".join(str(c + 1) for c in unmapped)
                       + " have no template residue; the global restrained mode is used.",
        })
    return RebuildPlan(
        mode=mode, requested_mode=requested, route_reasons=reasons, units=units, fragments=specs,
        crosslinks=crosslinks, circular_chains=sorted(circular), rebuild_fraction=fraction,
        max_rebuild_fraction=max_fraction, flank_size=flank,
        anchor_atom_set=str(template_options.anchor_atom_set),
        errors=errors, warnings=warnings, atom_labels=labels,
    )
