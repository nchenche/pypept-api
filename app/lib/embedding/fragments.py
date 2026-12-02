"""Fragment extraction and capping for local rebuild (plan §4.4, PR 8).

A fragment is the sub-molecule embedded for one ``FragmentSpec``: every heavy atom of the window
residues, the real boundary atoms (link atom of each neighbour + its heavy neighbours), the
crosslink anchor paths and, where the plan fell back to a synthetic cap, the neighbour's link
atoms without anchors. Built from the neighbour's real atoms, the caps are exactly acetyl (C, O,
CA) and N-methyl amide (N, CA [+ Pro CD / N-methyl C]) for amino acids, and keep the chemistry of
the link for other monomers.

Atoms that lose a heavy neighbour ("cut atoms") get their valence completed with hydrogens:
the boundary CA becomes a methyl. Formal charges and the explicit H counts of the other atoms
come from the full (protonated) molecule.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Geometry import Point3D

from app.lib.embedding.rebuild_plan import FragmentSpec

FULL_IDX_PROP = "full_idx"
XYZ = Tuple[float, float, float]


@dataclass
class Fragment:
    spec: FragmentSpec
    mol: Chem.Mol                                  # heavy atoms + explicit Hs, sanitised, no conformer
    frag_to_full: Dict[int, int]                   # heavy fragment atom -> full heavy atom
    full_to_frag: Dict[int, int]
    coord_map: Dict[int, Point3D]                  # fragment idx -> anchor point centred at the anchors' centroid
    anchor_points: Dict[int, Point3D]              # fragment idx -> anchor point in the template frame
    centroid: Point3D
    window_atoms: Set[int] = field(default_factory=set)   # full idx of the window residues' atoms
    cap_atoms: Set[int] = field(default_factory=set)      # full idx of synthetic cap atoms (never grafted)
    cut_atoms: List[int] = field(default_factory=list)    # full idx of atoms that lost a heavy neighbour
    caps: List[Dict] = field(default_factory=list)        # synthetic caps actually built

    @property
    def n_heavy(self) -> int:
        return len(self.frag_to_full)


def planarize_trigonal_anchors(
    mol: Chem.Mol, points: Mapping[int, Point3D],
) -> Tuple[Dict[int, Point3D], Dict[int, float]]:
    """Anchor points with every fully anchored trigonal (sp2, three neighbours) centre moved onto
    the plane of its three neighbours, and the shift of each moved centre (Å).

    Template coordinates leave such centres slightly pyramidal (0.01–0.07 Å on the benchmark
    templates). With all four atoms held by the coordMap, ETKDG cannot flatten them and its
    planarity check after the ETK stage rejects every attempt (``ETK_MINIMIZATION``). The input
    mapping is not modified."""
    out: Dict[int, Point3D] = dict(points)
    shifts: Dict[int, float] = {}
    for atom in mol.GetAtoms():
        if atom.GetHybridization() != Chem.HybridizationType.SP2 or atom.GetDegree() != 3:
            continue
        idx = atom.GetIdx()
        nbrs = [n.GetIdx() for n in atom.GetNeighbors()]
        if idx not in points or any(n not in points for n in nbrs):
            continue
        centre = points[idx]
        a, b, c = (points[n] for n in nbrs)
        normal = (b - a).CrossProduct(c - a)
        if normal.Length() < 1e-8:
            continue
        normal.Normalize()
        dist = (centre - a).DotProduct(normal)
        if abs(dist) < 1e-6:
            continue
        out[idx] = centre - normal * dist
        shifts[idx] = abs(dist)
    return out, shifts


def residue_atoms_from_pdb_info(mol: Chem.Mol, residues: Iterable[int]) -> Dict[int, List[int]]:
    """Heavy atoms of each global residue index (PDB residue number - 1)."""
    wanted = set(residues)
    out: Dict[int, List[int]] = {g: [] for g in wanted}
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if atom.GetAtomicNum() > 1 and info is not None and info.GetResidueNumber() - 1 in wanted:
            out[info.GetResidueNumber() - 1].append(atom.GetIdx())
    return out


def fragment_atom_set(spec: FragmentSpec, residue_atoms: Mapping[int, Sequence[int]]) -> Tuple[Set[int], Set[int], Set[int]]:
    """``(all atoms, window atoms, cap atoms)`` of a fragment, as full heavy indices."""
    window = {a for g in spec.residue_indices for a in residue_atoms.get(g, [])}
    caps = {a for cap in spec.synthetic_caps for a in cap.get("atoms", [])} - window
    extra = set(spec.n_boundary) | set(spec.c_boundary)
    extra |= {a for x in spec.crosslinks for a in x.anchored_atoms}
    return window | extra | caps, window, caps


def cut_submol(
    mol_heavy: Chem.Mol,
    keep: Iterable[int],
    *,
    keep_conformer: bool = False,
) -> Tuple[Chem.Mol, Dict[int, int], List[int]]:
    """Heavy-atom sub-molecule of ``keep`` (sanitised, no explicit H atoms).

    Returns ``(submol, sub_to_full, cut atoms as full indices)``. Atoms that lose a heavy
    neighbour get their valence completed with implicit hydrogens and lose their chiral tag; the
    others keep the H counts and formal charges of ``mol_heavy``. The cut is made on the Kekulé
    form: a cut through an aromatic system would otherwise leave aromatic atoms outside a ring.
    """
    keep = set(int(a) for a in keep)
    src = Chem.Mol(mol_heavy)
    if not keep_conformer:
        src.RemoveAllConformers()
    Chem.Kekulize(src, clearAromaticFlags=True)
    for atom in src.GetAtoms():
        atom.SetIntProp(FULL_IDX_PROP, atom.GetIdx())

    cut = sorted(
        a for a in keep
        if any(nb.GetIdx() not in keep for nb in src.GetAtomWithIdx(a).GetNeighbors())
    )
    rw = Chem.RWMol(src)
    for idx in sorted(set(range(src.GetNumAtoms())) - keep, reverse=True):
        rw.RemoveAtom(idx)

    sub_to_full: Dict[int, int] = {}
    cut_set = set(cut)
    for atom in rw.GetAtoms():
        full = atom.GetIntProp(FULL_IDX_PROP)
        sub_to_full[atom.GetIdx()] = full
        if full in cut_set:
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.SetNumRadicalElectrons(0)
    sub = rw.GetMol()
    Chem.SanitizeMol(sub)
    return sub, sub_to_full, cut


def extract_fragment(
    rd_mol_heavy: Chem.Mol,
    spec: FragmentSpec,
    *,
    residue_atoms: Optional[Mapping[int, Sequence[int]]] = None,
) -> Fragment:
    """Build the fragment of ``spec`` from the full heavy-atom molecule (plan §4.4).

    ``residue_atoms`` maps global residue indices to heavy atom indices (``ResidueUnit.atom_indices``);
    by default it is read from the PDB residue numbers.
    """
    if any(a.GetAtomicNum() == 1 for a in rd_mol_heavy.GetAtoms()):
        raise ValueError("extract_fragment expects a heavy-atom molecule (use Chem.RemoveHs)")
    if residue_atoms is None:
        residue_atoms = residue_atoms_from_pdb_info(rd_mol_heavy, spec.residue_indices)
    keep, window, cap_atoms = fragment_atom_set(spec, residue_atoms)
    if not keep:
        raise ValueError(f"fragment {spec.fragment_id} has no atom")
    missing_anchors = sorted(set(spec.anchors) - keep)
    if missing_anchors:
        raise ValueError(f"fragment {spec.fragment_id}: anchors outside the fragment {missing_anchors}")

    frag, frag_to_full, cut = cut_submol(rd_mol_heavy, keep)
    frag = Chem.AddHs(frag, addCoords=False)
    full_to_frag = {full: f for f, full in frag_to_full.items()}

    anchor_points = {
        full_to_frag[a]: Point3D(float(x), float(y), float(z)) for a, (x, y, z) in spec.anchors.items()
    }
    if anchor_points:
        n = len(anchor_points)
        cx = sum(p.x for p in anchor_points.values()) / n
        cy = sum(p.y for p in anchor_points.values()) / n
        cz = sum(p.z for p in anchor_points.values()) / n
    else:
        cx = cy = cz = 0.0
    coord_map = {i: Point3D(p.x - cx, p.y - cy, p.z - cz) for i, p in anchor_points.items()}

    caps = [
        {**cap, "atoms": [a for a in cap.get("atoms", []) if a in keep]}
        for cap in spec.synthetic_caps if cap.get("atoms")
    ]
    return Fragment(
        spec=spec, mol=frag, frag_to_full=frag_to_full, full_to_frag=full_to_frag,
        coord_map=coord_map, anchor_points=anchor_points, centroid=Point3D(cx, cy, cz),
        window_atoms=window, cap_atoms=cap_atoms, cut_atoms=cut, caps=caps,
    )
