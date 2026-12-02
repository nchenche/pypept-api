"""Placement, scoring and grafting of fragment conformers (plan §4.6, PR 8; energy term PR 9).

Conformers are embedded around the anchors' centroid, superposed onto the template anchor
points, scored in the context of the atoms already placed in the full molecule, and the best one
is copied into the full molecule.

The energy term (:class:`ContextEnergy`) minimises the grafted atoms for
``context_minimize_steps`` in their placed neighbourhood (every other atom fixed) and keeps the
minimised coordinates in the fragment conformer, so the chosen candidate is grafted relaxed.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Set

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D

from app.lib.embedding.fragments import Fragment, cut_submol
from app.lib.embedding.minimize import MMFF_VARIANTS, hydrogens_of, minimize_movable, mmff_properties
from app.lib.embedding.validate import stereo_mismatches

ANCHOR_RMSD_FLAG = 0.5     # Å; a candidate above this is flagged (§4.6)
CLASH_WEIGHT = 100.0       # w in score = energy + w * clash_score
STEREO_PENALTY = 1e6       # a candidate that inverts a stereocentre is never preferred
MIN_BOND_SEPARATION = 4    # clash pairs must be more than three bonds apart
MAX_REPORTED_CLASHES = 10
CONTEXT_CUTOFF = 6.0       # Å; placed atoms this close to a grafted atom of any candidate form the context


@dataclass
class Candidate:
    conf_id: int
    anchor_rmsd: float
    clash_score: float = 0.0
    energy: Optional[float] = None
    score: float = 0.0
    flags: List[str] = field(default_factory=list)
    stereo_mismatches: List[Dict[str, Any]] = field(default_factory=list)
    worst_clashes: List[Dict[str, Any]] = field(default_factory=list)

    @property
    def acceptable(self) -> bool:
        return not self.stereo_mismatches

    def to_dict(self) -> Dict[str, Any]:
        out = asdict(self)
        out["anchor_rmsd"] = round(self.anchor_rmsd, 4)
        out["clash_score"] = round(self.clash_score, 4)
        out["score"] = round(self.score, 4)
        if self.energy is not None:
            out["energy"] = round(self.energy, 3)
        return out


def kabsch_transform(probe: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """4x4 rigid transform moving ``probe`` points onto ``ref`` (least squares, no reflection)."""
    pc, rc = probe.mean(axis=0), ref.mean(axis=0)
    h = (probe - pc).T @ (ref - rc)
    u, _s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T)) or 1.0
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    out = np.eye(4)
    out[:3, :3] = rot
    out[:3, 3] = rc - rot @ pc
    return out


def place_candidates(frag: Fragment, conf_ids: Iterable[int]) -> List[Candidate]:
    """Superpose each conformer onto the template anchor points (in place) and measure the anchor RMSD.

    With fewer than three anchors the rotation is undefined; the conformer is then only
    translated back from the centred embedding frame (with random starting coordinates, the
    mode A default, RDKit keeps the coordMap atoms where asked).
    """
    idx = sorted(frag.anchor_points)
    ref = np.array([[frag.anchor_points[i].x, frag.anchor_points[i].y, frag.anchor_points[i].z] for i in idx])
    out: List[Candidate] = []
    for cid in conf_ids:
        conf = frag.mol.GetConformer(int(cid))
        if len(idx) >= 3:
            probe = np.array([list(conf.GetAtomPosition(i)) for i in idx])
            transform = kabsch_transform(probe, ref)
        else:
            transform = np.eye(4)
            transform[:3, 3] = [frag.centroid.x, frag.centroid.y, frag.centroid.z]
        rdMolTransforms.TransformConformer(conf, transform)
        if idx:
            moved = np.array([list(conf.GetAtomPosition(i)) for i in idx])
            rmsd = float(np.sqrt(((moved - ref) ** 2).sum(axis=1).mean()))
        else:
            rmsd = 0.0
        cand = Candidate(conf_id=int(cid), anchor_rmsd=rmsd)
        if rmsd > ANCHOR_RMSD_FLAG:
            cand.flags.append("anchor_rmsd_high")
        out.append(cand)
    return out


def _vdw(mol: Chem.Mol) -> np.ndarray:
    table = Chem.GetPeriodicTable()
    return np.array([table.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])


class GraftContext:
    """The full heavy-atom molecule being assembled: one conformer, the set of placed atoms, and
    the per-molecule data reused by every candidate (topological distances, radii, graph stereo)."""

    def __init__(self, full_heavy: Chem.Mol, *, stereo_reference: Optional[Dict[int, str]] = None):
        if full_heavy.GetNumConformers() == 0:
            full_heavy.AddConformer(Chem.Conformer(full_heavy.GetNumAtoms()), assignId=True)
        self.mol = full_heavy
        self.conf = full_heavy.GetConformer()
        self.conf.Set3D(True)
        self.placed: Set[int] = set()
        self.topo = Chem.GetDistanceMatrix(full_heavy)
        self.radii = _vdw(full_heavy)
        self.stereo_reference = stereo_reference or {}

    def set_position(self, idx: int, xyz) -> None:
        self.conf.SetAtomPosition(int(idx), Point3D(float(xyz[0]), float(xyz[1]), float(xyz[2])))
        self.placed.add(int(idx))

    def positions(self) -> np.ndarray:
        return np.array(self.conf.GetPositions())


def _candidate_positions(frag: Fragment, conf_id: int, atoms: Iterable[int]) -> Dict[int, np.ndarray]:
    conf = frag.mol.GetConformer(int(conf_id))
    return {a: np.array(list(conf.GetAtomPosition(frag.full_to_frag[a]))) for a in atoms}


class ContextEnergy:
    """Force-field energy of a fragment's grafted atoms in their placed neighbourhood (§4.6).

    The context is the grafted atoms plus every placed atom within ``cutoff`` of a grafted atom
    of any candidate, so all candidates of a fragment share one topology (energies compare, and
    the MMFF typing is done once). Cut bonds are completed with hydrogens; hydrogens are placed
    with ``addCoords``. Only the grafted atoms and their hydrogens move.
    """

    def __init__(self, ctx: "GraftContext", frag: Fragment, graft_atoms: Iterable[int],
                 conf_ids: Iterable[int], *, force_field: str = "MMFF94", steps: int = 200,
                 cutoff: float = CONTEXT_CUTOFF):
        self.graft = sorted(graft_atoms)
        self.steps = int(steps)
        self.force_field = force_field
        self.used_force_field: Optional[str] = None
        self._props: Any = None
        self._typed = False
        others = sorted(ctx.placed - set(self.graft))
        near: Set[int] = set()
        if self.graft and others:
            cand = np.concatenate([
                np.array(list(_candidate_positions(frag, cid, self.graft).values())) for cid in conf_ids
            ]) if conf_ids else np.zeros((0, 3))
            if len(cand):
                o = ctx.positions()[others]
                dmin = np.min(np.linalg.norm(o[:, None, :] - cand[None, :, :], axis=-1), axis=1)
                near = {others[i] for i in np.nonzero(dmin < cutoff)[0]}
        self.atoms = sorted(set(self.graft) | near)
        self.sub, self.sub_to_full, _cut = cut_submol(ctx.mol, self.atoms, keep_conformer=True)
        self.full_to_sub = {f: s for s, f in self.sub_to_full.items()}

    def evaluate(self, frag: Fragment, cand: "Candidate") -> Optional[float]:
        """Minimise the candidate's grafted atoms in the context, write the minimised positions
        back into the fragment conformer and return the energy (``None`` without parameters)."""
        if not self.graft:
            return None
        sub = Chem.Mol(self.sub)
        conf = sub.GetConformer()
        for a, xyz in _candidate_positions(frag, cand.conf_id, self.graft).items():
            conf.SetAtomPosition(self.full_to_sub[a], Point3D(*map(float, xyz)))
        mol_h = Chem.AddHs(sub, addCoords=True)
        if not self._typed:
            self._typed = True
            if self.force_field in MMFF_VARIANTS:
                self._props = mmff_properties(mol_h, self.force_field)
                if self._props is None:
                    self.force_field = "UFF"
        heavy = [self.full_to_sub[a] for a in self.graft]
        movable = set(heavy) | hydrogens_of(mol_h, heavy)
        energy, name = minimize_movable(mol_h, movable, steps=self.steps, force_field=self.force_field,
                                        mmff_props=self._props)
        if energy is None:
            return None
        self.used_force_field = name
        pos = mol_h.GetConformer().GetPositions()
        fconf = frag.mol.GetConformer(int(cand.conf_id))
        for a, s in zip(self.graft, heavy):
            fconf.SetAtomPosition(frag.full_to_frag[a], Point3D(*map(float, pos[s])))
        return energy


def score_in_context(ctx: GraftContext, frag: Fragment, cand: Candidate, graft_atoms: Iterable[int], *,
                     clash_factor: float, energy: Optional[ContextEnergy] = None) -> Candidate:
    """Energy of the grafted atoms (with ``energy``: context minimisation first, the candidate
    keeps the minimised coordinates), clash score of the grafted atoms against the placed atoms,
    stereo check of the grafted stereocentres, and the combined score (lower is better)."""
    graft_atoms = sorted(graft_atoms)
    if energy is not None:
        try:
            cand.energy = energy.evaluate(frag, cand)
        except Exception:  # noqa: BLE001 - a scoring term must not abort the rebuild
            cand.energy = None
        if cand.energy is None and "energy_unavailable" not in cand.flags:
            cand.flags.append("energy_unavailable")
    new = _candidate_positions(frag, cand.conf_id, graft_atoms)
    others = sorted(ctx.placed - set(graft_atoms))
    clash, pairs = 0.0, []
    if graft_atoms and others:
        g = np.array([new[a] for a in graft_atoms])
        o = ctx.positions()[others]
        d = np.linalg.norm(g[:, None, :] - o[None, :, :], axis=-1)
        lim = clash_factor * (ctx.radii[graft_atoms][:, None] + ctx.radii[others][None, :])
        far = ctx.topo[np.ix_(graft_atoms, others)] >= MIN_BOND_SEPARATION
        overlap = np.where(far, np.clip(lim - d, 0.0, None), 0.0)
        clash = float((overlap ** 2).sum())
        for i, j in zip(*np.nonzero(overlap)):
            pairs.append((float(overlap[i, j]), graft_atoms[i], others[j], float(d[i, j])))
    cand.clash_score = clash
    cand.worst_clashes = [
        {"atoms": [a, b], "distance": round(dist, 3), "overlap": round(ov, 3)}
        for ov, a, b, dist in sorted(pairs, reverse=True)[:MAX_REPORTED_CLASHES]
    ]
    if clash > 0 and "clash" not in cand.flags:
        cand.flags.append("clash")

    cand.stereo_mismatches = []
    touched = set(graft_atoms)
    for a in graft_atoms:
        touched.update(nb.GetIdx() for nb in ctx.mol.GetAtomWithIdx(a).GetNeighbors())
    centres = sorted(a for a in touched if a in ctx.stereo_reference)
    if centres:
        known = ctx.placed | set(graft_atoms)
        checkable = [a for a in centres
                     if all(nb.GetIdx() in known for nb in ctx.mol.GetAtomWithIdx(a).GetNeighbors())]
        if checkable:
            probe = Chem.Mol(ctx.mol)
            conf = probe.GetConformer()
            for a, xyz in new.items():
                conf.SetAtomPosition(a, Point3D(*map(float, xyz)))
            ref = {a: ctx.stereo_reference[a] for a in checkable}
            cand.stereo_mismatches = stereo_mismatches(probe, ref)
    if cand.stereo_mismatches and "stereo_mismatch" not in cand.flags:
        cand.flags.append("stereo_mismatch")

    cand.score = (cand.energy or 0.0) + CLASH_WEIGHT * clash + cand.anchor_rmsd
    if cand.stereo_mismatches:
        cand.score += STEREO_PENALTY
    return cand


def graft(ctx: GraftContext, frag: Fragment, conf_id: int, atoms: Iterable[int]) -> None:
    """Copy the coordinates of ``atoms`` (full indices) from fragment conformer ``conf_id``."""
    for a, xyz in _candidate_positions(frag, conf_id, atoms).items():
        ctx.set_position(a, xyz)


def graft_atoms_for(frag: Fragment, residue_atoms: Dict[int, List[int]], scope: str) -> Set[int]:
    """Atoms copied from the chosen conformer: the target residues (``targets``) or the whole
    window (``window``), never the anchors (they keep their template coordinates) nor cap atoms."""
    if scope == "targets":
        atoms = {a for g in frag.spec.target_residues for a in residue_atoms.get(g, [])}
    elif scope == "window":
        atoms = set(frag.window_atoms)
    else:
        raise ValueError(f"unknown graft_scope {scope!r}")
    return atoms - set(frag.spec.anchors) - frag.cap_atoms
