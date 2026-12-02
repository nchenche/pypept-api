"""Template-derived distance bounds, pre-flight conflicts and cis detection (plan §5).

All functions work on anchors ``{designed atom index: Point3D}``; distances are frame-invariant,
so centred or original template coordinates give the same results.
"""

from __future__ import annotations

import itertools
from dataclasses import asdict, dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem, DistanceGeometry
from rdkit.Chem import rdDistGeom
from rdkit.Geometry import Point3D

Anchors = Dict[int, Point3D]

WIDEN_EPS = 0.05          # Å, margin kept around template distances when widening
HBOND_NO_MAX = 3.5        # Å, N···O anchor pairs closer than this are treated as H-bonds
HBOND_NO_MIN = 2.5        # Å, closer N···O pairs are clashes, not H-bonds
BOND_LENGTH_TOLERANCE = 0.15  # Å, bonded-pair deviations below this are force-field length differences
HBOND_H_O_LOWER = 1.6     # Å, lower bound for H(N)···O of those H-bonds
CIS_THRESHOLD_DEG = 30.0


@dataclass
class BoundsConflict:
    i: int
    j: int
    label_i: str
    label_j: str
    distance: float
    lower: float
    upper: float
    violation: float
    # "bond_length": bonded atoms (e.g. RDKit's amide C-N bounds are 1.41-1.43 Å while experimental
    # peptide bonds are ~1.33 Å); "hbond": backbone N···O closer than the default lower bound
    # (normal in helices and sheets). Both are expected with experimental templates and handled by
    # the template-consistent bounds; "geometry": any other conflict.
    kind: str = "geometry"

    def to_dict(self) -> Dict[str, Any]:
        return {k: (round(v, 3) if isinstance(v, float) else v) for k, v in asdict(self).items()}


def atom_label(mol: Chem.Mol, idx: int) -> str:
    atom = mol.GetAtomWithIdx(idx)
    info = atom.GetPDBResidueInfo()
    if info is None:
        return f"{atom.GetSymbol()}{idx}"
    chain = info.GetChainId().strip()
    prefix = f"{chain}:" if chain else ""
    return f"{prefix}{info.GetResidueName().strip()}{info.GetResidueNumber()}:{info.GetName().strip()}"


def default_bounds(mol: Chem.Mol, *, use_macrocycle_14config: bool = True) -> np.ndarray:
    """Topological bounds as RDKit builds them for embedding (trans amides forced, unsmoothed).

    Upper bounds are in the upper triangle (``bm[i, j]`` with ``i < j``), lower bounds in the lower one.
    """
    return rdDistGeom.GetMoleculeBoundsMatrix(
        mol, set15bounds=True, scaleVDW=False, doTriangleSmoothing=False,
        useMacrocycle14config=use_macrocycle_14config,
    )


def _pairs(anchors: Anchors) -> Iterable[Tuple[int, int, float]]:
    for i, j in itertools.combinations(sorted(anchors), 2):
        yield i, j, (anchors[i] - anchors[j]).Length()


def preflight_conflicts(
    mol: Chem.Mol, anchors: Anchors, *, slack: float = WIDEN_EPS, bounds: Optional[np.ndarray] = None,
    use_macrocycle_14config: bool = True,
) -> List[BoundsConflict]:
    """Anchor pairs whose template distance lies outside the default bounds by more than ``slack``.

    Sorted with ``geometry`` conflicts first, then by decreasing violation.
    """
    bm = bounds if bounds is not None else default_bounds(mol, use_macrocycle_14config=use_macrocycle_14config)
    conflicts = []
    for i, j, d in _pairs(anchors):
        upper, lower = float(bm[i, j]), float(bm[j, i])
        violation = max(lower - d, d - upper)
        if violation > slack:
            symbols = {mol.GetAtomWithIdx(i).GetSymbol(), mol.GetAtomWithIdx(j).GetSymbol()}
            is_hbond = symbols == {"N", "O"} and HBOND_NO_MIN <= d < min(lower, HBOND_NO_MAX)
            if mol.GetBondBetweenAtoms(int(i), int(j)) is not None and violation < BOND_LENGTH_TOLERANCE:
                kind = "bond_length"
            else:
                kind = "hbond" if is_hbond else "geometry"
            conflicts.append(
                BoundsConflict(i, j, atom_label(mol, i), atom_label(mol, j), d, lower, upper, violation, kind))
    return sorted(conflicts, key=lambda c: (c.kind != "geometry", -c.violation))


def _hbond_hydrogen_pairs(mol: Chem.Mol, i: int, j: int, d: float) -> List[Tuple[int, int]]:
    ai, aj = mol.GetAtomWithIdx(i), mol.GetAtomWithIdx(j)
    if {ai.GetSymbol(), aj.GetSymbol()} != {"N", "O"} or d >= HBOND_NO_MAX:
        return []
    n_atom, o_atom = (ai, aj) if ai.GetSymbol() == "N" else (aj, ai)
    return [(h.GetIdx(), o_atom.GetIdx()) for h in n_atom.GetNeighbors() if h.GetAtomicNum() == 1]


def template_bounds(
    mol: Chem.Mol,
    anchors: Anchors,
    *,
    tolerance: Optional[float] = None,
    use_macrocycle_14config: bool = True,
) -> Tuple[Optional[np.ndarray], Dict[str, Any]]:
    """Bounds that contain the template anchor distances, smoothed and ready for ``SetBoundsMat``.

    - Each anchor-pair interval is widened to contain ``d ± WIDEN_EPS``.
    - For backbone H-bonds (N···O < 3.5 Å), the H(N)···O lower bound is lowered to 1.6 Å
      (smoothing then raises it to the geometric minimum, ~1.75 Å).
    - With ``tolerance``, anchor pairs are then tightened to ``d ± tolerance``.
    When the anchors come from a real geometry of the molecule, the smoothed bounds still contain
    every anchor distance; anchors that contradict the topology of the non-anchored atoms can be
    tightened again by smoothing (they are what ``preflight_conflicts`` reports).
    Returns ``(None, info)`` if triangle smoothing fails (``info["smoothing_ok"] = False``).
    """
    bm = default_bounds(mol, use_macrocycle_14config=use_macrocycle_14config)
    widened = hbond_pairs = tightened = 0
    for i, j, d in _pairs(anchors):
        if d - WIDEN_EPS < bm[j, i]:
            bm[j, i] = d - WIDEN_EPS
            widened += 1
        if d + WIDEN_EPS > bm[i, j]:
            bm[i, j] = d + WIDEN_EPS
            widened += 1
        for h, o in _hbond_hydrogen_pairs(mol, i, j, d):
            a, b = sorted((h, o))
            if bm[b, a] > HBOND_H_O_LOWER:
                bm[b, a] = HBOND_H_O_LOWER
                hbond_pairs += 1
        if tolerance is not None:
            lower, upper = max(bm[j, i], d - tolerance), min(bm[i, j], d + tolerance)
            if (lower, upper) != (bm[j, i], bm[i, j]):
                tightened += 1
            bm[j, i], bm[i, j] = lower, upper
    smoothing_ok = bool(DistanceGeometry.DoTriangleSmoothing(bm))
    info = {
        "anchors": len(anchors), "widened_bounds": widened, "hbond_pairs_relaxed": hbond_pairs,
        "tightened_pairs": tightened, "tolerance": tolerance, "smoothing_ok": smoothing_ok,
    }
    return (bm if smoothing_ok else None), info


def bounds_digest(bm: Optional[np.ndarray]) -> Optional[str]:
    if bm is None:
        return None
    import hashlib

    return hashlib.sha256(np.round(bm, 3).tobytes()).hexdigest()[:12]


def omega_deg(p0: Point3D, p1: Point3D, p2: Point3D, p3: Point3D) -> float:
    b0 = np.array([p0.x - p1.x, p0.y - p1.y, p0.z - p1.z])
    b1 = np.array([p2.x - p1.x, p2.y - p1.y, p2.z - p1.z])
    b2 = np.array([p3.x - p2.x, p3.y - p2.y, p3.z - p2.z])
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def cis_peptide_bonds(
    mol: Chem.Mol,
    backbone: Sequence[Dict[str, int]],
    anchors: Anchors,
    *,
    threshold_deg: float = CIS_THRESHOLD_DEG,
) -> List[Dict[str, Any]]:
    """Peptide bonds between consecutive designed residues whose template ω is cis.

    ``backbone`` lists the designed residues of one chain in order (``{"N", "CA", "C", ...}`` or
    ``{}`` for non-amino acids). Only bonds with CA(i), C(i), N(i+1), CA(i+1) all anchored count.
    """
    out = []
    for prev, cur in zip(backbone, backbone[1:]):
        if not prev or not cur:
            continue
        idx = (prev.get("CA"), prev.get("C"), cur.get("N"), cur.get("CA"))
        if any(i is None or i not in anchors for i in idx):
            continue
        if mol.GetBondBetweenAtoms(int(idx[1]), int(idx[2])) is None:
            continue
        w = omega_deg(*(anchors[i] for i in idx))
        if abs(w) < threshold_deg:
            out.append({"residue": atom_label(mol, int(idx[2])).rsplit(":", 1)[0], "omega_deg": round(w, 1)})
    return out


def anchors_centroid_distance(anchors: Anchors) -> float:
    if not anchors:
        return 0.0
    xyz = np.array([[p.x, p.y, p.z] for p in anchors.values()])
    return float(np.linalg.norm(xyz.mean(axis=0)))
