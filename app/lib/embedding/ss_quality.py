"""How well an embedded structure matches its secondary-structure constraints (``ss_quality``).

One metric set for every SS method (``legacy``, ``ideal_segments``), shared by the job log and the
SS benchmark (``scripts/bench_embedding.py``). Definitions follow the SS study (``ss_metrics.py``):

- ``helix_hbonds``: O(i)···N(i+4) inside each helix segment; a distance in 2.7–3.3 Å is an intact
  α-helix H-bond.
- ``phi_psi``: deviation from the target φ/ψ of each segment residue (same targets as the ideal
  builder, including proline φ). φ is measured from the second residue of a segment, ψ up to the
  second-to-last one, so only angles whose four atoms are inside the segment count.
- ``heavy_clashes``: heavy-atom pairs more than 3 bonds apart and closer than 2.5 Å.
- ``stereo_inverted``: stereocentres whose 3D handedness differs from the molecular graph.
"""
from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Sequence

import numpy as np
from rdkit import Chem

from app.lib.embedding.ss_segments import DroppedSegment, SSSegment, residue_targets
from app.lib.embedding.validate import dihedral_deg, graph_stereo, stereo_mismatches

HELIX_HBOND_RANGE = (2.7, 3.3)  # Å, O(i)···N(i+4) of an intact α-helix H-bond
CLASH_DISTANCE = 2.5            # Å, heavy atoms closer than this are clashing
CLASH_MIN_BONDS = 3             # pairs within this many bonds are never clashes


def _angle_error(value: float, target: float) -> float:
    return abs((value - target + 180.0) % 360.0 - 180.0)


def _summary(values: Sequence[float]) -> Dict[str, Any]:
    if not values:
        return {"n": 0, "mae": None, "max": None}
    arr = np.asarray(values, dtype=float)
    return {"n": int(arr.size), "mae": round(float(arr.mean()), 2), "max": round(float(arr.max()), 2)}


def phi_psi_errors(
    mol: Chem.Mol,
    backbone_by_chain: Mapping[int, Sequence[Mapping[str, Any]]],
    segments: Sequence[SSSegment],
    pos: np.ndarray,
) -> List[float]:
    errors: List[float] = []
    for seg in segments:
        bb = backbone_by_chain[seg.chain]
        for i in range(seg.start, seg.end + 1):
            phi_t, psi_t = residue_targets(mol, seg.code, bb[i])
            if i > seg.start:
                phi = dihedral_deg(pos[bb[i - 1]["C"]], pos[bb[i]["N"]], pos[bb[i]["CA"]], pos[bb[i]["C"]])
                errors.append(_angle_error(phi, phi_t))
            if i < seg.end:
                psi = dihedral_deg(pos[bb[i]["N"]], pos[bb[i]["CA"]], pos[bb[i]["C"]], pos[bb[i + 1]["N"]])
                errors.append(_angle_error(psi, psi_t))
    return errors


def helix_hbond_distances(
    backbone_by_chain: Mapping[int, Sequence[Mapping[str, Any]]],
    segments: Sequence[SSSegment],
    pos: np.ndarray,
) -> List[float]:
    out: List[float] = []
    for seg in segments:
        if seg.code != "H":
            continue
        bb = backbone_by_chain[seg.chain]
        for i in range(seg.start, seg.end - 3):
            out.append(float(np.linalg.norm(pos[bb[i]["O"]] - pos[bb[i + 4]["N"]])))
    return out


def heavy_clashes(mol: Chem.Mol, pos: np.ndarray, *, cutoff: float = CLASH_DISTANCE) -> int:
    heavy = np.array([a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1])
    if heavy.size < 2:
        return 0
    topo = Chem.GetDistanceMatrix(mol)[np.ix_(heavy, heavy)]
    xyz = pos[heavy]
    dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    close = (dist < cutoff) & (topo > CLASH_MIN_BONDS)
    return int(np.triu(close, k=1).sum())


def ss_quality(
    mol: Chem.Mol,
    backbone_by_chain: Mapping[int, Sequence[Mapping[str, Any]]],
    segments: Sequence[SSSegment],
    *,
    method: str,
    dropped: Sequence[DroppedSegment] = (),
    conf_id: int = -1,
    reference_stereo: Optional[Mapping[int, str]] = None,
) -> Dict[str, Any]:
    """Quality of conformer ``conf_id`` on ``segments`` (JSON-ready dict)."""
    pos = mol.GetConformer(conf_id).GetPositions()
    on = helix_hbond_distances(backbone_by_chain, segments, pos)
    lo, hi = HELIX_HBOND_RANGE
    ok = sum(1 for d in on if lo <= d <= hi)
    ref = dict(reference_stereo) if reference_stereo is not None else graph_stereo(mol)
    return {
        "method": method,
        "conf_id": int(conf_id),
        "segments": [{"chain": s.chain, "residues": s.label} for s in segments],
        "dropped": [{"chain": d.chain, "residues": d.label, "reason": d.reason} for d in dropped],
        "helix_hbonds": {
            "n": len(on),
            "ok": ok,
            "fraction_ok": round(ok / len(on), 3) if on else None,
            "mean": round(float(np.mean(on)), 2) if on else None,
        },
        "phi_psi": _summary(phi_psi_errors(mol, backbone_by_chain, segments, pos)),
        "heavy_clashes": heavy_clashes(mol, pos),
        "stereo_inverted": len(stereo_mismatches(mol, ref, conf_id)) if ref else 0,
    }
