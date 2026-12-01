"""Ideal-geometry secondary-structure segments (SS constraints without pregeneration).

A residue-level SS code string per chain (``H`` helix, ``E`` strand, ``-`` coil) becomes a list of
segments: maximal runs of one ``H``/``E`` code, each with ideal backbone coordinates built by NeRF
from the target φ/ψ (Engh & Huber bond lengths and angles, ω = 180°). The anchors of a segment are
its N, CA, C, O atoms, plus the CB on a stereogenic CA so that distance bounds and coordMaps keep
the residue handedness (study F5).

The builder and the bounds are pure geometry: they do not embed and do not touch the conformers.
`segment_bounds` merges the kept segments into one smoothed bounds matrix (infeasible ones are
dropped as `conflict`), and `mirror_fix` is the accept hook that reflects or rejects mirror images.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem, DistanceGeometry
from rdkit.Geometry import Point3D

from app.lib.conformer import get_phi_psi
from app.lib.embedding.bounds import HBOND_H_O_LOWER, WIDEN_EPS, _hbond_hydrogen_pairs, default_bounds
from app.lib.embedding.validate import graph_stereo, stereo_mismatches

DEFAULT_BOUNDS_TOLERANCE = 0.25  # Å, anchor-pair distances are held within d ± tolerance

# Engh & Huber (1991) backbone geometry: bond lengths (Å) and bond angles (degrees).
B_N_CA, B_CA_C, B_C_N, B_C_O, B_CA_CB = 1.458, 1.525, 1.329, 1.231, 1.530
A_N_CA_C, A_CA_C_N, A_C_N_CA, A_CA_C_O, A_N_CA_CB = 111.2, 116.2, 121.7, 120.8, 110.5
# Improper torsion C–N–CA–CB: −122.6° for an L residue, +122.6° for D.
T_CB_L = -122.6
OMEGA = 180.0
# φ of proline (N–CA inside the pyrrolidine ring), for an L residue; mirrored for D.
PRO_PHI = -65.0

SS_CODES = ("H", "E")
MIN_SEGMENT_LENGTH = 2
BACKBONE_ATOMS = ("N", "CA", "C", "O")


@dataclass
class SSSegment:
    """A run of residues ``start..end`` (inclusive, indices in the chain) with one SS code."""

    chain: int
    code: str
    start: int
    end: int
    anchors: Dict[int, Point3D] = field(default_factory=dict)

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def label(self) -> str:
        """1-based residue range, e.g. ``H12-20``."""
        return f"{self.code}{self.start + 1}-{self.end + 1}"


@dataclass
class DroppedSegment:
    """A run that will not be constrained, with the reason (``ring``, ``conflict``, ``too_short``)."""

    chain: int
    code: str
    start: int
    end: int
    reason: str

    @property
    def label(self) -> str:
        return f"{self.code}{self.start + 1}-{self.end + 1}"


def _place(a: np.ndarray, b: np.ndarray, c: np.ndarray, bond: float, angle: float, torsion: float) -> np.ndarray:
    """NeRF: position of d from a, b, c, the bond |cd|, the angle b–c–d and the torsion a–b–c–d (degrees)."""
    angle, torsion = np.radians(angle), np.radians(torsion)
    bc = c - b
    bc = bc / np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    n = n / np.linalg.norm(n)
    m = np.cross(n, bc)
    d2 = np.array(
        [-bond * np.cos(angle), bond * np.sin(angle) * np.cos(torsion), bond * np.sin(angle) * np.sin(torsion)]
    )
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def ideal_backbone(
    phis: Sequence[float],
    psis: Sequence[float],
    chirality: Optional[Sequence[str]] = None,
) -> List[Dict[str, np.ndarray]]:
    """Ideal backbone coordinates of ``len(phis)`` residues, ω = 180°.

    ``phis[0]`` is unused (there is no previous C). The ψ of the last residue is encoded by its O,
    which lies in the peptide plane trans to the (unbuilt) next N. Each residue dict has ``N``,
    ``CA``, ``C``, ``O``, and ``CB`` when ``chirality[k]`` is ``"L"`` or ``"D"``.
    """
    if len(phis) != len(psis):
        raise ValueError("phis and psis must have the same length")
    if chirality is not None and len(chirality) != len(phis):
        raise ValueError("chirality must have one entry per residue")
    n_res = len(phis)
    N = np.array([0.0, 0.0, 0.0])
    CA = np.array([B_N_CA, 0.0, 0.0])
    t = np.radians(180.0 - A_N_CA_C)
    C = CA + B_CA_C * np.array([np.cos(t), np.sin(t), 0.0])
    out: List[Dict[str, np.ndarray]] = []
    for k in range(n_res):
        N_next = _place(N, CA, C, B_C_N, A_CA_C_N, psis[k])
        res = {"N": N, "CA": CA, "C": C, "O": _place(N_next, CA, C, B_C_O, A_CA_C_O, 180.0)}
        chir = chirality[k] if chirality is not None else None
        if chir in ("L", "D"):
            res["CB"] = _place(C, N, CA, B_CA_CB, A_N_CA_CB, T_CB_L if chir == "L" else -T_CB_L)
        out.append(res)
        if k + 1 < n_res:
            CA_next = _place(CA, C, N_next, B_N_CA, A_C_N_CA, OMEGA)
            C_next = _place(C, N_next, CA_next, B_CA_C, A_N_CA_C, phis[k + 1])
            N, CA, C = N_next, CA_next, C_next
    return out


def _is_backbone(res: Mapping[str, Any]) -> bool:
    return bool(res) and all(isinstance(res.get(k), int) for k in ("N", "CA", "C"))


def _cb_index(mol: Chem.Mol, res: Mapping[str, Any]) -> Optional[int]:
    """Side-chain heavy atom on a stereogenic CA (None for Gly, Aib, ...)."""
    ca = mol.GetAtomWithIdx(res["CA"])
    if ca.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        return None
    side = [a.GetIdx() for a in ca.GetNeighbors() if a.GetAtomicNum() > 1 and a.GetIdx() not in (res["N"], res["C"])]
    return side[0] if len(side) == 1 else None


def _ca_c_in_ring(mol: Chem.Mol, res: Mapping[str, Any]) -> bool:
    bond = mol.GetBondBetweenAtoms(res["CA"], res["C"])
    return bond is not None and bond.IsInRing()


def _n_ca_in_ring(mol: Chem.Mol, res: Mapping[str, Any]) -> bool:
    bond = mol.GetBondBetweenAtoms(res["N"], res["CA"])
    return bond is not None and bond.IsInRing()


def _residue_targets(mol: Chem.Mol, code: str, res: Mapping[str, Any]) -> Tuple[float, float]:
    chir = res.get("chirality", "L")
    phi, psi = get_phi_psi(code, chir)
    if phi is None:  # unknown chirality: get_phi_psi treats it as coil; use L targets
        phi, psi = get_phi_psi(code, "L")
    if _n_ca_in_ring(mol, res):  # proline-like: φ is fixed by the ring
        phi = -PRO_PHI if chir == "D" else PRO_PHI
    return phi, psi


def _build_segment(mol: Chem.Mol, chain: int, code: str, residues: Sequence[Mapping[str, Any]], start: int) -> SSSegment:
    phis, psis, chir = [], [], []
    for res in residues:
        phi, psi = _residue_targets(mol, code, res)
        phis.append(phi)
        psis.append(psi)
        chir.append(res.get("chirality"))
    coords = ideal_backbone(phis, psis, chir)
    anchors: Dict[int, Point3D] = {}
    for res, xyz in zip(residues, coords):
        for name in BACKBONE_ATOMS:
            if isinstance(res.get(name), int):
                anchors[res[name]] = Point3D(*map(float, xyz[name]))
        cb = _cb_index(mol, res)
        if cb is not None and "CB" in xyz:
            anchors[cb] = Point3D(*map(float, xyz["CB"]))
    return SSSegment(chain=chain, code=code, start=start, end=start + len(residues) - 1, anchors=anchors)


def _chain_codes(constraints: Any, chain: int) -> str:
    try:
        codes = constraints[chain]
    except (IndexError, KeyError, TypeError):
        return ""
    return codes or ""


def find_segments(
    mol: Chem.Mol,
    backbone_by_chain: Mapping[int, Sequence[Mapping[str, Any]]],
    constraints: Any,
) -> Tuple[List[SSSegment], List[DroppedSegment]]:
    """Split per-chain SS codes into ideal-geometry segments.

    ``backbone_by_chain`` is the output of :func:`app.lib.conformer.get_backbones` (``add_chirality=True``):
    one dict per residue with ``N``/``CA``/``C``/``O`` atom indices and ``chirality``, empty for a
    non-amino-acid monomer. ``constraints`` is indexed by chain id (one code string per chain), as in
    ``generate_conformer``. A segment is a maximal run of one ``H``/``E`` code over amino-acid residues,
    split where the backbone CA–C bond enters or leaves a ring (disulfide or head-to-tail loop).
    Runs shorter than two residues are returned as dropped (``too_short``).
    """
    segments: List[SSSegment] = []
    dropped: List[DroppedSegment] = []
    for chain, residues in backbone_by_chain.items():
        codes = _chain_codes(constraints, chain)
        n_res = len(residues)
        i = 0
        while i < n_res:
            code = codes[i] if i < len(codes) else "-"
            if code not in SS_CODES or not _is_backbone(residues[i]):
                i += 1
                continue
            ring = _ca_c_in_ring(mol, residues[i])
            j = i
            while (
                j + 1 < n_res
                and j + 1 < len(codes)
                and codes[j + 1] == code
                and _is_backbone(residues[j + 1])
                and _ca_c_in_ring(mol, residues[j + 1]) == ring
            ):
                j += 1
            if j - i + 1 < MIN_SEGMENT_LENGTH:
                dropped.append(DroppedSegment(chain=chain, code=code, start=i, end=j, reason="too_short"))
            else:
                segments.append(_build_segment(mol, chain, code, residues[i : j + 1], i))
            i = j + 1
    return segments, dropped


# --- Feasibility: one bounds matrix for all kept segments -----------------------------------


def _apply_segment(bm: np.ndarray, mol: Chem.Mol, segment: SSSegment, tolerance: float) -> None:
    """Hold every anchor pair of ``segment`` within ``d ± tolerance`` (in place, unsmoothed).

    The interval always contains ``d``: it is first widened to ``d ± WIDEN_EPS`` where the topological
    bounds exclude it, then tightened to ``d ± tolerance``. Backbone H-bonds (N···O < 3.5 Å) also get a
    lower H(N)···O bound, as for templates. Pairs from different segments are left alone: each segment
    is built in its own frame.
    """
    a = segment.anchors
    for i, j in itertools.combinations(sorted(a), 2):
        d = (a[i] - a[j]).Length()
        lower, upper = min(bm[j, i], d - WIDEN_EPS), max(bm[i, j], d + WIDEN_EPS)
        for h, o in _hbond_hydrogen_pairs(mol, i, j, d):
            x, y = sorted((h, o))
            bm[y, x] = min(bm[y, x], HBOND_H_O_LOWER)
        bm[j, i], bm[i, j] = max(lower, d - tolerance), min(upper, d + tolerance)


def segment_bounds(
    mol: Chem.Mol,
    segments: Sequence[SSSegment],
    *,
    tolerance: float = DEFAULT_BOUNDS_TOLERANCE,
    use_macrocycle_14config: bool = True,
) -> Tuple[Optional[np.ndarray], List[SSSegment], List[DroppedSegment]]:
    """Smoothed bounds that hold as many segments as possible, longest first.

    Starting from the topological bounds, each segment is added in turn and kept only if triangle
    smoothing still succeeds; otherwise it is dropped with reason ``conflict`` (e.g. a strand inside a
    short disulfide loop). Returns ``(bounds, kept, dropped)``; ``kept`` is in insertion order, so
    ``kept[0]`` is the longest segment. ``bounds`` is ``None`` when no segment is kept.
    """
    acc = default_bounds(mol, use_macrocycle_14config=use_macrocycle_14config)
    best: Optional[np.ndarray] = None
    kept: List[SSSegment] = []
    dropped: List[DroppedSegment] = []
    for seg in sorted(segments, key=lambda s: (-s.length, s.chain, s.start)):
        candidate = acc.copy()
        _apply_segment(candidate, mol, seg, tolerance)
        smoothed = candidate.copy()
        if DistanceGeometry.DoTriangleSmoothing(smoothed):
            acc, best = candidate, smoothed
            kept.append(seg)
        else:
            dropped.append(DroppedSegment(chain=seg.chain, code=seg.code, start=seg.start, end=seg.end,
                                          reason="conflict"))
    return best, kept, dropped


# --- Mirror images: accept hook ---------------------------------------------------------------


def reflect_conformer(mol: Chem.Mol, conf_id: int = -1) -> None:
    """Mirror conformer ``conf_id`` through the xy plane (z → −z), in place."""
    conf = mol.GetConformer(conf_id)
    pos = conf.GetPositions()
    pos[:, 2] *= -1.0
    for idx, (x, y, z) in enumerate(pos):
        conf.SetAtomPosition(idx, Point3D(float(x), float(y), float(z)))


def mirror_fix(
    mol: Chem.Mol,
    conf_id: int,
    reference: Optional[Mapping[int, str]] = None,
    *,
    embed_log: Any = None,
) -> Optional[Dict[str, Any]]:
    """Accept check for bounds-driven embedding (distance bounds are mirror-blind, study F5).

    Compares the 3D handedness of conformer ``conf_id`` with ``reference`` (graph R/S labels,
    :func:`app.lib.embedding.validate.graph_stereo`). If more than half of the stereocentres are
    inverted, the conformer is reflected in place and checked again. Returns ``None`` when every
    stereocentre matches (the conformer is accepted), else the rejection details.
    """
    ref = dict(reference) if reference is not None else graph_stereo(mol)
    if not ref:
        return None
    wrong = stereo_mismatches(mol, ref, conf_id)
    if not wrong:
        return None
    reflected = False
    if len(wrong) > len(ref) / 2:
        reflect_conformer(mol, conf_id)
        reflected = True
        wrong = stereo_mismatches(mol, ref, conf_id)
        if not wrong:
            if embed_log is not None:
                embed_log.notice("ss_conformer_reflected", conf_id=int(conf_id), stereocentres=len(ref))
            return None
    return {
        "reason": "stereo_inverted",
        "inverted": len(wrong),
        "stereocentres": len(ref),
        "reflected": reflected,
        "atoms": [w.get("residue") or w["atom"] for w in wrong[:10]],
    }


def make_mirror_fix(
    reference: Mapping[int, str], *, embed_log: Any = None
) -> Callable[[Chem.Mol, int], Optional[Dict[str, Any]]]:
    """``mirror_fix`` bound to a reference, with the ``AcceptCheck`` signature ``(mol, conf_id)``."""
    ref = dict(reference)

    def check(mol: Chem.Mol, conf_id: int) -> Optional[Dict[str, Any]]:
        return mirror_fix(mol, conf_id, ref, embed_log=embed_log)

    return check
