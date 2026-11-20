"""Prototype: SS constraints as ideal-geometry, per-segment distance bounds (no coordMap, no pregeneration).

Used as a drop-in for the study child: python ss_proto.py child '<spec json>'  (same output keys as ss_study).
"""
import itertools
import json
import os
import random
import sys
import time

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", ".."))
sys.path.insert(0, REPO)
os.chdir(REPO)
os.environ.setdefault("PYPEPT_LOG_LEVEL", "WARNING")

import numpy as np  # noqa: E402
from rdkit import Chem, DistanceGeometry  # noqa: E402
from rdkit.Geometry import Point3D  # noqa: E402

# Engh & Huber (1991) backbone geometry
B_N_CA, B_CA_C, B_C_N, B_C_O = 1.458, 1.525, 1.329, 1.231
A_N_CA_C, A_CA_C_N, A_C_N_CA, A_CA_C_O = 111.2, 116.2, 121.7, 120.8
PRO_PHI = -65.0


def _place(a, b, c, bond, angle, torsion):
    """NeRF: position of d given a, b, c, |cd|, angle bcd, torsion abcd (degrees)."""
    angle, torsion = np.radians(angle), np.radians(torsion)
    bc = c - b
    bc /= np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    d2 = np.array([-bond * np.cos(angle), bond * np.sin(angle) * np.cos(torsion), bond * np.sin(angle) * np.sin(torsion)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def ideal_segment(phis, psis):
    """Backbone N, CA, C, O of len(phis) residues (omega 180). phis[0] unused (no previous C)."""
    N = np.array([0.0, 0.0, 0.0])
    CA = np.array([B_N_CA, 0.0, 0.0])
    t = np.radians(180 - A_N_CA_C)
    C = CA + B_CA_C * np.array([np.cos(t), np.sin(t), 0.0])
    out = []
    for k in range(len(phis)):
        Nn = _place(N, CA, C, B_C_N, A_CA_C_N, psis[k])
        O = _place(Nn, CA, C, B_C_O, A_CA_C_O, 180.0)  # O trans to N(i+1) about CA-C, in the peptide plane
        # CB of an L residue (torsion C-N-CA-CB = -122.6); mirrored for D
        CB_L = _place(C, N, CA, 1.530, 110.5, -122.6)
        CB_D = _place(C, N, CA, 1.530, 110.5, 122.6)
        out.append({"N": N, "CA": CA, "C": C, "O": O, "CB_L": CB_L, "CB_D": CB_D})
        if k + 1 < len(phis):
            CAn = _place(CA, C, Nn, B_N_CA, A_C_N_CA, 180.0)
            Cn = _place(C, Nn, CAn, B_CA_C, A_N_CA_C, phis[k + 1])
            N, CA, C = Nn, CAn, Cn
    return out


WITH_CB = os.environ.get("SS_PROTO_CB", "1") == "1"


def _cb_index(mol, r):
    """Side-chain carbon on a stereogenic CA (None for Gly, Aib, ...)."""
    ca = mol.GetAtomWithIdx(r["CA"])
    if ca.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        return None
    side = [a.GetIdx() for a in ca.GetNeighbors() if a.GetAtomicNum() > 1 and a.GetIdx() not in (r["N"], r["C"])]
    return side[0] if len(side) == 1 else None


def segments(mol, bb, ss, get_phi_psi):
    """Maximal runs of the same H/E code over amino-acid residues -> {atom: Point3D} anchors."""
    out = []
    i = 0
    n = len(bb)
    while i < n:
        code = ss[i]
        if code not in ("H", "E") or not bb[i]:
            i += 1
            continue
        def in_ring(r):
            return mol.GetBondBetweenAtoms(bb[r]["CA"], bb[r]["C"]).IsInRing()
        j = i
        while j + 1 < n and ss[j + 1] == code and bb[j + 1] and in_ring(j + 1) == in_ring(i):
            j += 1
        if j > i:
            phis, psis = [], []
            for r in range(i, j + 1):
                phi, psi = get_phi_psi(code, bb[r].get("chirality", "L"))
                if mol.GetBondBetweenAtoms(bb[r]["N"], bb[r]["CA"]).IsInRing():
                    phi = PRO_PHI
                phis.append(phi)
                psis.append(psi)
            coords = ideal_segment(phis, psis)
            anchors = {}
            for r, xyz in zip(range(i, j + 1), coords):
                for k in ("N", "CA", "C", "O"):
                    if isinstance(bb[r].get(k), int):
                        anchors[bb[r][k]] = Point3D(*map(float, xyz[k]))
                cb = _cb_index(mol, bb[r])
                chir = bb[r].get("chirality")
                if WITH_CB and cb is not None and chir in ("L", "D"):
                    anchors[cb] = Point3D(*map(float, xyz["CB_L" if chir == "L" else "CB_D"]))
            # psi of the last residue needs N(j+1): keep it if that residue is in the molecule
            out.append({"code": code, "start": i, "end": j, "anchors": anchors})
        i = j + 1
    return out


def segment_bounds(mol, segs, tolerance):
    """Add segments longest first; keep each one only if triangle smoothing still succeeds."""
    from app.lib.embedding.bounds import default_bounds
    base = default_bounds(mol)
    kept, dropped, bm_ok = [], [], None
    for seg in sorted(segs, key=lambda s: -(s["end"] - s["start"])):
        bm = _apply(base.copy(), mol, kept + [seg], tolerance)
        if bm is not None:
            kept.append(seg)
            bm_ok = bm
        else:
            dropped.append(seg)
    return bm_ok, kept, dropped


def _apply(bm, mol, segs, tolerance):
    from app.lib.embedding.bounds import WIDEN_EPS, HBOND_H_O_LOWER, _hbond_hydrogen_pairs
    for seg in segs:
        a = seg["anchors"]
        for i, j in itertools.combinations(sorted(a), 2):
            d = (a[i] - a[j]).Length()
            lo, up = min(bm[j, i], d - WIDEN_EPS), max(bm[i, j], d + WIDEN_EPS)
            for h, o in _hbond_hydrogen_pairs(mol, i, j, d):
                x, y = sorted((h, o))
                bm[y, x] = min(bm[y, x], HBOND_H_O_LOWER)
            bm[j, i], bm[i, j] = max(lo, d - tolerance), min(up, d + tolerance)
    ok = bool(DistanceGeometry.DoTriangleSmoothing(bm))
    return bm if ok else None


def _cip(mol, from3d):
    m = Chem.Mol(mol)
    if from3d:
        Chem.AssignStereochemistryFrom3D(m)
    else:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}


def _inverted(mol):
    want, got = _cip(mol, False), _cip(mol, True)
    return sum(1 for i, c in want.items() if got.get(i) and got[i] != c), len(want)


def _reflect(mol):
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(p.x, p.y, -p.z))


def child(spec, tolerance=0.25, attempts=20):
    import app.services.pypept_service as S
    from app.lib import conformer as C
    from app.lib.embedding.failures import EmbedLog
    from app.lib.embedding.options import effective_timeout_s, resolve_options
    from app.lib.embedding.params import build_embed_params
    from app.lib.embedding.runner import EmbedCallContext, run_embed_call
    from app.lib.molecules import protonate_romol_for_ph
    from pypeptdb.core.conformer import Conformer

    random.seed(spec["seed"])
    res = {k: spec[k] for k in ("id", "n", "disulfide", "pattern", "seed")}
    res["variant"] = "seg_bounds"
    t0 = time.monotonic()
    rd, pp, _ = C.get_molecule(spec["biln"])
    try:
        rd, _ = protonate_romol_for_ph(rd, ph_value=7.4)
    except Exception:  # noqa: BLE001
        pass
    mol = Chem.AddHs(rd)
    Conformer.fix_hydrogen_atom_names(mol)
    mol.RemoveAllConformers()
    bb = C.get_backbones(pp, add_chirality=True)[0]
    ss = spec["ss"] or "-" * spec["n"]

    t = time.monotonic()
    segs = segments(mol, bb, ss, C.get_phi_psi)
    bm, kept, dropped = segment_bounds(mol, segs, tolerance) if segs else (None, [], [])
    res["setup_s"] = round(time.monotonic() - t, 2)
    res["n_segments"] = len(segs)
    res["segments_kept"] = [f"{s['code']}{s['start']+1}-{s['end']+1}" for s in kept]
    res["segments_dropped"] = [f"{s['code']}{s['start']+1}-{s['end']+1}" for s in dropped]

    emb = resolve_options({"embedding": {"random_seed": spec["seed"]}}, mode="no_template").options.embedding
    timeout = effective_timeout_s(emb, mol.GetNumAtoms())
    log = EmbedLog()
    ok = False
    calls = []
    for k in range(attempts):
        from dataclasses import replace
        e2 = replace(emb, use_random_coords=True, timeout_s=timeout, enforce_chirality=os.environ.get("SS_PROTO_ENFORCE", "0") == "1")
        cmap = kept[0]["anchors"] if (kept and os.environ.get("SS_PROTO_COORDMAP") == "1") else None
        params = build_embed_params(e2, seed=random.randrange(1, 2 ** 31), bounds_mat=bm, coord_map=cmap,
                                    embed_fragments_separately=False)
        tc = time.monotonic()
        ids = run_embed_call(mol, params, ctx=EmbedCallContext(mode="no_template", stage="embedding"), log=log)
        calls.append({"stage": "embedding", "elapsed_s": round(time.monotonic() - tc, 2),
                      "outcome": "success" if ids and ids[0] >= 0 else "failed"})
        if ids and ids[0] >= 0 and mol.GetNumConformers():
            inv, tot = _inverted(mol)
            if tot and inv > tot / 2:
                _reflect(mol)
                inv2, _ = _inverted(mol)
                calls[-1]["reflected"] = True
                inv = inv2
            calls[-1]["stereo_inverted"] = inv
            if inv == 0:
                ok = True
                break
            mol.RemoveAllConformers()
    res["wall_s"] = round(time.monotonic() - t0, 2)
    res["ok"] = ok
    res["n_calls"] = len(calls)
    res["calls"] = calls
    if ok:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from ss_metrics import metrics
        metrics(res, mol, bb, ss, spec, C)
    print(json.dumps(res))


if __name__ == "__main__":
    child(json.loads(sys.argv[2]))
