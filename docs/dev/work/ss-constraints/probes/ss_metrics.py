"""Geometry metrics shared by the SS study variants (same definitions as ss_study.child)."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms as T

LOOP = {10: 5, 20: 10, 30: 15, 40: 20}


def clashes(mol, X, atoms, cutoff):
    dm = Chem.GetDistanceMatrix(mol)
    atoms = list(atoms)
    A = X[atoms]
    d = np.linalg.norm(A[:, None, :] - A[None, :, :], axis=-1)
    n = 0
    for a in range(len(atoms)):
        for b in range(a + 1, len(atoms)):
            if dm[atoms[a], atoms[b]] > 3 and d[a, b] < cutoff:
                n += 1
    return n


def metrics(res, mol, bb, ss, spec, C):
    conf = mol.GetConformer()
    X = conf.GetPositions()
    dev = []
    for i in range(1, len(bb) - 1):
        if not (bb[i] and bb[i - 1] and bb[i + 1]) or ss[i] == "-":
            continue
        phi_t, psi_t = C.get_phi_psi(ss[i], bb[i].get("chirality", "L"))
        if phi_t is None or mol.GetBondBetweenAtoms(bb[i]["N"], bb[i]["CA"]).IsInRing():
            continue
        phi = T.GetDihedralDeg(conf, bb[i - 1]["C"], bb[i]["N"], bb[i]["CA"], bb[i]["C"])
        psi = T.GetDihedralDeg(conf, bb[i]["N"], bb[i]["CA"], bb[i]["C"], bb[i + 1]["N"])
        dev += [abs((phi - phi_t + 180) % 360 - 180), abs((psi - psi_t + 180) % 360 - 180)]
    res["phipsi_mae"] = round(float(np.mean(dev)), 1) if dev else None
    res["phipsi_max"] = round(float(np.max(dev)), 1) if dev else None
    on = []
    for i in range(len(bb) - 4):
        if all(bb[j] for j in range(i, i + 5)) and set(ss[i:i + 5]) == {"H"}:
            on.append(float(np.linalg.norm(X[bb[i]["O"]] - X[bb[i + 4]["N"]])))
    if on:
        on = np.array(on)
        res["helix_on"] = {"n": int(len(on)), "mean": round(float(on.mean()), 2),
                           "ok_2.7_3.3": int(((on >= 2.7) & (on <= 3.3)).sum()),
                           "short_lt_2.6": int((on < 2.6).sum()), "long_gt_3.5": int((on > 3.5).sum())}
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    res["heavy_clashes"] = clashes(mol, X, heavy, 2.5)
    res["n_res"] = len(bb)
    # backbone bond-angle quality (N-CA-C), ideal ~111
    ang = []
    for b in bb:
        if b:
            u, v = X[b["N"]] - X[b["CA"]], X[b["C"]] - X[b["CA"]]
            ang.append(np.degrees(np.arccos(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v))))
    res["n_ca_c_range"] = [round(float(min(ang)), 1), round(float(max(ang)), 1)]
    # stereo check: CIP labels from the 3D coordinates vs the input tags
    ref = Chem.Mol(mol)
    Chem.AssignStereochemistry(ref, cleanIt=True, force=True)
    want = {a.GetIdx(): a.GetProp("_CIPCode") for a in ref.GetAtoms() if a.HasProp("_CIPCode")}
    got_m = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(got_m)
    got = {a.GetIdx(): a.GetProp("_CIPCode") for a in got_m.GetAtoms() if a.HasProp("_CIPCode")}
    res["stereo_inverted"] = sum(1 for i, c in want.items() if got.get(i) and got[i] != c)
    res["stereo_total"] = len(want)
    if spec["disulfide"]:
        sg = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "S"]
        if len(sg) == 2:
            res["ss_bond"] = round(float(np.linalg.norm(X[sg[0]] - X[sg[1]])), 2)
