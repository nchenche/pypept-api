"""Study: secondary-structure (SS) constrained embedding — time breakdown and final geometry.

driver:  python ss_study.py run <out.jsonl> [jobs] [wall_s] [filter]
child:   python ss_study.py child '<json spec>'
"""
import json
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

PY = os.environ.get("PYPEPT_PY", "/home/nche/.virtualenvs/pypept-api/bin/python")
HERE = os.path.abspath(__file__)
REPO = os.path.abspath(os.path.join(os.path.dirname(HERE), "..", "..", "..", "..", ".."))

LOOP = {10: 5, 20: 10, 30: 15, 40: 20}
PATTERN = ["A", "E", "L", "K", "R", "L", "E", "A", "K", "Q"]


def peptide(n, disulfide=True):
    t = [PATTERN[i % len(PATTERN)] for i in range(n)]
    c1, c2 = 1, 1 + LOOP[n]
    if disulfide:
        t[c1] = t[c2] = "C(1,3)"
    t[c2 + 2] = "P"
    return "-".join(t)


def ss_patterns(n):
    return {
        "none": None,
        "H": "H" * n,
        "E": "E" * n,
        "capH": "-" + "H" * (n - 2) + "-",
        "halfH": "H" * (n // 2) + "-" * (n - n // 2),
    }


def specs(filt=None):
    out = []
    for n in (10, 20, 30, 40):
        for ss_bond in (True, False):
            for pname, ss in ss_patterns(n).items():
                for seed in (1, 2):
                    sid = f"L{n}-{'ss' if ss_bond else 'noss'}-{pname}-s{seed}"
                    if filt and filt not in sid:
                        continue
                    out.append({"id": sid, "n": n, "disulfide": ss_bond, "pattern": pname,
                                "biln": peptide(n, ss_bond), "ss": ss, "seed": seed})
    return out


# ---------------------------------------------------------------- child
def child(spec):
    sys.path.insert(0, REPO)
    os.chdir(REPO)
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms as T

    import app.services.pypept_service as S
    from app.lib import conformer as C
    from app.lib.embedding.failures import EmbedLog

    random.seed(spec["seed"])
    np.random.seed(spec["seed"])
    res = {k: spec[k] for k in ("id", "n", "disulfide", "pattern", "seed")}

    cap = {}
    orig = S.preset_backbone_dihedrals

    def spy(mol, backbone, dssp, **kw):
        t = time.monotonic()
        out = orig(mol, backbone, dssp, **kw)
        cap["preset_s"] = time.monotonic() - t
        cap["preset_pos"] = mol.GetConformer().GetPositions().copy()
        cap["bb"] = backbone
        return out
    S.preset_backbone_dihedrals = spy

    log = EmbedLog()
    t0 = time.monotonic()
    try:
        ok, mol = S.generate_conformer(
            spec["biln"], constraints=[spec["ss"]] if spec["ss"] else [], no_hydrogens=False,
            is_protonated=True, embedding_options={"embedding": {"random_seed": spec["seed"]}},
            embed_log=log,
        )
    except Exception as exc:  # noqa: BLE001
        ok, mol = False, None
        res["error"] = f"{type(exc).__name__}: {exc}"
    res["wall_s"] = round(time.monotonic() - t0, 2)
    res["ok"] = bool(ok and mol is not None)

    calls = [e for e in log.entries if e.get("type") == "embed_call"]
    res["n_calls"] = len(calls)
    res["preset_s"] = round(cap.get("preset_s", 0.0), 2)
    res["calls"] = [{k: c.get(k) for k in ("stage", "elapsed_s", "anchors_used", "outcome", "synthetic_cause")}
                    | {"top_fail": sorted((c.get("failure_counts") or {}).items(), key=lambda kv: -kv[1])[:2]}
                    for c in calls]
    res["notices"] = [e.get("code") for e in log.entries if e.get("type") == "notice"]

    # backbone (heavy indices are stable through protonation/AddHs)
    if "bb" in cap:
        bb = cap["bb"]
    else:
        _, pp, _ = C.get_molecule(spec["biln"])
        bb = C.get_backbones(pp, add_chirality=True)[0]

    def bb_heavy(b):
        return [b[k] for k in ("N", "CA", "C", "O") if isinstance(b.get(k), int)]

    # preset anchor diagnostics: backbone self-overlap and disulfide reach
    if "preset_pos" in cap and mol is not None:
        P = cap["preset_pos"]
        res["preset_anchor_clashes"] = _clashes(mol, P, sum((bb_heavy(b) for b in bb if b), []), 2.5)
        if spec["disulfide"]:
            c1, c2 = 1, 1 + LOOP[spec["n"]]
            res["preset_cys_ca_ca"] = round(float(np.linalg.norm(P[bb[c1]["CA"]] - P[bb[c2]["CA"]])), 2)

    if res["ok"]:
        conf = mol.GetConformer()
        X = conf.GetPositions()
        ss = spec["ss"] or "-" * spec["n"]
        dev = []
        for i in range(1, len(bb) - 1):
            if not (bb[i] and bb[i - 1] and bb[i + 1]) or ss[i] == "-":
                continue
            phi_t, psi_t = C.get_phi_psi(ss[i], bb[i].get("chirality", "L"))
            if phi_t is None:
                continue
            if mol.GetBondBetweenAtoms(bb[i]["N"], bb[i]["CA"]).IsInRing():
                continue
            phi = T.GetDihedralDeg(conf, bb[i - 1]["C"], bb[i]["N"], bb[i]["CA"], bb[i]["C"])
            psi = T.GetDihedralDeg(conf, bb[i]["N"], bb[i]["CA"], bb[i]["C"], bb[i + 1]["N"])
            dev += [abs((phi - phi_t + 180) % 360 - 180), abs((psi - psi_t + 180) % 360 - 180)]
        res["phipsi_mae"] = round(float(np.mean(dev)), 1) if dev else None
        res["phipsi_max"] = round(float(np.max(dev)), 1) if dev else None
        # helical i -> i+4 O...N hydrogen bonds over fully helical windows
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
        res["heavy_clashes"] = _clashes(mol, X, heavy, 2.5)
        # Ramachandran sanity of the whole backbone (any residue)
        res["n_res"] = len(bb)
        if spec["disulfide"]:
            sg = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "S"]
            if len(sg) == 2:
                res["ss_bond"] = round(float(np.linalg.norm(X[sg[0]] - X[sg[1]])), 2)
    print(json.dumps(res))


def _clashes(mol, X, atoms, cutoff):
    import numpy as np
    from rdkit import Chem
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


# ---------------------------------------------------------------- driver
def run(out, jobs=8, wall=900, filt=None):
    todo = specs(filt)
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)["id"] for l in open(out) if l.strip()}
    todo = [s for s in todo if s["id"] not in done]
    # longest first
    todo.sort(key=lambda s: -s["n"])
    print(f"{len(todo)} runs", flush=True)

    def one(s):
        t = time.monotonic()
        try:
            p = subprocess.run([PY, HERE, "child", json.dumps(s)], capture_output=True, text=True, timeout=wall)
            line = next((l for l in reversed(p.stdout.splitlines()) if l.startswith("{")), None)
            r = json.loads(line) if line else {"id": s["id"], "ok": False, "error": p.stderr[-500:]}
        except subprocess.TimeoutExpired:
            r = {"id": s["id"], "ok": False, "error": "wall_timeout", "wall_s": wall}
        for k in ("n", "disulfide", "pattern", "seed"):
            r.setdefault(k, s[k])
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
        print(f"{s['id']}: ok={r.get('ok')} wall={r.get('wall_s')} ({time.monotonic()-t:.0f}s)", flush=True)

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(one, todo))


if __name__ == "__main__":
    if sys.argv[1] == "child":
        os.environ.setdefault("PYPEPT_LOG_LEVEL", "WARNING")
        child(json.loads(sys.argv[2]))
    else:
        run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8,
            float(sys.argv[4]) if len(sys.argv) > 4 else 900, sys.argv[5] if len(sys.argv) > 5 else None)
