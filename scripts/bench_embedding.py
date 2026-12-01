#!/usr/bin/env python
"""Benchmark 3D conformer generation, before and after the embedding refactor.

See docs/dev/work/embedding-refactor/plan.md (§13).

Examples:
    python scripts/bench_embedding.py list
    python scripts/bench_embedding.py run --label baseline --seeds 3 --jobs 16
    python scripts/bench_embedding.py run --filter '^L10-' --seeds 1 --max-wall 300
    python scripts/bench_embedding.py run --label after-pr13 --scenarios C,B-coordmap,A-default
    python scripts/bench_embedding.py run --filter tpl --embedding-options '{"template": {"flank_size": 1}}'
    python scripts/bench_embedding.py report docs/dev/work/embedding-refactor/bench/baseline-2026-11-13.json
    python scripts/bench_embedding.py compare docs/dev/work/embedding-refactor/bench/baseline-*.json docs/dev/work/embedding-refactor/bench/after-*.json
    python scripts/bench_embedding.py run --label ss --filter '^ss-' --scenarios SS-legacy,SS-ideal --seeds 2 \
        --out docs/dev/work/ss-constraints/bench/ss-<date>.json

SS cases (``ss-L{n}-{ss|noss}-{H|E|capH|halfH}``, kind ``ss``) run only with the ``SS-*`` scenarios
(docs/dev/work/ss-constraints/plan.md §5); their Markdown report ends with the §5 verdict.

Every run executes the production service functions (``pypept_service.generate_conformer``
and ``generate_conformer_from_template``) with the job endpoints' default parameters, in its
own subprocess, killed after ``--max-wall`` seconds (default: the Celery soft time limit).
Python's ``random`` is seeded per run, which makes the current attempt schedule reproducible.
Embedding calls are wrapped to record their duration, return value and failure counts
(``trackFailures`` does not change sampling, see tests/test_embedding_capabilities.py).
Templates go through the production parser (``structures.parse_pdb_file``) but stay in
memory: nothing is written to the ``scaffolds`` collection or the scaffold folder.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import random
import re
import statistics
import subprocess
import sys
import time
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

BENCH_DATA = Path(__file__).resolve().parent / "bench_data"
DEFAULT_CACHE = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "pepedit-bench"
DEFAULT_OUT_DIR = REPO / "docs" / "dev" / "work" / "embedding-refactor" / "bench"

# `embed_params` sent with every run. The job endpoints injected this value until PR 5; since then
# they send nothing (``--embed-params null``, the default). Use the legacy value to reproduce the baseline.
LEGACY_JOB_EMBED_PARAMS = {"use_random_coords": True, "timeout": 50}
CELERY_SOFT_TIME_LIMIT_S = 1800

# Named `embedding_options` sets (plan §13 "After" runs). `kinds` limits a scenario to no-template
# or template cases. `legacy` sends no embedding_options (the endpoint default), as before PR 13.
# Mode A sends `embedding.num_threads = 1`: its default (half the cores, Q8) would oversubscribe
# the host when runs execute in parallel; the other modes already use 1 thread.
_A1 = {"embedding": {"num_threads": 1}}


def _mode_a(**template: Any) -> Dict[str, Any]:
    return {**_A1, "template": {"template_mode": "local_rebuild", **template}}


SCENARIOS: Dict[str, Dict[str, Any]] = {
    "legacy": {"kinds": ("no_template", "template"), "options": None},
    "C": {"kinds": ("no_template",), "options": None},
    "B-coordmap": {"kinds": ("template",),
                   "options": {"template": {"template_mode": "global_restrained", "restraint_mode": "coordmap"}}},
    "B-bounds": {"kinds": ("template",),
                 "options": {"template": {"template_mode": "global_restrained",
                                          "restraint_mode": "bounds_tolerance"}}},
    "A-default": {"kinds": ("template",), "options": _mode_a()},
    **{f"A-k{k}-{anchors}": {"kinds": ("template",), "options": _mode_a(flank_size=k, anchor_atom_set=anchors)}
       for k in (1, 2, 3) for anchors in ("backbone", "backbone_cb", "flank_heavy")},
    "A-fast": {"kinds": ("template",), "options": {**_mode_a(), "preset": "fast"}},
    "A-thorough": {"kinds": ("template",), "options": {**_mode_a(), "preset": "thorough"}},
    "B-fast": {"kinds": ("template",),
               "options": {"preset": "fast", "template": {"template_mode": "global_restrained"}}},
    "B-thorough": {"kinds": ("template",),
                   "options": {"preset": "thorough", "template": {"template_mode": "global_restrained"}}},
    # Secondary-structure constraints (ss-constraints workstream, plan §5).
    "SS-legacy": {"kinds": ("ss",), "options": {"embedding": {"ss_method": "legacy"}}},
    "SS-ideal": {"kinds": ("ss",), "options": {"embedding": {"ss_method": "ideal_segments"}}},
}
# Kinds of a scenario not in SCENARIOS (the `custom` one from --embedding-options).
DEFAULT_SCENARIO_KINDS = ("no_template", "template")


def scenario_kinds(name: str) -> Tuple[str, ...]:
    return SCENARIOS.get(name, {"kinds": DEFAULT_SCENARIO_KINDS})["kinds"]


LENGTHS = (10, 20, 30, 40)
DISULFIDE_LOOP = {10: 5, 20: 10, 30: 15, 40: 20}
RESIDUE_PATTERN = ["A", "E", "L", "K", "R", "L", "E", "A", "K", "Q"]
CYS = "C(1,3)"

CLASH_FACTOR = 0.7
CIS_THRESHOLD_DEG = 30.0


# ---------------------------------------------------------------------------
# Case definitions
# ---------------------------------------------------------------------------

@dataclass
class Case:
    id: str
    kind: str                      # "no_template" | "template"
    biln: str
    length: int
    variant: str                   # native | mut1 | mut3 | mut5
    edits: List[Dict[str, Any]] = field(default_factory=list)
    features: List[str] = field(default_factory=list)
    template: Optional[Dict[str, Any]] = None   # key, source, chain, start, end, parent_biln, cis_pro, ...
    ss: Optional[str] = None       # kind "ss": one SS code per residue (H, E, -)


def _parent_tokens(length: int) -> Tuple[List[str], Dict[str, int]]:
    """Helix-friendly linear parent with a disulfide (i, i+loop) and a Pro outside the loop."""
    tokens = [RESIDUE_PATTERN[i % len(RESIDUE_PATTERN)] for i in range(length)]
    c1 = 1
    c2 = c1 + DISULFIDE_LOOP[length]
    pro = c2 + 2
    if pro >= length:
        raise ValueError(f"length {length} too short for the feature layout")
    tokens[c1] = tokens[c2] = CYS
    tokens[pro] = "P"
    return tokens, {"cys1": c1, "cys2": c2, "pro": pro}


def _apply(tokens: List[str], edits: List[Dict[str, Any]]) -> Tuple[List[str], List[Dict[str, Any]]]:
    out = list(tokens)
    for e in edits:
        out[e["pos"] - 1] = e["to"]
    return out, edits


def design_variants(
    tokens: List[str], protected: set[int]
) -> Dict[str, Tuple[List[str], List[Dict[str, Any]]]]:
    """Deterministic edits: 1 point mutation; D-residue + N-methyl + non-canonical; + 2 point mutations."""
    free = [i for i in range(len(tokens)) if i not in protected]
    if len(free) < 5:
        raise ValueError("not enough editable positions")

    def point(token: str, alt: Tuple[str, ...] = ("F", "Y", "W")) -> str:
        return next(a for a in alt if a != token)

    def edit(i: int, to: str, kind: str) -> Dict[str, Any]:
        return {"pos": i + 1, "from": tokens[i], "to": to, "kind": kind}

    variants: Dict[str, Tuple[List[str], List[Dict[str, Any]]]] = {"native": (list(tokens), [])}

    mid = free[len(free) // 2]
    variants["mut1"] = _apply(tokens, [edit(mid, point(tokens[mid]), "point")])

    p_d, p_me, p_nc = free[1], free[len(free) // 2], free[-1]
    mut3 = [
        edit(p_d, "dA", "d_residue"),
        edit(p_me, "meL", "n_methyl"),
        edit(p_nc, "Nle", "noncanonical"),
    ]
    variants["mut3"] = _apply(tokens, mut3)

    used = {p_d, p_me, p_nc}
    extra = [i for i in free if i not in used][:2]
    mut5 = mut3 + [
        edit(extra[0], point(tokens[extra[0]]), "point"),
        edit(extra[1], point(tokens[extra[1]], ("Y", "F", "W")), "point"),
    ]
    variants["mut5"] = _apply(tokens, mut5)
    return variants


def _features(edits: List[Dict[str, Any]], base: List[str]) -> List[str]:
    return sorted(set(base) | {e["kind"] for e in edits if e["kind"] != "point"})


SS_PATTERN_NAMES = ("H", "E", "capH", "halfH")


def ss_pattern(name: str, n: int) -> str:
    """SS strings of the SS study (probes/ss_study.py)."""
    return {
        "H": "H" * n,
        "E": "E" * n,
        "capH": "-" + "H" * (n - 2) + "-",
        "halfH": "H" * (n // 2) + "-" * (n - n // 2),
    }[name]


def build_ss_cases() -> List[Case]:
    """Lengths x {disulfide, none} x SS patterns, on the native parent (Pro after the loop)."""
    cases: List[Case] = []
    for length in LENGTHS:
        tokens, idx = _parent_tokens(length)
        for disulfide in (True, False):
            seq = list(tokens)
            if not disulfide:
                for k in (idx["cys1"], idx["cys2"]):
                    seq[k] = RESIDUE_PATTERN[k % len(RESIDUE_PATTERN)]
            for name in SS_PATTERN_NAMES:
                tag = "ss" if disulfide else "noss"
                cases.append(Case(
                    f"ss-L{length}-{tag}-{name}", "ss", "-".join(seq), length, "native",
                    features=sorted({"pro", "ss_" + name} | ({"disulfide"} if disulfide else set())),
                    ss=ss_pattern(name, length),
                ))
    return cases


def build_cases() -> List[Case]:
    cases: List[Case] = []

    for length in LENGTHS:
        tokens, idx = _parent_tokens(length)
        parent = "-".join(tokens)
        protected = {idx["cys1"], idx["cys2"], idx["pro"], idx["pro"] - 1}
        for variant, (design, edits) in design_variants(tokens, protected).items():
            biln = "-".join(design)
            feats = _features(edits, ["disulfide", "pro"])
            cases.append(Case(f"L{length}-{variant}-notpl", "no_template", biln, length, variant, edits, feats))
            for cis in (False, True):
                if cis and variant not in ("native", "mut3"):
                    continue
                tag = "cis" if cis else "trans"
                cases.append(Case(
                    f"L{length}-{variant}-tpl{tag}", "template", biln, length, variant,
                    edits, feats + (["cis_pro"] if cis else []),
                    template={
                        "key": f"self-L{length}-{tag}", "source": "self", "parent_biln": parent,
                        "cis_pro": cis, "pro_pos": idx["pro"] + 1, "chain": "A", "start": 1, "end": length,
                    },
                ))

    for spec in json.loads((BENCH_DATA / "pdb_cases.json").read_text()):
        tokens = list(spec["sequence"])
        protected = {i for i, aa in enumerate(tokens) if aa in ("C", "P")}
        for variant, (design, edits) in design_variants(tokens, protected).items():
            biln = "-".join(design)
            feats = _features(edits, ["pdb_template"])
            base_id = f"{spec['id']}-{variant}"
            cases.append(Case(f"{base_id}-notpl", "no_template", biln, len(tokens), variant, edits, feats))
            cases.append(Case(
                f"{base_id}-tpl", "template", biln, len(tokens), variant, edits, feats,
                template={
                    "key": f"pdb-{spec['pdb_id']}", "source": "pdb", "pdb_id": spec["pdb_id"],
                    "chain": spec["chain"], "start": spec["start"], "end": spec["end"],
                },
            ))
    return cases + build_ss_cases()


# ---------------------------------------------------------------------------
# Templates (built once, cached on disk, kept out of Mongo)
# ---------------------------------------------------------------------------

class _MemoryFile:
    def __init__(self, name: str, text: str):
        self.filename = name
        self._data = text.encode()

    def read(self) -> bytes:
        return self._data


def parse_template_in_memory(pdb_text: str, name: str) -> Dict[str, Any]:
    from unittest.mock import patch

    from app.services import structures

    captured: Dict[str, Any] = {}

    def _fake_upload(pdb_text, chains, source, *, warnings=None):
        captured.update(pdb_text=pdb_text, chains=chains, source=source, warnings=list(warnings or []))
        return {"_id": f"bench-{name}", "chains": chains, "warnings": list(warnings or [])}

    with patch.object(structures, "handle_template_upload", _fake_upload):
        structures.parse_pdb_file(file_storage=_MemoryFile(f"{name}.pdb", pdb_text))
    return captured


def _omega_atoms(bb_prev: Dict[str, int], bb: Dict[str, int]) -> Tuple[int, int, int, int]:
    return bb_prev["CA"], bb_prev["C"], bb["N"], bb["CA"]


def build_self_template(
    parent_biln: str, *, cis_pro: bool, pro_pos: int, seed: int = 42,
    attempt_timeout_s: float = 300.0, max_attempts: int = 10,
) -> Tuple[str, Dict[str, Any]]:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms

    from app.lib.conformer import get_backbones, get_molecule

    rd_mol, pp_mol, _seq = get_molecule(parent_biln)
    mol = Chem.AddHs(rd_mol, addResidueInfo=True)
    used_seed, t0 = None, time.monotonic()
    for attempt_seed in range(seed, seed + max_attempts):
        params = AllChem.ETKDGv3()
        params.randomSeed = attempt_seed
        params.useRandomCoords = True
        params.timeout = int(attempt_timeout_s)
        if AllChem.EmbedMolecule(mol, params) == 0:
            used_seed = attempt_seed
            break
    if used_seed is None:
        raise RuntimeError(f"could not embed self-template for {parent_biln} in {max_attempts} attempts")
    embed_s = round(time.monotonic() - t0, 1)

    backbone = get_backbones(molecule=pp_mol)[0]
    target = 0.0 if cis_pro else 180.0
    omega_idx = _omega_atoms(backbone[pro_pos - 2], backbone[pro_pos - 1])
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *omega_idx, target)

    if AllChem.MMFFHasAllMoleculeParams(mol):
        ff = AllChem.MMFFGetMoleculeForceField(mol, AllChem.MMFFGetMoleculeProperties(mol))
        ff.MMFFAddTorsionConstraint(*omega_idx, False, target - 5.0, target + 5.0, 1000.0)
    else:
        ff = AllChem.UFFGetMoleculeForceField(mol)
        ff.UFFAddTorsionConstraint(*omega_idx, False, target - 5.0, target + 5.0, 1000.0)
    ff.Minimize(maxIts=2000)

    omega = rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *omega_idx)
    meta = {
        "seed": used_seed, "embed_s": embed_s, "attempt_timeout_s": attempt_timeout_s,
        "pro_omega_deg": round(omega, 1), "method": "ETKDGv3 + restrained MMFF/UFF relax",
    }
    return Chem.MolToPDBBlock(Chem.RemoveHs(mol)), meta


def fetch_pdb(pdb_id: str) -> str:
    from app.services.structures import _load_pdb_text

    text, _fmt = _load_pdb_text(None, pdb_id)
    return text


def _build_template_file(tpl: Dict[str, Any], path: str, attempt_timeout_s: float, max_attempts: int) -> Dict[str, Any]:
    """Build one template and write it to ``path`` (runs in a worker process)."""
    t0 = time.monotonic()
    if tpl["source"] == "self":
        pdb_text, meta = build_self_template(
            tpl["parent_biln"], cis_pro=tpl["cis_pro"], pro_pos=tpl["pro_pos"],
            attempt_timeout_s=attempt_timeout_s, max_attempts=max_attempts,
        )
    else:
        pdb_text, meta = fetch_pdb(tpl["pdb_id"]), {"pdb_id": tpl["pdb_id"]}
    parsed = parse_template_in_memory(pdb_text, tpl["key"])
    Path(path).write_text(json.dumps({"key": tpl["key"], "meta": meta, **parsed}))
    return {"key": tpl["key"], "build_s": round(time.monotonic() - t0, 1), **meta}


def ensure_templates(
    cases: List[Case], cache: Path, *, jobs: int = 4,
    attempt_timeout_s: float = 300.0, max_attempts: int = 10,
) -> Dict[str, str]:
    """Build missing templates in parallel processes. Returns ``{key: error}`` for templates that failed."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    tpl_dir = cache / "templates"
    tpl_dir.mkdir(parents=True, exist_ok=True)
    todo: Dict[str, Dict[str, Any]] = {}
    for case in cases:
        tpl = case.template
        if tpl and tpl["key"] not in todo and not (tpl_dir / f"{tpl['key']}.json").exists():
            todo[tpl["key"]] = tpl
    errors: Dict[str, str] = {}
    if not todo:
        return errors

    print(f"[template] building {len(todo)} template(s): {', '.join(todo)}", flush=True)
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=max(1, min(jobs, len(todo))), mp_context=ctx) as pool:
        futures = {
            pool.submit(_build_template_file, tpl, str(tpl_dir / f"{key}.json"), attempt_timeout_s, max_attempts): key
            for key, tpl in todo.items()
        }
        for fut in as_completed(futures):
            key = futures[fut]
            try:
                info = fut.result()
                print(f"[template] built {key}: {info}", flush=True)
            except Exception as exc:  # noqa: BLE001 - reported, cases are skipped
                errors[key] = f"{type(exc).__name__}: {exc}"
                print(f"[template] FAILED {key}: {errors[key]}", flush=True)
    return errors


def load_template(cache: Path, key: str) -> Dict[str, Any]:
    return json.loads((cache / "templates" / f"{key}.json").read_text())


def _template_meta(cache: Path, cases: List[Case]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key in sorted({c.template["key"] for c in cases if c.template}):
        path = cache / "templates" / f"{key}.json"
        if path.exists():
            out[key] = json.loads(path.read_text()).get("meta", {})
    return out


# ---------------------------------------------------------------------------
# Child process: one run
# ---------------------------------------------------------------------------

def _instrument_embedding(calls_path: Path) -> List[Dict[str, Any]]:
    from rdkit.Chem import AllChem, rdDistGeom

    from app.lib.embedding.capabilities import failure_counts

    records: List[Dict[str, Any]] = []
    t_start = time.monotonic()

    def _params_of(args, kwargs) -> Optional[rdDistGeom.EmbedParameters]:
        for value in list(args) + list(kwargs.values()):
            if isinstance(value, rdDistGeom.EmbedParameters):
                return value
        return None

    def _wrap(name: str, fn: Callable) -> Callable:
        def wrapper(mol, *args, **kwargs):
            params = _params_of(args, kwargs)
            if params is not None:
                params.trackFailures = True
            t0 = time.monotonic()
            result = fn(mol, *args, **kwargs)
            dt = time.monotonic() - t0
            if name == "EmbedMultipleConfs":
                obtained = len(list(result))
                ok = obtained > 0
            else:
                obtained = 1 if result == 0 else 0
                ok = result == 0
            counts = failure_counts(params) if params is not None else {}
            rec = {
                "fn": name, "t": round(t0 - t_start, 3), "dt": round(dt, 3), "ok": ok,
                "obtained": obtained, "n_atoms": mol.GetNumAtoms(), "failure_counts": counts,
                "seed": getattr(params, "randomSeed", None) if params is not None else None,
                "bounds_inconsistent": (not ok) and params is not None and not counts,
            }
            records.append(rec)
            with calls_path.open("a") as fh:
                fh.write(json.dumps(rec) + "\n")
            return result
        return wrapper

    AllChem.EmbedMolecule = _wrap("EmbedMolecule", AllChem.EmbedMolecule)
    AllChem.EmbedMultipleConfs = _wrap("EmbedMultipleConfs", AllChem.EmbedMultipleConfs)
    return records


def _mapping_for(tpl: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "enabled": True, "chain_id": tpl["chain"], "start": tpl["start"], "end": tpl["end"],
        "offset": 0, "manual_masks": [], "seq_idx": 0,
    }


def _template_atoms(pdb_text: str, chain: str) -> Dict[Tuple[int, str, str], Tuple[float, float, float]]:
    atoms: Dict[Tuple[int, str, str], Tuple[float, float, float]] = {}
    for line in pdb_text.splitlines():
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54 or line[21] != chain:
            continue
        if line[76:78].strip() == "H":
            continue
        key = (int(line[22:26]), line[26].strip(), line[12:16].strip())
        atoms.setdefault(key, (float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return atoms


def omega_deg(p0, p1, p2, p3) -> float:
    import numpy as np

    b0 = np.subtract(p0, p1)
    b1 = np.subtract(p2, p1)
    b2 = np.subtract(p3, p2)
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def compute_metrics(mol, case: Case, tpl: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    import numpy as np
    from rdkit import Chem

    from app.lib.conformer import get_backbones, get_molecule

    out: Dict[str, Any] = {}
    pos = mol.GetConformer().GetPositions()
    _rd, pp_mol, _seq = get_molecule(case.biln)
    backbone = list(get_backbones(molecule=pp_mol)[0])

    cis_out = []
    for i in range(1, len(backbone)):
        a, b = backbone[i - 1], backbone[i]
        if a and b and abs(omega_deg(*(pos[j] for j in _omega_atoms(a, b)))) < CIS_THRESHOLD_DEG:
            cis_out.append(i + 1)
    out["cis_bonds_output"] = cis_out

    graph = Chem.Mol(mol)
    graph.RemoveAllConformers()
    from3d = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(from3d)
    lab_graph = dict(Chem.FindMolChiralCenters(graph, includeUnassigned=True, useLegacyImplementation=False))
    lab_3d = dict(Chem.FindMolChiralCenters(from3d, includeUnassigned=True, useLegacyImplementation=False))
    out["stereo_mismatches"] = sum(
        1 for idx, lab in lab_graph.items() if lab in ("R", "S") and lab_3d.get(idx) != lab
    )

    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    topo = Chem.GetDistanceMatrix(mol)[np.ix_(heavy, heavy)]
    xyz = pos[heavy]
    dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    ptable = Chem.GetPeriodicTable()
    rvdw = np.array([ptable.GetRvdw(mol.GetAtomWithIdx(i).GetAtomicNum()) for i in heavy])
    limit = CLASH_FACTOR * (rvdw[:, None] + rvdw[None, :])
    mask = np.triu(topo > 3, k=1)
    out["clashes"] = int(((dist < limit) & mask).sum())
    out["min_contact_ratio"] = round(float((dist / limit)[mask].min()), 3) if mask.any() else None

    if tpl is None:
        return out

    from app.services.structures import resolve_slot_slice

    chain = next(c for c in tpl["chains"] if str(c["id"]) == case.template["chain"])
    slots = resolve_slot_slice(chain["residues"], case.template["start"], case.template["end"])
    tatoms = _template_atoms(tpl["pdb_text"], case.template["chain"])
    edited = {e["pos"] for e in case.edits}

    info_by_res: Dict[int, List[Tuple[int, str]]] = {}
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if atom.GetAtomicNum() > 1 and info is not None:
            info_by_res.setdefault(info.GetResidueNumber(), []).append((atom.GetIdx(), info.GetName().strip()))

    bb_sq: List[float] = []
    kept_sq: List[float] = []
    cis_tpl: List[int] = []
    for k, slot in enumerate(slots):
        res_no = k + 1
        key = (slot["resid"], slot.get("icode") or "")
        if slot.get("observed", True) and k < len(backbone) and backbone[k]:
            for name in ("N", "CA", "C", "O"):
                t = tatoms.get(key + (name,))
                if t is not None and backbone[k].get(name) is not None:
                    bb_sq.append(float(np.sum((pos[backbone[k][name]] - np.array(t)) ** 2)))
            if res_no not in edited:
                for idx, name in info_by_res.get(res_no, []):
                    t = tatoms.get(key + (name,))
                    if t is not None:
                        kept_sq.append(float(np.sum((pos[idx] - np.array(t)) ** 2)))
        if k > 0:
            pkey = (slots[k - 1]["resid"], slots[k - 1].get("icode") or "")
            pts = [tatoms.get(pkey + ("CA",)), tatoms.get(pkey + ("C",)),
                   tatoms.get(key + ("N",)), tatoms.get(key + ("CA",))]
            if all(p is not None for p in pts) and abs(omega_deg(*pts)) < CIS_THRESHOLD_DEG:
                cis_tpl.append(res_no)

    out["backbone_rmsd"] = round(math.sqrt(statistics.fmean(bb_sq)), 3) if bb_sq else None
    out["backbone_atoms"] = len(bb_sq)
    out["kept_heavy_rmsd"] = round(math.sqrt(statistics.fmean(kept_sq)), 3) if kept_sq else None
    out["kept_heavy_atoms"] = len(kept_sq)
    out["cis_bonds_template"] = cis_tpl
    return out


def run_child(case: Case, seed: int, cache: Path, out_path: Path, calls_path: Path,
              embed_params: Optional[Dict[str, Any]] = None,
              embedding_options: Optional[Dict[str, Any]] = None) -> None:
    import resource

    import numpy as np

    random.seed(seed)
    np.random.seed(seed % (2 ** 32))
    calls = _instrument_embedding(calls_path)

    from app.services import pypept_service as svc

    progress_events = 0

    def progress(_evt: Dict[str, Any]) -> None:
        nonlocal progress_events
        progress_events += 1

    result: Dict[str, Any] = {"case_id": case.id, "seed": seed}
    tpl = None
    t0 = time.monotonic()
    try:
        if case.kind == "ss":
            report = {}
            ok, mol = svc.generate_conformer(
                biln=case.biln, constraints=[case.ss], no_hydrogens=False, is_protonated=True, ph_value=7.4,
                embed_params=embed_params, progress_callback=progress, embedding_options=embedding_options,
                report=report,
            )
            result["ss_quality"] = report.get("ss_quality")
        elif case.kind == "no_template":
            ok, mol = svc.generate_conformer(
                biln=case.biln, constraints=[], no_hydrogens=False, is_protonated=True, ph_value=7.4,
                embed_params=embed_params, progress_callback=progress, embedding_options=embedding_options,
            )
        else:
            tpl = load_template(cache, case.template["key"])
            svc.get_template_chains = lambda _tid: (tpl["pdb_text"], tpl["chains"], {"_id": _tid})
            report: Dict[str, Any] = {}
            ok, mol = svc.generate_conformer_from_template(
                biln=case.biln, template_id=f"bench-{case.template['key']}",
                scaffold_mappings=[_mapping_for(case.template)], no_hydrogens=False,
                is_protonated=False, ph_value=7.4, embed_params=embed_params,
                progress_callback=progress, report=report, embedding_options=embedding_options,
            )
            result["template_warnings"] = report.get("template_warnings", [])
            result["pipeline"] = _pipeline_info(report)
        result["wall_s"] = round(time.monotonic() - t0, 3)
        result["outcome"] = "success" if ok and mol is not None else "failed"
        if result["outcome"] == "success":
            result["metrics"] = compute_metrics(mol, case, tpl)
    except Exception as exc:  # noqa: BLE001 - recorded in the benchmark output
        result["wall_s"] = round(time.monotonic() - t0, 3)
        result["outcome"] = "error"
        result["error"] = f"{type(exc).__name__}: {exc}"
        result["traceback"] = traceback.format_exc()[-4000:]
    result["progress_events"] = progress_events
    result["n_calls"] = len(calls)
    result["peak_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    out_path.write_text(json.dumps(result))


def _pipeline_info(report: Dict[str, Any]) -> Dict[str, Any]:
    """Mode actually run, plan routing and mode A validation, from the service report."""
    plan = report.get("rebuild_plan") or {}
    validation = report.get("validation")
    info: Dict[str, Any] = {
        "pipeline_mode": report.get("pipeline_mode"),
        "plan_mode": plan.get("mode"),
        "route_reasons": plan.get("route_reasons"),
        "n_targets": plan.get("n_targets"),
        "n_fragments": len(plan.get("fragments") or []) if plan else None,
    }
    if validation is not None:
        info["validation_passed"] = validation.get("passed")
        info["validation_failed_checks"] = [c["name"] for c in validation.get("checks", []) if not c.get("passed")]
    return info


# ---------------------------------------------------------------------------
# Parent: scheduling, aggregation, reporting
# ---------------------------------------------------------------------------

def summarise_calls(calls: List[Dict[str, Any]]) -> Dict[str, Any]:
    totals: Dict[str, int] = {}
    for c in calls:
        for k, v in c["failure_counts"].items():
            totals[k] = totals.get(k, 0) + v
    return {
        "n_calls": len(calls),
        "embed_s": round(sum(c["dt"] for c in calls), 3),
        "failed_calls": sum(1 for c in calls if not c["ok"]),
        "bounds_inconsistent_calls": sum(1 for c in calls if c.get("bounds_inconsistent")),
        "failure_totals": dict(sorted(totals.items(), key=lambda kv: -kv[1])),
    }


def run_one(case: Case, seed: int, *, cache: Path, max_wall: float,
            embed_params: Optional[Dict[str, Any]] = None, scenario: str = "legacy",
            embedding_options: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    run_dir = cache / "runs" / f"{case.id}-{scenario}-s{seed}-{time.time_ns()}"
    run_dir.mkdir(parents=True, exist_ok=True)
    out_path, calls_path, log_path = run_dir / "result.json", run_dir / "calls.jsonl", run_dir / "child.log"
    cmd = [sys.executable, str(Path(__file__).resolve()), "_child", "--case", json.dumps(asdict(case)),
           "--seed", str(seed), "--cache", str(cache), "--out", str(out_path), "--calls", str(calls_path),
           "--embed-params", json.dumps(embed_params), "--embedding-options", json.dumps(embedding_options)]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    t0 = time.monotonic()
    timed_out, returncode = False, None
    with log_path.open("w") as log:
        try:
            returncode = subprocess.run(
                cmd, stdout=log, stderr=subprocess.STDOUT, timeout=max_wall, env=env, cwd=REPO
            ).returncode
        except subprocess.TimeoutExpired:
            timed_out = True
    total_s = round(time.monotonic() - t0, 3)

    calls = []
    if calls_path.exists():
        calls = [json.loads(line) for line in calls_path.read_text().splitlines() if line.strip()]
    if out_path.exists():
        result = json.loads(out_path.read_text())
    else:
        result = {"case_id": case.id, "seed": seed, "outcome": "timeout" if timed_out else "crashed",
                  "wall_s": None, "returncode": returncode}
        if not timed_out:
            result["log_tail"] = log_path.read_text()[-3000:]
    result["scenario"] = scenario
    result["process_s"] = total_s
    result["calls"] = summarise_calls(calls)
    result["log"] = str(log_path)
    return result


def _median(values: List[Any]) -> Optional[float]:
    vals = [v for v in values if v is not None]
    return round(statistics.median(vals), 3) if vals else None


def row_key(case_id: str, scenario: Optional[str]) -> str:
    """Summary row id: the case, plus the scenario unless it is the legacy (pre-PR 13) one."""
    return case_id if scenario in (None, "legacy") else f"{case_id} [{scenario}]"


def summarise(cases: List[Case], runs: List[Dict[str, Any]],
              scenarios: Optional[List[str]] = None) -> List[Dict[str, Any]]:
    by_key: Dict[Tuple[str, str], List[Dict[str, Any]]] = {}
    for r in runs:
        by_key.setdefault((r["case_id"], r.get("scenario", "legacy")), []).append(r)
    rows = []
    for case in cases:
        for scenario in (scenarios or ["legacy"]):
            rows.extend(_summary_row(case, scenario, by_key.get((case.id, scenario))))
    return rows


def _summary_row(case: Case, scenario: str, rs: Optional[List[Dict[str, Any]]]) -> List[Dict[str, Any]]:
    if not rs:
        return []
    ok = [r for r in rs if r["outcome"] == "success"]

    def metric(name: str) -> Optional[float]:
        return _median([r.get("metrics", {}).get(name) for r in ok])

    totals: Dict[str, int] = {}
    for r in rs:
        for k, v in r["calls"]["failure_totals"].items():
            totals[k] = totals.get(k, 0) + v
    pipelines = [r.get("pipeline") or {} for r in rs]
    modes: Dict[str, int] = {}
    for info in pipelines:
        if info.get("pipeline_mode"):
            modes[info["pipeline_mode"]] = modes.get(info["pipeline_mode"], 0) + 1
    validated = [info["validation_passed"] for info in pipelines if "validation_passed" in info]
    ss_extra = _ss_summary(ok) if case.kind == "ss" else {}
    return [{
        "row": row_key(case.id, scenario), "case_id": case.id, "scenario": scenario,
        "kind": case.kind, "length": case.length, "variant": case.variant,
        "runs": len(rs), "success": len(ok),
        "outcomes": {o: sum(1 for r in rs if r["outcome"] == o) for o in sorted({r["outcome"] for r in rs})},
        # Timed-out runs count as the wall limit (lower bound of their real duration).
        "median_time_s": _median([r.get("wall_s") or r.get("process_s") for r in rs]),
        "max_time_s": max((r.get("wall_s") or r.get("process_s") or 0) for r in rs),
        "median_time_success_s": _median([r.get("wall_s") for r in ok]),
        "median_calls": _median([r["calls"]["n_calls"] for r in rs]),
        "median_backbone_rmsd": metric("backbone_rmsd"),
        "median_kept_heavy_rmsd": metric("kept_heavy_rmsd"),
        "median_clashes": metric("clashes"),
        "median_stereo_mismatches": metric("stereo_mismatches"),
        "median_peak_rss_mb": _median([r.get("peak_rss_mb") for r in rs]),
        "pipeline_modes": modes,
        "validation_passed": f"{sum(validated)}/{len(validated)}" if validated else None,
        "top_failure_causes": dict(sorted(totals.items(), key=lambda kv: -kv[1])[:3]),
        **ss_extra,
    }]


def _ss_summary(ok: List[Dict[str, Any]]) -> Dict[str, Any]:
    """SS quality of the successful runs of one row (step 4 `ss_quality`)."""
    qs = [r["ss_quality"] for r in ok if r.get("ss_quality")]
    hb_n = sum(q["helix_hbonds"]["n"] for q in qs)
    hb_ok = sum(q["helix_hbonds"]["ok"] for q in qs)
    return {
        "ss_helix_hbonds": f"{hb_ok}/{hb_n}" if hb_n else None,
        "ss_helix_fraction_ok": round(hb_ok / hb_n, 3) if hb_n else None,
        "ss_median_phi_psi_mae": _median([q["phi_psi"]["mae"] for q in qs]),
        "ss_max_phi_psi_max": max((q["phi_psi"]["max"] for q in qs if q["phi_psi"]["max"] is not None),
                                  default=None),
        "ss_median_heavy_clashes": _median([q["heavy_clashes"] for q in qs]),
        "ss_max_stereo_inverted": max((q["stereo_inverted"] for q in qs), default=None),
        "ss_segments": sorted({s["residues"] for q in qs for s in q["segments"]}),
        "ss_dropped": sorted({f"{d['residues']} ({d['reason']})" for q in qs for d in q["dropped"]}),
    }


# Plan §5 acceptance criteria (ss-constraints).
SS_LEGACY, SS_IDEAL = "SS-legacy", "SS-ideal"
SS_EXEMPT_FAILURE = re.compile(r"^ss-L40-noss-E$")  # study F7: may fail in both methods
SS_SPEEDUP_MIN, SS_SPEEDUP_MIN_LENGTH = 1.5, 30
SS_HELIX_FRACTION_MIN, SS_PHI_PSI_MAE_MAX = 0.90, 5.0


def ss_verdict(summary: List[Dict[str, Any]], runs: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """Plan §5 criteria for SS-ideal against SS-legacy, from the summary rows and the runs."""
    rows = {(r["case_id"], r["scenario"]): r for r in summary if r.get("kind") == "ss"}
    cases = sorted({cid for cid, sc in rows if sc == SS_LEGACY} & {cid for cid, sc in rows if sc == SS_IDEAL})
    if not cases:
        return None
    leg = {c: rows[(c, SS_LEGACY)] for c in cases}
    new = {c: rows[(c, SS_IDEAL)] for c in cases}

    # 1. every case legacy embeds also embeds (as often), except the F7 case
    success_bad = [c for c in cases if not SS_EXEMPT_FAILURE.match(c) and new[c]["success"] < leg[c]["success"]]
    # 2. median time <= legacy on every case; >= 1.5x faster on the median of the L >= 30 cases
    slower = [c for c in cases if (new[c]["median_time_s"] or 0) > (leg[c]["median_time_s"] or 0)]
    speedups = [leg[c]["median_time_s"] / new[c]["median_time_s"] for c in cases
                if new[c]["length"] >= SS_SPEEDUP_MIN_LENGTH and new[c]["median_time_s"]]
    speedup = round(statistics.median(speedups), 2) if speedups else None

    def pooled(scenario: str) -> Dict[str, Any]:
        qs = [r["ss_quality"] for r in runs
              if r.get("scenario") == scenario and r["outcome"] == "success" and r.get("ss_quality")]
        hb_n = sum(q["helix_hbonds"]["n"] for q in qs)
        hb_ok = sum(q["helix_hbonds"]["ok"] for q in qs)
        pp_n = sum(q["phi_psi"]["n"] for q in qs)
        pp_sum = sum(q["phi_psi"]["mae"] * q["phi_psi"]["n"] for q in qs if q["phi_psi"]["n"])
        clashes = [q["heavy_clashes"] for q in qs]
        return {
            "runs": len(qs),
            "helix_fraction_ok": round(hb_ok / hb_n, 3) if hb_n else None, "helix_hbonds": f"{hb_ok}/{hb_n}",
            "phi_psi_mae": round(pp_sum / pp_n, 2) if pp_n else None,
            "stereo_inverted_runs": sum(1 for q in qs if q["stereo_inverted"]),
            "median_heavy_clashes": _median(clashes),
        }

    q_leg, q_new = pooled(SS_LEGACY), pooled(SS_IDEAL)
    criteria = {
        "1_success": {"passed": not success_bad, "cases_worse_than_legacy": success_bad},
        "2_time": {
            "passed": not slower and speedup is not None and speedup >= SS_SPEEDUP_MIN,
            "cases_slower_than_legacy": slower,
            "median_speedup_L_ge_30": speedup,
        },
        "3_geometry": {
            "passed": (q_new["helix_fraction_ok"] or 0) >= SS_HELIX_FRACTION_MIN
                      and q_new["phi_psi_mae"] is not None and q_new["phi_psi_mae"] <= SS_PHI_PSI_MAE_MAX,
            "helix_fraction_ok": q_new["helix_fraction_ok"], "phi_psi_mae": q_new["phi_psi_mae"],
        },
        "4_stereo_clashes": {
            "passed": q_new["stereo_inverted_runs"] == 0
                      and (q_new["median_heavy_clashes"] or 0) <= (q_leg["median_heavy_clashes"] or 0),
            "stereo_inverted_runs": q_new["stereo_inverted_runs"],
            "median_heavy_clashes": q_new["median_heavy_clashes"],
            "legacy_median_heavy_clashes": q_leg["median_heavy_clashes"],
        },
    }
    return {"passed": all(c["passed"] for c in criteria.values()), "criteria": criteria,
            "pooled": {SS_LEGACY: q_leg, SS_IDEAL: q_new}, "cases": len(cases)}


def ss_markdown(doc: Dict[str, Any]) -> List[str]:
    rows = [r for r in doc["summary"] if r.get("kind") == "ss"]
    if not rows:
        return []

    def fmt(v: Any) -> str:
        return "–" if v is None else str(v)

    lines = [
        "", "## Secondary-structure quality", "",
        "Successful runs only. Helix H-bonds: O(i)···N(i+4) in 2.7–3.3 Å inside measured segments "
        "(`ideal_segments`: kept segments; `legacy`: every H/E run). φ/ψ in degrees.", "",
        "| Case | Success | Median time (s) | Helix H-bonds | φ/ψ MAE (median) | φ/ψ max | Heavy clashes (median) "
        "| Stereo inverted (max) | Dropped segments |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(
            f"| `{r['row']}` | {r['success']}/{r['runs']} | {fmt(r['median_time_s'])} | {fmt(r['ss_helix_hbonds'])} "
            f"| {fmt(r['ss_median_phi_psi_mae'])} | {fmt(r['ss_max_phi_psi_max'])} "
            f"| {fmt(r['ss_median_heavy_clashes'])} | {fmt(r['ss_max_stereo_inverted'])} "
            f"| {', '.join(r['ss_dropped']) or '–'} |"
        )
    verdict = ss_verdict(doc["summary"], doc["runs"])
    if verdict is not None:
        lines += ["", f"## Plan §5 verdict: {'PASS' if verdict['passed'] else 'FAIL'} ({verdict['cases']} cases)", ""]
        for name, c in verdict["criteria"].items():
            details = ", ".join(f"{k} {json.dumps(v)}" for k, v in c.items() if k != "passed")
            lines.append(f"- {name}: {'pass' if c['passed'] else 'FAIL'} — {details}")
        for scenario, q in verdict["pooled"].items():
            lines.append(f"- pooled `{scenario}`: " + ", ".join(f"{k} {v}" for k, v in q.items()))
    return lines


_MODE_SHORT = {"local_rebuild": "A", "global_restrained": "B"}


def to_markdown(doc: Dict[str, Any]) -> str:
    meta = doc["meta"]
    lines = [
        f"# Embedding benchmark — {meta['label']}",
        "",
        f"- Date: {meta['date']}; commit `{meta['git_commit']}`; RDKit {meta['rdkit']}; Python {meta['python']}",
        f"- Seeds: {meta['seeds']}; parallel runs: {meta['jobs']}; wall limit per run: {meta['max_wall_s']} s; "
        f"host: {meta['cpu_count']} CPUs",
        f"- Embed params sent: `{json.dumps(meta['embed_params'])}`",
        *[f"- Scenario `{name}`: embedding_options `{json.dumps(opts)}`"
          for name, opts in (meta.get("scenarios") or {}).items()],
        "- Time = service call wall time; timed-out runs count as the wall limit (lower bound).",
    ]
    if not meta.get("complete", True):
        lines.append(f"- **Partial results**: {meta.get('finished_runs')} / {meta.get('planned_runs')} runs finished.")
    lines += [
        "",
        "| Case | Runs | Outcomes | Median time (s) | Max time (s) | Median embed calls | Backbone RMSD (Å) "
        "| Kept heavy RMSD (Å) | Clashes | Stereo mismatches | Pipeline | Validation | Peak RSS (MB) "
        "| Top failure causes |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]

    def fmt(v: Any) -> str:
        return "–" if v is None else str(v)

    for row in doc["summary"]:
        causes = ", ".join(f"{k} {v}" for k, v in row["top_failure_causes"].items()) or "–"
        outcomes = ", ".join(f"{k} {v}" for k, v in row["outcomes"].items())
        modes = ", ".join(f"{_MODE_SHORT.get(k, k)} {v}" for k, v in (row.get("pipeline_modes") or {}).items())
        lines.append(
            f"| `{row.get('row', row['case_id'])}` | {row['runs']} | {outcomes} | {fmt(row['median_time_s'])} "
            f"| {fmt(row.get('max_time_s'))} | {fmt(row['median_calls'])} | {fmt(row['median_backbone_rmsd'])} "
            f"| {fmt(row['median_kept_heavy_rmsd'])} | {fmt(row['median_clashes'])} "
            f"| {fmt(row['median_stereo_mismatches'])} | {modes or '–'} | {fmt(row.get('validation_passed'))} "
            f"| {fmt(row.get('median_peak_rss_mb'))} | {causes} |"
        )
    lines += ss_markdown(doc)
    return "\n".join(lines) + "\n"


def _git_commit() -> str:
    try:
        sha = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, text=True).strip()
        dirty = subprocess.call(["git", "diff", "--quiet", "HEAD", "--", "app"], cwd=REPO) != 0
        return sha + ("+dirty(app)" if dirty else "")
    except Exception:  # noqa: BLE001
        return "unknown"


def cmd_run(args: argparse.Namespace) -> int:
    import rdkit

    cases = [c for c in build_cases() if re.search(args.filter, c.id)]
    if not cases:
        print("no case matches the filter", file=sys.stderr)
        return 2
    embed_params = json.loads(args.embed_params)
    if embed_params is not None and not isinstance(embed_params, dict):
        print("--embed-params must be a JSON object or null", file=sys.stderr)
        return 2
    scenarios = _parse_scenarios(args.scenarios, args.embedding_options)
    if scenarios is None:
        return 2
    cache = Path(args.cache)
    template_errors = ensure_templates(
        cases, cache, jobs=args.jobs, attempt_timeout_s=args.template_timeout, max_attempts=args.template_attempts,
    )

    seeds = list(range(args.seed_base, args.seed_base + args.seeds))
    runnable = [c for c in cases if not (c.template and c.template["key"] in template_errors)]
    jobs = [(c, name, s) for c in runnable for name in scenarios
            if c.kind in scenario_kinds(name) for s in seeds]
    print(f"[run] {len(runnable)} cases x {len(scenarios)} scenarios x {len(seeds)} seeds -> {len(jobs)} runs, {args.jobs} parallel, "
          f"wall limit {args.max_wall} s", flush=True)

    runs: List[Dict[str, Any]] = [
        {"case_id": c.id, "seed": s, "scenario": name, "outcome": "template_unavailable", "wall_s": None,
         "process_s": None, "error": template_errors[c.template["key"]], "calls": summarise_calls([])}
        for c in cases if c not in runnable for name in scenarios
        if c.kind in scenario_kinds(name) for s in seeds
    ]
    date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out = Path(args.out) if args.out else DEFAULT_OUT_DIR / f"{args.label}-{date}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    meta = {
        "label": args.label, "date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_commit": _git_commit(), "rdkit": rdkit.__version__, "python": platform.python_version(),
        "cpu_count": os.cpu_count(), "jobs": args.jobs, "seeds": seeds, "max_wall_s": args.max_wall,
        "embed_params": embed_params, "scenarios": scenarios, "filter": args.filter, "planned_runs": len(jobs),
        "template_errors": template_errors,
        "templates": _template_meta(cache, cases),
    }
    order = {c.id: i for i, c in enumerate(cases)}
    scenario_order = {name: i for i, name in enumerate(scenarios)}

    def _write(complete: bool) -> None:
        ordered = sorted(runs, key=lambda r: (order[r["case_id"]], scenario_order[r["scenario"]], r["seed"]))
        doc = {
            "meta": {**meta, "complete": complete, "finished_runs": len(ordered)},
            "cases": [asdict(c) for c in cases],
            "summary": summarise(cases, ordered, list(scenarios)),
            "runs": ordered,
        }
        out.write_text(json.dumps(doc, indent=1))
        out.with_suffix(".md").write_text(to_markdown(doc))

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_one, c, s, cache=cache, max_wall=args.max_wall, embed_params=embed_params,
                               scenario=name, embedding_options=scenarios[name])
                   for c, name, s in jobs]
        for n, fut in enumerate(as_completed(futures), 1):
            res = fut.result()
            runs.append(res)
            _write(complete=False)
            print(f"[{n}/{len(jobs)}] {row_key(res['case_id'], res['scenario'])} seed={res['seed']} {res['outcome']} "
                  f"time={res.get('wall_s') or res.get('process_s')} calls={res['calls']['n_calls']}", flush=True)

    _write(complete=True)
    print(f"[run] wrote {out} and {out.with_suffix('.md')}")
    return 0


def _parse_scenarios(names: str, custom: Optional[str]) -> Optional[Dict[str, Any]]:
    """``--scenarios`` names (and ``--embedding-options`` as the ``custom`` scenario) -> options."""
    out: Dict[str, Any] = {}
    for name in [n.strip() for n in names.split(",") if n.strip()]:
        if name not in SCENARIOS:
            print(f"unknown scenario {name!r}; known: {', '.join(SCENARIOS)}", file=sys.stderr)
            return None
        out[name] = SCENARIOS[name]["options"]
    if custom is not None:
        options = json.loads(custom)
        if not isinstance(options, dict):
            print("--embedding-options must be a JSON object", file=sys.stderr)
            return None
        if names == "legacy":
            out = {}
        out["custom"] = options
    return out


def cmd_list(_args: argparse.Namespace) -> int:
    for c in build_cases():
        edits = ", ".join(f"{e['from']}{e['pos']}{e['to']}" for e in c.edits) or "-"
        tpl = c.template["key"] if c.template else "-"
        print(f"{c.id:26s} {c.kind:12s} len={c.length:<3d} template={tpl:18s} edits={edits}")
    return 0


def compare_markdown(paths: List[str]) -> str:
    """Success and median time per case across result files (cases of the last file)."""
    docs = [json.loads(Path(path).read_text()) for path in paths]
    summaries = [{r.get("row", r["case_id"]): r for r in doc["summary"]} for doc in docs]
    labels = [doc["meta"]["label"] for doc in docs]
    lines = [
        "# Embedding benchmark comparison",
        "",
        *[f"- `{label}`: {Path(path).name} (commit `{doc['meta']['git_commit']}`, "
          f"embed params `{json.dumps(doc['meta']['embed_params'])}`)" for label, path, doc in zip(labels, paths, docs)],
        "",
        "Cells: successes/runs, median time (s; timed-out runs count as the wall limit).",
        "",
        "| Case | " + " | ".join(labels) + " |",
        "|---|" + "---|" * len(labels),
    ]
    for key, last in summaries[-1].items():
        cells = []
        for summary in summaries:
            # Older files have one row per case: compare every scenario of a case against it.
            row = summary.get(key) or summary.get(last["case_id"])
            cells.append("–" if row is None else f"{row['success']}/{row['runs']}, {row['median_time_s']:.0f}")
        lines.append(f"| `{key}` | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def cmd_compare(args: argparse.Namespace) -> int:
    text = compare_markdown(args.paths)
    if args.out:
        Path(args.out).write_text(text)
    print(text)
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    print(to_markdown(json.loads(Path(args.path).read_text())))
    return 0


def cmd_child(args: argparse.Namespace) -> int:
    run_child(Case(**json.loads(args.case)), args.seed, Path(args.cache), Path(args.out), Path(args.calls),
              embed_params=json.loads(args.embed_params), embedding_options=json.loads(args.embedding_options))
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="run the benchmark")
    p_run.add_argument("--label", default="baseline")
    p_run.add_argument("--filter", default=".", help="regex on case ids (see `list`)")
    p_run.add_argument("--seeds", type=int, default=3)
    p_run.add_argument("--seed-base", type=int, default=1)
    p_run.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    p_run.add_argument("--max-wall", type=float, default=CELERY_SOFT_TIME_LIMIT_S)
    p_run.add_argument("--template-timeout", type=float, default=300.0,
                       help="per-attempt timeout (s) when building self-templates")
    p_run.add_argument("--template-attempts", type=int, default=10,
                       help="seeds tried per self-template before giving up")
    p_run.add_argument("--cache", default=str(DEFAULT_CACHE))
    p_run.add_argument("--out", default=None)
    p_run.add_argument("--embed-params", default="null",
                       help='JSON embed_params sent with every run (default: none, as the endpoints since PR 5; '
                            'baseline: \'{"use_random_coords": true, "timeout": 50}\')')
    p_run.add_argument("--scenarios", default="legacy",
                       help=f"comma-separated embedding_options sets, run on the cases of their kind: "
                            f"{', '.join(SCENARIOS)} (default: legacy = no embedding_options)")
    p_run.add_argument("--embedding-options", default=None,
                       help="JSON embedding_options for an extra `custom` scenario (alone unless --scenarios is given)")
    p_run.set_defaults(func=cmd_run)

    sub.add_parser("list", help="list benchmark cases").set_defaults(func=cmd_list)

    p_rep = sub.add_parser("report", help="print the Markdown summary of a result file")
    p_rep.add_argument("path")
    p_rep.set_defaults(func=cmd_report)

    p_cmp = sub.add_parser("compare", help="compare result files (Markdown table)")
    p_cmp.add_argument("paths", nargs="+")
    p_cmp.add_argument("--out", default=None)
    p_cmp.set_defaults(func=cmd_compare)

    p_child = sub.add_parser("_child", help=argparse.SUPPRESS)
    p_child.add_argument("--case", required=True)
    p_child.add_argument("--seed", type=int, required=True)
    p_child.add_argument("--cache", required=True)
    p_child.add_argument("--out", required=True)
    p_child.add_argument("--calls", required=True)
    p_child.add_argument("--embed-params", default="null")
    p_child.add_argument("--embedding-options", default="null")
    p_child.set_defaults(func=cmd_child)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
