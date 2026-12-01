"""Keep the embedding benchmark case set stable (scripts/bench_embedding.py, no DB needed)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "bench_embedding.py"


@pytest.fixture(scope="module")
def bench():
    spec = importlib.util.spec_from_file_location("bench_embedding", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # dataclasses resolve their module through sys.modules
    try:
        spec.loader.exec_module(module)
        yield module
    finally:
        sys.modules.pop(spec.name, None)


def test_case_set_covers_lengths_features_and_pdb(bench):
    cases = bench.build_cases()
    ids = [c.id for c in cases]
    assert len(ids) == len(set(ids))
    assert {c.length for c in cases if c.id.startswith("L")} == {10, 20, 30, 40}
    assert any(c.id.startswith("8FLQ_P-") and c.kind == "template" for c in cases)

    features = set().union(*(c.features for c in cases))
    assert {"disulfide", "cis_pro", "d_residue", "n_methyl", "noncanonical"} <= features
    assert sum(c.kind != "template" for c in cases) == sum(c.template is None for c in cases)


@pytest.mark.parametrize("length", [10, 20, 30, 40])
def test_parent_layout_and_edits_keep_cys_and_pro(bench, length):
    tokens, idx = bench._parent_tokens(length)
    assert tokens[idx["cys1"]] == tokens[idx["cys2"]] == bench.CYS
    assert idx["cys2"] - idx["cys1"] == bench.DISULFIDE_LOOP[length]
    assert tokens[idx["pro"]] == "P" and idx["pro"] > idx["cys2"]

    protected = {idx["cys1"], idx["cys2"], idx["pro"], idx["pro"] - 1}
    variants = bench.design_variants(tokens, protected)
    assert [len(v[1]) for v in variants.values()] == [0, 1, 3, 5]
    for design, edits in variants.values():
        assert len(design) == length
        assert all(e["pos"] - 1 not in protected for e in edits)
        assert all(design[e["pos"] - 1] == e["to"] != e["from"] for e in edits)
        assert len({e["pos"] for e in edits}) == len(edits)


def test_omega_helper_matches_cis_and_trans(bench):
    trans = [(0, 1, 0), (0, 0, 0), (1.3, 0, 0), (1.3, -1, 0)]
    cis = [(0, 1, 0), (0, 0, 0), (1.3, 0, 0), (1.3, 1, 0)]
    assert abs(abs(bench.omega_deg(*trans)) - 180.0) < 1e-6
    assert abs(bench.omega_deg(*cis)) < 1e-6


def test_ss_cases_and_scenarios(bench):
    cases = [c for c in bench.build_cases() if c.kind == "ss"]
    assert len(cases) == 4 * 2 * 4
    for c in cases:
        assert c.id.startswith("ss-L") and len(c.ss) == c.length == len(c.biln.split("-"))
        assert ("C(1,3)" in c.biln) == ("disulfide" in c.features) == ("-ss-" in c.id)
    l10 = {c.id: c for c in cases if c.length == 10}
    assert l10["ss-L10-noss-capH"].ss == "-HHHHHHHH-"
    assert l10["ss-L10-ss-halfH"].ss == "HHHHH-----"
    assert l10["ss-L10-ss-H"].biln == "A-C(1,3)-L-K-R-L-C(1,3)-A-P-Q"
    assert l10["ss-L10-noss-H"].biln == "A-E-L-K-R-L-E-A-P-Q"
    # SS cases only run with the SS scenarios; the other scenarios keep their case set
    assert bench.scenario_kinds("SS-ideal") == ("ss",)
    assert "ss" not in bench.scenario_kinds("legacy") and "ss" not in bench.scenario_kinds("custom")


def _ss_run(case_id, scenario, seed, wall, *, hb=(6, 6), mae=0.5, stereo=0, clashes=1):
    return {"case_id": case_id, "scenario": scenario, "seed": seed, "outcome": "success", "wall_s": wall,
            "process_s": wall, "calls": {"n_calls": 1, "failure_totals": {}},
            "ss_quality": {"helix_hbonds": {"n": hb[0], "ok": hb[1]}, "phi_psi": {"n": 10, "mae": mae, "max": mae},
                           "heavy_clashes": clashes, "stereo_inverted": stereo, "segments": [], "dropped": []}}


def test_ss_verdict(bench):
    cases = [c for c in bench.build_ss_cases() if c.id in ("ss-L10-noss-H", "ss-L30-noss-H")]
    runs = []
    for c in cases:
        for seed in (1, 2):
            runs.append(_ss_run(c.id, "SS-legacy", seed, 100.0, hb=(6, 3), mae=20.0, clashes=3))
            runs.append(_ss_run(c.id, "SS-ideal", seed, 40.0))
    summary = bench.summarise(cases, runs, ["SS-legacy", "SS-ideal"])
    verdict = bench.ss_verdict(summary, runs)
    assert verdict["passed"], verdict
    assert verdict["criteria"]["2_time"]["median_speedup_L_ge_30"] == 2.5
    md = "\n".join(bench.ss_markdown({"summary": summary, "runs": runs}))
    assert "Plan §5 verdict: PASS" in md

    runs.append(_ss_run("ss-L10-noss-H", "SS-ideal", 3, 500.0, stereo=1))
    summary = bench.summarise(cases, runs, ["SS-legacy", "SS-ideal"])
    verdict = bench.ss_verdict(summary, runs)
    assert not verdict["passed"]
    assert verdict["criteria"]["2_time"]["cases_slower_than_legacy"] == []  # median of 40, 40, 500
    assert verdict["criteria"]["4_stereo_clashes"]["stereo_inverted_runs"] == 1
