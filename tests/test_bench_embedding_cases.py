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
    assert sum(c.kind == "no_template" for c in cases) == sum(c.template is None for c in cases)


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
