"""Failure tracking: log model, runner, attempt schedules (plan §7, PR 4)."""

from __future__ import annotations

import random

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.Geometry import Point3D

from app.lib.embedding import runner as runner_mod
from app.lib.embedding.capabilities import BOUNDS_INCONSISTENT, WALL_TIMEOUT, get_capabilities
from app.lib.embedding.failures import (
    CAUSE_GLOSSARY,
    EmbedCallRecord,
    EmbedLog,
    compute_hints,
    glossary,
)
from app.lib.embedding.options import resolve_options
from app.lib.embedding.params import build_embed_params
from app.lib.embedding.runner import EmbedCallContext, params_hash, run_embed_call
from app.lib.embedding.schedule import (
    DebugSettings,
    embed_with_coord_maps,
    embed_without_coord_map,
    fixed_seeds,
)

PEPTIDE = "N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)N[C@@H](Cc1ccccc1)C(=O)O"
LEGACY_PROGRESS_KEYS = {
    "stage", "mode", "state", "current", "total", "attempt_index", "total_attempts", "seed",
    "timeout_s", "elapsed_s", "attempt_elapsed_s", "attempt_timeout_s", "embedding_elapsed_total_s",
}


def _mol():
    return Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))


def _emb(**overrides):
    # The no-template timeout is size-aware by default (Q16); pin it for these unit tests.
    return resolve_options({"embedding": {"timeout_s": 50, **overrides}}, mode="no_template").options.embedding


def _factory(emb=None, calls=None):
    emb = emb or _emb()

    def make(seed, cmap, separately):
        if calls is not None:
            calls.append((seed, tuple(sorted(cmap)) if cmap else None))
        return build_embed_params(emb, seed=seed, coord_map=cmap, embed_fragments_separately=separately)

    return make


class _ListSink:
    def __init__(self, fail=False):
        self.headers, self.entries, self.finished, self.fail = [], [], [], fail

    def header(self, header):
        self.headers.append(header)

    def append(self, entry):
        if self.fail:
            raise RuntimeError("sink down")
        self.entries.append(entry)

    def finish(self, summary, outcome):
        self.finished.append((summary, outcome))


# ---------------------------------------------------------------------------
# Log model, glossary, hints
# ---------------------------------------------------------------------------

def test_glossary_explains_every_cause_of_installed_rdkit_and_synthetic_ones():
    codes = [g["code"] for g in glossary()]
    assert codes[: len(get_capabilities().failure_causes)] == list(get_capabilities().failure_causes)
    assert {BOUNDS_INCONSISTENT, WALL_TIMEOUT} <= set(codes)
    assert all(CAUSE_GLOSSARY[c]["explanation"] and CAUSE_GLOSSARY[c]["hint"] for c in codes)


def _record(**kw):
    base = dict(mode="no_template", stage="embedding", num_atoms=10, conformers_requested=1,
                conformers_obtained=0, elapsed_s=1.0, outcome="failed")
    return EmbedCallRecord(**{**base, **kw})


def test_log_numbers_entries_truncates_and_keeps_totals():
    sink = _ListSink()
    log = EmbedLog(job_id="j1", sink=sink, max_entries=2)
    log.start(mode="no_template", options={"x": 1}, fingerprint="abc", notices=[{"code": "legacy_param_ignored", "key": "verbose"}])
    log.record_call(_record(failure_counts={"INITIAL_COORDS": 3}))
    log.record_call(_record(failure_counts={"INITIAL_COORDS": 2}, outcome="success", conformers_obtained=1))
    summary = log.finish("success")

    assert sink.headers[0]["mode"] == "no_template" and sink.headers[0]["rdkit"]["version"]
    assert [e["seq"] for e in log.entries] == [1, 2]          # notice + first call kept
    assert [e["seq"] for e in sink.entries] == [1, 2]
    assert log.truncated and summary["truncated"] and summary["total_entries"] == 3
    assert summary["embed_calls"] == 2 and summary["failure_totals"] == {"INITIAL_COORDS": 5}
    assert summary["failed_calls"] == 1 and summary["conformers_obtained"] == 1
    assert sink.finished[0][1] == "success" and log.to_dict()["outcome"] == "success"


def test_sink_errors_never_interrupt_logging():
    log = EmbedLog(sink=_ListSink(fail=True))
    log.record_call(_record())
    log.notice("x")
    assert log.sink_errors == 2 and len(log.entries) == 2


def test_fallbacks_are_summarised():
    log = EmbedLog()
    log.fallback("global_restrained", "local_rebuild", "budget_exhausted")
    assert log.summary()["fallbacks"] == [{"from": "global_restrained", "to": "local_rebuild", "reason": "budget_exhausted"}]


@pytest.mark.parametrize("calls, expected", [
    ([{"failure_counts": {"FIRST_MINIMIZATION": 40}, "anchors_used": 100}], {"restraints_inconsistent"}),
    ([{"failure_counts": {"FIRST_MINIMIZATION": 40}, "anchors_used": None}], set()),
    ([{"failure_counts": {"CHECK_CHIRAL_CENTERS": 6, "ETK_MINIMIZATION": 6}}], {"stereo_mismatch"}),
    ([{"failure_counts": {"EXCEEDED_TIMEOUT": 1}}] * 2 + [{"failure_counts": {}}], {"timeouts"}),
    ([{"failure_counts": {}, "synthetic_cause": BOUNDS_INCONSISTENT}], {"impossible_restraints"}),
    ([{"failure_counts": {}, "outcome": "success"}], set()),
])
def test_hint_rules(calls, expected):
    assert {h["code"] for h in compute_hints(calls)} == expected


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

def test_run_embed_call_records_success_and_legacy_progress_keys():
    events, log = [], EmbedLog()
    params = build_embed_params(_emb(), seed=42)
    ctx = EmbedCallContext(mode="no_template", legacy_mode="no_coordmap", iteration=1, total_iterations=90,
                           progress_payload={"current": 1, "total": 90, "attempt_index": 1, "total_attempts": 90, "seed": 42})
    ids = run_embed_call(_mol(), params, ctx=ctx, log=log, progress=events.append)

    assert ids == [0]
    entry = log.entries[0]
    assert entry["type"] == "embed_call" and entry["outcome"] == "success" and entry["seed"] == 42
    assert entry["iteration"] == 1 and entry["timeout_s"] == 50.0 and entry["params_hash"]
    assert entry["timeout_enforced"] is get_capabilities().has_timeout
    assert [e["state"] for e in events][0] == "starting" and events[-1]["state"] == "finished"
    assert LEGACY_PROGRESS_KEYS <= set(events[-1]) and events[-1]["mode"] == "no_coordmap"
    assert events[-1]["success"] is True and events[-1]["pipeline_mode"] == "no_template"
    assert events[-1]["call_seq"] == entry["seq"] and "failure_counts_last" in events[-1]


def test_run_embed_call_flags_rejected_restraints():
    log = EmbedLog()
    cmap = {0: Point3D(0, 0, 0), 1: Point3D(0.3, 0, 0), 2: Point3D(10, 0, 0)}
    assert run_embed_call(_mol(), build_embed_params(_emb(), coord_map=cmap), log=log) == []
    assert log.entries[0]["outcome"] == "failed"
    assert log.entries[0]["synthetic_cause"] == BOUNDS_INCONSISTENT

    untracked = EmbedLog()
    run_embed_call(_mol(), build_embed_params(_emb(), coord_map=cmap, track_failures=False), log=untracked)
    assert untracked.entries[0]["synthetic_cause"] is None


def test_run_embed_call_reports_partial_multiple_conformers(monkeypatch):
    monkeypatch.setattr(runner_mod.AllChem, "EmbedMultipleConfs", lambda mol, numConfs, params: [0])
    log = EmbedLog()
    assert run_embed_call(_mol(), build_embed_params(_emb()), num_confs=3, log=log) == [0]
    assert log.entries[0]["outcome"] == "partial" and log.entries[0]["conformers_obtained"] == 1


def test_run_embed_call_drops_the_minus_one_id_of_a_timed_out_multiple_embedding(monkeypatch):
    # RDKit 2025.09 returns [-1] (and adds no conformer) when EmbedMultipleConfs times out.
    monkeypatch.setattr(runner_mod.AllChem, "EmbedMultipleConfs", lambda mol, numConfs, params: [-1])
    log = EmbedLog()
    assert run_embed_call(_mol(), build_embed_params(_emb()), num_confs=3, log=log) == []
    assert log.entries[0]["outcome"] == "failed" and log.entries[0]["conformers_obtained"] == 0


def test_progress_callback_errors_are_swallowed_and_silent_without_legacy_mode():
    def boom(_evt):
        raise RuntimeError("ui down")

    assert run_embed_call(_mol(), build_embed_params(_emb(), seed=1),
                          ctx=EmbedCallContext(legacy_mode="no_coordmap"), progress=boom) == [0]
    events = []
    run_embed_call(_mol(), build_embed_params(_emb(), seed=1), ctx=EmbedCallContext(stage="ss_preset"),
                   progress=events.append)
    assert events == []


def test_params_hash_ignores_seed_but_not_settings():
    emb = _emb()
    assert params_hash(build_embed_params(emb, seed=1)) == params_hash(build_embed_params(emb, seed=2))
    assert params_hash(build_embed_params(emb)) != params_hash(build_embed_params(_emb(timeout_s=20)))
    assert params_hash(build_embed_params(emb), coord_map_size=3) != params_hash(build_embed_params(emb))


# ---------------------------------------------------------------------------
# Attempt schedules
# ---------------------------------------------------------------------------

@pytest.fixture()
def always_fail(monkeypatch):
    monkeypatch.setattr(runner_mod.AllChem, "EmbedMolecule", lambda mol, params: -1)


def test_coord_map_schedule_keeps_the_former_random_draw_order(always_fail):
    cmaps = [{i: Point3D(i, 0, 0) for i in range(6)}, {i: Point3D(i, 1, 0) for i in range(10, 14)}]
    schedule = [(1.0, 2), (1.5, 1), (0.5, 2)]

    random.seed(5)
    expected = []
    for ratio, attempts in schedule:
        if not 0.0 < ratio <= 1.0:
            continue
        for _ in range(attempts):
            keys = set()
            for cmap in cmaps:
                keys |= set(random.sample(list(cmap.keys()), k=min(max(1, int(len(cmap) * ratio)), len(cmap))))
            expected.append((random.randrange(1, 2**31), tuple(sorted(keys))))

    random.seed(5)
    calls, log = [], EmbedLog()
    assert not embed_with_coord_maps(_mol(), cmaps, make_params=_factory(calls=calls), schedule=schedule, log=log)
    assert calls == expected
    assert [e["iteration"] for e in log.entries] == [1, 2, 3, 4]
    assert [e["anchors_used"] for e in log.entries] == [10, 10, 5, 5]
    assert all(e["total_iterations"] == 5 for e in log.entries)   # invalid ratio still counted (former quirk)


def test_no_coord_map_schedule_draws_one_seed_per_attempt(always_fail):
    random.seed(9)
    expected = [random.randrange(1, 2**31) for _ in range(5)]
    random.seed(9)
    calls = []
    assert not embed_without_coord_map(_mol(), make_params=_factory(calls=calls), schedule=[(1.0, 2), (0.5, 3)])
    assert [seed for seed, _ in calls] == expected

    calls.clear()
    embed_without_coord_map(_mol(), make_params=_factory(calls=calls), schedule=[])
    assert len(calls) == 10


def test_fixed_seeds_and_stop_on_success():
    calls, log = [], EmbedLog()
    assert embed_without_coord_map(_mol(), make_params=_factory(calls=calls), schedule=[(1.0, 5)],
                                   seed_source=fixed_seeds(100), log=log)
    assert [seed for seed, _ in calls] == [100] and log.entries[0]["outcome"] == "success"


def test_time_budget_stops_scheduling(always_fail):
    calls, log = [], EmbedLog()
    assert not embed_without_coord_map(_mol(), make_params=_factory(calls=calls), schedule=[(1.0, 5)],
                                       time_budget_s=0.0, log=log)
    assert calls == [] and log.entries[0]["code"] == "budget_exhausted"


def test_debug_mode_runs_single_iteration_calls_with_consecutive_seeds(monkeypatch):
    seen = []

    def fake_embed(mol, params):
        seen.append((params.randomSeed, params.maxIterations))
        return 0 if params.randomSeed == 102 else -1

    monkeypatch.setattr(runner_mod.AllChem, "EmbedMolecule", fake_embed)
    log = EmbedLog()
    emb = _emb(max_iterations=7)
    assert embed_without_coord_map(_mol(), make_params=_factory(emb), schedule=[(1.0, 1)],
                                   seed_source=fixed_seeds(100), log=log, debug=DebugSettings(max_calls=50))
    assert seen == [(100, 1), (101, 1), (102, 1)]
    assert {e["stage"] for e in log.entries} == {"debug_attempt"}


def test_debug_budget_falls_back_to_normal_calls(monkeypatch):
    seen = []
    monkeypatch.setattr(runner_mod.AllChem, "EmbedMolecule",
                        lambda mol, params: seen.append((params.randomSeed, params.maxIterations)) or -1)
    shared = build_embed_params(_emb(max_iterations=7))
    from app.lib.embedding.schedule import mutating_params_factory

    debug = DebugSettings(max_calls=2)
    embed_without_coord_map(_mol(), make_params=mutating_params_factory(shared), schedule=[(1.0, 1)],
                            seed_source=fixed_seeds(100), debug=debug)
    assert seen == [(100, 1), (101, 1), (102, 7)]
    assert shared.maxIterations == 7 and debug.used_calls == 2


def test_rejected_attempts_are_logged_and_the_schedule_continues(monkeypatch):
    monkeypatch.setattr(runner_mod.AllChem, "EmbedMolecule", lambda mol, params: 0)
    verdicts = iter([{"reason": "stereo_mismatch", "centres": [{"atom": 3}]}, None])
    log, calls = EmbedLog(), []
    ok = embed_without_coord_map(_mol(), make_params=_factory(calls=calls), schedule=[(1.0, 5)],
                                 seed_source=fixed_seeds(10), log=log, accept=lambda mol, cid: next(verdicts))
    assert ok and [seed for seed, _ in calls] == [10, 11]
    rejected = [e for e in log.entries if e.get("code") == "attempt_rejected"]
    assert len(rejected) == 1 and rejected[0]["details"]["reason"] == "stereo_mismatch"
    assert rejected[0]["details"]["seed"] == 10 and rejected[0]["details"]["iteration"] == 1
