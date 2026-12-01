# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (step 4 done; step 5 next)

## Next step

**Step 5: SS benchmark** (plan §3 row 5; cases and acceptance criteria in plan §5; study §3 on load
sensitivity; F7 for the expected all-E L40 failure).

- Goal: measure `ideal_segments` against `legacy` on the plan §5 grid and give the §5 verdict
  (gate for step 6).
- Deliverables in `scripts/bench_embedding.py`:
  - SS cases: lengths 10/20/30/40 × {disulfide, none} × patterns {H, E, capH, halfH} (definitions in
    `probes/ss_study.py`: `peptide(n, disulfide)`, `ss_patterns`), e.g. a new `Case.kind = "ss"`
    with an `ss` string, ids like `L40-noss-capH`. Keep them out of the default case list or behind
    `--filter` so existing runs do not change.
  - Scenarios `SS-legacy` (`{"embedding": {"ss_method": "legacy"}}`) and `SS-ideal`
    (`{"embedding": {"ss_method": "ideal_segments"}}`) for that kind.
  - `run_child`: for SS cases call `generate_conformer(..., constraints=[case.ss], report=report)`
    and store `result["ss_quality"] = report.get("ss_quality")` (the metric code of step 4,
    `app/lib/embedding/ss_quality.py`); add the SS columns to the summary/markdown (helix
    `fraction_ok`, φ/ψ MAE, clashes, stereo_inverted, wall time).
  - Full run: 2 seeds, 1800 s wall cap, legacy and ideal in the **same sweep** (same `--jobs`);
    results JSON + markdown in `docs/dev/work/ss-constraints/bench/`. Host has 32 cores (`nproc`); the
    legacy L40 no-disulfide runs hit the 1800 s cap (study F1), so expect a multi-hour wall: run in the
    background and record the command.
  - §5 verdict in `plan.md` §5 (or a `bench/README.md` linked from it): each of the 4 criteria
    pass/fail with numbers.
- Out of scope: changing the default (step 6), frontend (step 7), long isolated strand (F7, Q4).
- Done when: the run is complete, results committed, verdict written; full suite 610 (+ any new
  benchmark tests), only the 2 known failures.

## Handoff from the last session

- Done: step 4, `d4fea94`.
  - `app/lib/embedding/ss_quality.py`: `ss_quality(mol, backbone_by_chain, segments, *, method,
    dropped=(), conf_id=-1, reference_stereo=None)` → `{method, conf_id, segments, dropped,
    helix_hbonds: {n, ok, fraction_ok, mean}, phi_psi: {n, mae, max}, heavy_clashes, stereo_inverted}`;
    helpers `phi_psi_errors`, `helix_hbond_distances`, `heavy_clashes`. φ/ψ targets are
    `ss_segments.residue_targets` (made public), so Pro φ = −65° counts for both methods.
  - `generate_conformer(..., report=None)`: after a successful embedding with constraints,
    `_log_ss_quality` adds one `{"type": "ss_quality", ...}` log entry and `report["ss_quality"]`
    (first conformer; never raises). `ideal_segments` is measured on its kept segments (dropped
    listed); `legacy` on every `find_segments` run (≥ 2 residues, split at rings).
  - `generate_conformer_task` passes `report` and stores `result_ref["ss_quality"]`.
  - Tests: `tests/test_ss_quality.py` (4), 4 more in `tests/test_ss_ideal_service.py`, 1 in
    `tests/test_conformer_job_logs.py`.
- Half-done / uncommitted: none.
- Exact next action: on `improvement/ss-ideal-segments`, do step 5.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |
| 2 Feasibility and bounds | `e025332` | done 2026-12-01: 595 tests, 2 known failures |
| 3 Opt-in `ideal_segments` | `5fa26f7` | done 2026-12-01: 601 tests, 2 known failures |
| 4 SS quality report | `d4fea94` | done 2026-12-01: 610 tests, 2 known failures |

## Repository and branches

- Work branch: `improvement/ss-ideal-segments` (created 2026-12-01), branched from `6b1410e` on
  `improvement/conformer-generation-for-longer-peptides` (not merged into `main` yet). Mirror branch
  per step: optional, `improvement/ss-step<n>-<slug>`.
- Step 7: pp-editor (`/home/nche/projects/pp-editor/frontend`), branch to create from
  `improvement/conformer-generation-for-longer-peptides` there.
- Pushed: no.

## Environment and commands

- Interpreter: `/home/nche/.virtualenvs/pypept-api/bin/python`.
- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 4: **610 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Study probes: `docs/dev/work/ss-constraints/probes/` (commands in study §7). They need the monomer DB
  (Mongo) for BILN peptides.
- Benchmark (step 5): `scripts/bench_embedding.py`; run legacy and new scenarios in the same sweep
  (host load changes times by ±30%).

## Deviations from the plan

- Step 1: D-proline gets φ = +65° (the plan only states −65° for Pro; mirrored as for every D target).
- Step 1: `SSSegment` / `DroppedSegment` have a `label` property (`H12-20`, 1-based) and
  `SSSegment.length`; residues with unknown chirality use L targets (`get_phi_psi` would return coil).
- Step 1: `find_segments` keeps the prototype's ring split on the CA–C bond only; `ring` drop reasons
  come from step 2 smoothing (`conflict`), so step 1 never emits `ring`.
- Step 2: segments are added to the bounds incrementally (unsmoothed accumulator, one smoothing per
  segment) instead of re-applying all kept segments each time as in the prototype; same result.
- Step 2: `make_mirror_fix` added (the plan's `mirror_fix(mol, conf_id, reference)` does not have the
  `AcceptCheck` signature); `mirror_fix` takes an optional `embed_log` for the reflection notice.
- Step 2: a strand (not a helix) inside a C-x3-C disulfide loop is the conflict test case; a helix
  becomes infeasible from C-x4-C (probe, 2026-12-01).
- Step 3: the dropped-segment notice uses `ss` for the SS code, not `code` as in plan §2.3
  (`EmbedLog.notice(code, **details)` already takes `code`). Step 7 (frontend) must read `ss`.
- Step 3: extra notices `ss_segments` (summary) and `ss_no_segment_kept` (named in plan §2.3 point 4
  only as "a notice").
- Step 3: the bounds use the method's `useMacrocycle14config` (as mode B does), not the default.
- Step 4: metrics in a new module `ss_quality.py` (plan left the place open); the task report is an
  optional `report` dict on `generate_conformer`, as for the template service. φ/ψ counts only angles
  whose four atoms lie inside one segment, so `legacy` is measured per `find_segments` run (split at
  rings), not on the whole SS string.

## Gotchas

- Distance bounds cannot tell a structure from its mirror image (study F5): keep CB anchors and the
  stereo check; never trust a bounds-only result without the CIP comparison.
- After protonation the molecule has **no** conformer; without protonation it keeps a flat 2D one
  (fixed for `legacy` in `98c4db4`). The new path must not read any input conformer.
- `EmbedLog` entries: filter `log.entries` by `type == "embed_call"` / `"notice"` (no `.calls`).
- `.gitignore` has a generic `lib/` rule that matches `app/lib/`: `git add app/lib/...` fails for
  **every** file there, tracked or not, and aborts the whole add. Use `git add -f` (or `git commit -a`
  for tracked files), then check that `git log -1` moved.
- Notice details cannot use the key `code` (`EmbedLog.notice(code, **details)` → TypeError).
- Service tests need the live monomer DB (`pepedit` in Mongo); it is available in this environment
  (the stereo-consistency tests use it too).
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
