# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (step 3 done; step 4 next)

## Next step

**Step 4: SS quality report** (plan §3 row 4; design in plan §2.3 point 5; metric definitions in
[`probes/ss_metrics.py`](probes/ss_metrics.py) and study §4).

- Goal: every no-template job with SS constraints (both `ss_method` values) logs how well the result
  matches the requested SS, with the same metric code the benchmark (step 5) will use.
- Deliverables:
  - A metrics function (e.g. `ss_quality(mol, backbone_by_chain, constraints, kept=None)` in
    `app/lib/embedding/ss_segments.py` or a new `ss_quality.py`), ported from `probes/ss_metrics.py`:
    helix i→i+4 O···N (n, mean, fraction in 2.7–3.3 Å), φ/ψ MAE/max on H/E residues (Pro and
    residues without neighbours skipped; on kept segments when `kept` is given), heavy-atom clashes
    (> 3 bonds apart, < 2.5 Å), inverted stereocentres (`stereo_mismatches`), segments kept/dropped.
  - `generate_conformer`: after a successful embedding (before `RemoveHs`), add
    `embed_log.add({"type": "ss_quality", ...})` for both methods (legacy: no kept/dropped).
    Look at how mode A logs `{"type": "validation", ...}` (`modes/local_rebuild.py` ~line 443) and
    how `app/tasks/conformer_tasks.py` ~line 257 copies `report["validation"]` into the task result;
    the no-template task (~line 82–124) has no `report`: decide whether to expose `ss_quality` in the
    task result there too (plan says "and task report").
  - Tests: unit tests of the metrics on the ideal builder output (helix fraction 1.0, MAE 0); service
    test that both methods log one `ss_quality` entry (extend `tests/test_ss_ideal_service.py`).
- Out of scope: benchmark scenarios (step 5), default switch (step 6), frontend (step 7).
- Done when: new tests pass; full suite 601 + new tests, only the 2 known failures.

## Handoff from the last session

- Done: step 3, `5fa26f7`.
  - Options `embedding.ss_method` (`legacy` default | `ideal_segments`, `SS_METHODS` in
    `options.py`) and advanced `embedding.ss_bounds_tolerance` (0.25 Å, 0.05–2.0), modes `no_template`.
    The schema picks them up automatically; existing schema tests unchanged.
  - `generate_conformer`: new helper `_ideal_ss_setup` (just above it) returns
    `(coord_map, bounds_mat, accept)`; the embedding call now goes through a `runtime` dict
    (`_embedding_runtime(..., bounds_mat=ss_bounds_mat)` + `accept`). The legacy block is untouched
    (`elif constraints:`).
  - Notices: `ss_segment_dropped` `{chain, ss, residues: "H2-6", reason}`, `ss_segments`
    `{method, tolerance, kept: [{chain, residues}], dropped, coord_map: {chain, residues, anchors}}`,
    `ss_no_segment_kept` `{dropped}`; plus `ss_conformer_reflected` / `attempt_rejected` from step 2.
  - Probe (seed 1, one run each, same host): L10 H 2.1 s vs legacy 5.6 s, L10 E 1.6 vs 4.5,
    L10 disulfide capH 2.6 vs 3.3 (in-loop `H2-6` dropped as conflict), L16 H 8.9 vs 13.9; φ/ψ exact
    on held segments, 0 inverted stereocentres. Script:
    `/tmp/claude-1000/.../scratchpad/probe3.py` (not kept; easy to redo from the service test).
  - `tests/test_ss_ideal_service.py` (6 tests, live `pepedit` monomer DB like the stereo-consistency tests).
- Half-done / uncommitted: none.
- Exact next action: on `improvement/ss-ideal-segments`, do step 4.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |
| 2 Feasibility and bounds | `e025332` | done 2026-12-01: 595 tests, 2 known failures |
| 3 Opt-in `ideal_segments` | `5fa26f7` | done 2026-12-01: 601 tests, 2 known failures |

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
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 3: **601 tests, 2 failures**,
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
