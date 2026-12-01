# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (step 5 done, verdict PASS (Q8); step 6 next)

## Next step

**Step 6: Default switch** (plan §3 row 6; decision Q3 and **Q8**; verdict in plan §5 and
[`bench/README.md`](bench/README.md)).

- Goal: `embedding.ss_method` defaults to `ideal_segments`; `legacy` stays selectable.
- Deliverables:
  - `app/lib/embedding/options.py`: `ss_method` default `"ideal_segments"` (field default; check
    whether `MODE_EMBEDDING_DEFAULTS["no_template"]` / `LEGACY_EMBEDDING` should pin `legacy` for any
    "legacy reproduction" path — `LEGACY_EMBEDDING` documents pre-refactor values, so adding
    `"ss_method": "legacy"` there would keep the old default; do **not**, unless a test or the bench
    `legacy` scenario relies on it — the bench `SS-legacy` scenario sets it explicitly). Update the
    `help` text (default now ideal_segments).
  - Tests: `tests/test_ss_ideal_service.py::test_ss_options_defaults_and_validation` and
    `::test_legacy_is_still_the_default` (becomes "default is ideal_segments; legacy on request").
    Look for other tests that run `generate_conformer` with constraints and default options, and for
    a schema/fingerprint snapshot (`tests/test_embedding_options.py`, `tests/test_embedding_api.py`).
  - Frontend impact (for step 7): the schema default changes; the pp-editor dialog renders it.
- Out of scope: frontend (step 7); removing `legacy` (later workstream, Q3).
- Done when: tests updated and passing; full suite 612, only the 2 known failures.

## Handoff from the last session

- Done: step 5.
  - `e79ba83` (bench code): `scripts/bench_embedding.py` has 32 SS cases (`ss-L{n}-{ss|noss}-{pattern}`,
    kind `ss`, `Case.ss`), scenarios `SS-legacy` / `SS-ideal` (kind `ss` only; `custom` keeps
    no-template + template via `scenario_kinds`), `ss_quality` in each run, an SS table and the
    automatic §5 verdict (`ss_verdict`, `ss_markdown`) in the Markdown. 2 tests in
    `tests/test_bench_embedding_cases.py`.
  - Full run `bench/ss-2026-12-01.{json,md}` (128 runs, ~50 min, 16 parallel, idle host) and
    recheck `bench/ss-l10-recheck-2026-12-01.{json,md}`; summary and commands in
    [`bench/README.md`](bench/README.md).
  - Verdict: automatic check FAIL on criterion 2 only (3 cases: two L10 noise, F7); the user decided
    **PASS, switch the default** (Q8, plan §5 updated).
- Half-done / uncommitted: none.
- Exact next action: on `improvement/ss-ideal-segments`, do step 6.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |
| 2 Feasibility and bounds | `e025332` | done 2026-12-01: 595 tests, 2 known failures |
| 3 Opt-in `ideal_segments` | `5fa26f7` | done 2026-12-01: 601 tests, 2 known failures |
| 4 SS quality report | `d4fea94` | done 2026-12-01: 610 tests, 2 known failures |
| 5 SS benchmark | `e79ba83` (code), `docs(work): ss-constraints step 5 results and handoff` | done 2026-12-01: verdict PASS (Q8); 612 tests, 2 known failures |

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
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 5: **612 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Study probes: `docs/dev/work/ss-constraints/probes/` (commands in study §7). They need the monomer DB
  (Mongo) for BILN peptides.
- Benchmark: `scripts/bench_embedding.py run --filter '^ss-' --scenarios SS-legacy,SS-ideal ...`
  (full command in [`bench/README.md`](bench/README.md)); run both scenarios in the same sweep
  (host load changes times by ±30%). Do not run the test suite during a sweep.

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
- Step 5: the plan's strict criterion 2 ("≤ legacy on every case") failed on 3 cases; accepted as PASS
  by the user (Q8). The automatic verdict in the bench Markdown stays strict.
- Step 5: legacy embedded `ss-L40-noss-*` once per case (1/2) within 1800 s, whereas the study had 0/8;
  `SS-ideal` fails only `ss-L40-noss-E` (F7).

## Gotchas

- Distance bounds cannot tell a structure from its mirror image (study F5): keep CB anchors and the
  stereo check; never trust a bounds-only result without the CIP comparison.
- After protonation the molecule has **no** conformer; without protonation it keeps a flat 2D one
  (fixed for `legacy` in `98c4db4`). The new path must not read any input conformer.
- `EmbedLog` entries: filter `log.entries` by `type == "embed_call"` / `"notice"` (no `.calls`).
- `.gitignore` has a generic `lib/` rule that matches `app/lib/`: `git add app/lib/...` fails for
  **every** file there, tracked or not, and aborts the whole add. Use `git add -f` (or `git commit -a`
  for tracked files), then check that `git log -1` moved.
- In the disulfide SS cases the in-loop segment is always dropped (`conflict`) and the residue before
  the first Cys is `too_short`; `halfH` with a disulfide keeps nothing (plain embedding).
- Notice details cannot use the key `code` (`EmbedLog.notice(code, **details)` → TypeError).
- Service tests need the live monomer DB (`pepedit` in Mongo); it is available in this environment
  (the stereo-consistency tests use it too).
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
