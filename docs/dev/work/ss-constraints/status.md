# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `done` · Last updated: 2026-12-02 (closed after step 7; toolbar SS button added after closing)

## Next step

None: all plan steps are done. Follow-ups, each for a new workstream or a one-off session:

- **Integration**: neither branch is pushed or merged. pypept-api `improvement/ss-ideal-segments`
  (on top of `improvement/conformer-generation-for-longer-peptides`, itself not merged into `main`);
  pp-editor `improvement/ss-ideal-segments` (`5152d15`, `07c3e30`, on top of
  `improvement/conformer-generation-for-longer-peptides`). Merge both together: the backend now
  defaults to `ideal_segments`, and the frontend labels assume the new notices.
- **Long isolated strand** (OP#445) (study F7, Q4): `ss-L40-noss-E` fails within 1800 s in both methods.
- **Restrained minimisation** (OP#446) after embedding (Q4), e.g. to relax kept segments into the free coil.
- **Remove `legacy`** (OP#447) (Q3) once `ideal_segments` has run in production for a while.
- **Disulfide loops** (OP#448): an in-loop helix or strand is always dropped. A partial segment (e.g. the
  longest feasible sub-run) could be held instead of none.
- pp-editor has 4 failing tests (OP#449) in `src/hooks/tests/useConformerJob.test.jsx` (polling/cancel/network
  mocks), already failing before step 7; not related to this workstream.

## Handoff from the last session

- Done: step 7 in pp-editor, `5152d15` on new branch `improvement/ss-ideal-segments` (from
  `5586807`):
  - `frontend/src/utils/embedLog.js`: labels for the 4 SS notices; `noticeText(notice)` (readable
    SS details, generic `noticeDetails` otherwise); `ssQualityChecks(entry)` with the §5 thresholds
    (helix ≥ 90% intact, φ/ψ MAE ≤ 5°; stereo inverted = fail).
  - `EmbeddingLogView.jsx`: "Secondary structure" section from the last `ss_quality` entry; notices
    use `noticeText`.
  - `embeddingOptions.js`: field labels, enum labels (`Ideal segments`, `Legacy (pregenerated
    backbone)`) and a note for `ss_method`. The dialog renders it from the schema (no-template form
    only, via `x-modes`); `buildEmbeddingOptionsPayload` sends it only to the conformer endpoint.
  - Fixtures: `test/fixtures/embedLogSSIdeal.json` (a real backend log: L10 disulfide capH, seed 1)
    and the two new fields in `embeddingOptionsSchema.json`.
  - `npm test`: 121 tests, 116 passed, 1 skipped, 4 failed (the pre-existing `useConformerJob`
    failures; baseline before step 7: 114 tests, 109 passed, same 4 failed). 7 new tests.
  - Added 2026-12-02 after closing (user request), pp-editor `07c3e30`: `useGenerate3D` exposes
    `ssQuality` (`result_ref.ss_quality`, successful jobs only); `SSQualityButton` in the 3D toolbar,
    next to the template-notes button, shows "SS: N segments dropped" or "SS: check geometry" only when
    a segment was dropped or a check is warn/fail (`ssQualityAlert` in `embedLog.js`); its tooltip lists
    them and a click opens the embedding log. `npm test`: 127 tests, 122 passed, 1 skipped, the same
    4 pre-existing `useConformerJob` failures (6 new tests). ESLint: no new problems (44 pre-existing in
    `PeptideEditorMain.jsx` / `useGenerate3D.js`).
  - Not done: no per-job SS flag in the jobs history panel (`ConformerJobsPanel.jsx`).
- Half-done / uncommitted: none.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |
| 2 Feasibility and bounds | `e025332` | done 2026-12-01: 595 tests, 2 known failures |
| 3 Opt-in `ideal_segments` | `5fa26f7` | done 2026-12-01: 601 tests, 2 known failures |
| 4 SS quality report | `d4fea94` | done 2026-12-01: 610 tests, 2 known failures |
| 5 SS benchmark | `e79ba83` (code), `ca3fab5` (results, docs) | done 2026-12-01: verdict PASS (Q8); 612 tests, 2 known failures |
| 6 Default switch | `ae71038` | done 2026-12-01: 612 tests, 2 known failures |
| 7 Frontend (pp-editor) | pp-editor `5152d15`, `07c3e30` (toolbar button, 2026-12-02) | done: `npm test` 122 passed / 4 pre-existing failures / 1 skipped |

## Repository and branches

- Work branch: `improvement/ss-ideal-segments` (created 2026-12-01), branched from `6b1410e` on
  `improvement/conformer-generation-for-longer-peptides` (not merged into `main` yet). Mirror branch
  per step: optional, `improvement/ss-step<n>-<slug>`.
- pp-editor (`/home/nche/projects/pp-editor/frontend`): branch `improvement/ss-ideal-segments`
  (created 2026-12-01 from `improvement/conformer-generation-for-longer-peptides`, `5586807`).
- Pushed: no.

## Environment and commands

- Interpreter: `/home/nche/.virtualenvs/pypept-api/bin/python`.
- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 6: **612 tests, 2 failures**,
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

- Step 7 (2026-12-02, after closing): `result_ref.ss_quality` drives a toolbar button shown only when a
  segment was dropped or a check failed, modelled on the template-notes button (not in the plan).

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
- pp-editor `npm test` baseline: 4 failures in `useConformerJob.test.jsx` unrelated to this work.
- Notice details cannot use the key `code` (`EmbedLog.notice(code, **details)` → TypeError).
- Service tests need the live monomer DB (`pepedit` in Mongo); it is available in this environment
  (the stereo-consistency tests use it too).
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
