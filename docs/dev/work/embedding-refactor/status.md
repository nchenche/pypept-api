# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-19 (after PR 12)

## Next step

**PR 13: "after" benchmark and `local_rebuild` as the template default (API)** (plan §11 row 13).
Back in this repo, branch `improvement/conformer-generation-for-longer-peptides` (head after these docs).

Read in the plan:

- §13 *Benchmark plan* (runs table "After", metrics, acceptance targets Q14);
- §15 *Open questions* and Q21 (idea: default mode by peptide length, B below N residues and A above,
  with an automatic switch exposed as a UI setting);
- §16 *Deviations*: the `ENDPOINT_MODES` item (Q19, `template_job_mode`), and §9 *As delivered (PR 10)*
  (the frontend follows `endpoint_modes` without a change).

Deliverables:

1. Before coding, ask the user (AskUserQuestion, record as Q26): plain `local_rebuild` default, or the
   length-based automatic choice from Q21 (and N).
2. `scripts/bench_embedding.py`: add a way to send `embedding_options` per run (today only
   `--embed-params`), then run the §13 "After" scenarios (mode C, B coordMap, B bounds_tolerance,
   A with k = 1, 2, 3 and each anchor set, presets). Write `bench/after-pr13-<date>.{json,md}` and
   `bench/comparison-pr13.md` against `baseline-2026-11-13` and `after-pr6-2026-11-13`; check Q14.
3. Make the template default follow the decision: `embedding_options_service.ENDPOINT_MODES` and
   `template_job_mode` (mode A without an explicit `template_mode`), with tests; the explicit-only rule
   for `fallback_to_local_rebuild` (Q21) stays unless the user says otherwise.
4. Update `docs/architecture-and-lifecycle.md` and README (template modes, defaults).
5. Check pp-editor without code change: the options dialog shows the new default, and the mapping
   summary plan (PR 12) reports mode A for a default user.

Out of scope: `conformer.py` cleanup (PR 14); frontend changes unless the length-based switch needs a
UI setting (then ask whether it belongs in PR 13 or a follow-up).

Done when: comparison committed with the acceptance targets checked; the full API suite shows only the
2 known failures; the default change is documented.

## Handoff from the last session

- Done: PR 12 in pp-editor, commit `5586807` on `improvement/conformer-generation-for-longer-peptides`,
  mirrored to `improvement/embedding-pr12-mapping-plan`. API repo untouched apart from these docs.
  - `src/utils/embeddingOptions.js`: `buildMappingReportOptions(schema, settings)` (template payload with
    `template.template_mode` always explicit).
  - `src/hooks/useTemplateMappingReport.js`: `embeddingOptions` param, part of the request signature.
    `PeptideEditorMain` passes it and waits for the schema only when none is cached.
  - `src/utils/rebuildPlan.js`: pure helpers (`planResiduesByIndex`, `residueActionText`,
    `planSummary`, `preflightSummary`, labels for actions, reasons and route reasons).
  - `TemplateSequence`: marker bar per cell (mode A only, Q25), action in the cell tooltip; PropTypes
    added (file lint 106 → 51 problems with `PeptideEditorMain` and `embeddingOptions`).
  - `TemplateMappingSummary`: "3D generation plan" and "Pre-flight" sections in the popover (Q24); the OK
    marker opens the plan.
  - Tests: 14 new (`rebuildPlan.test.js` 5, `embeddingOptions.test.js` +3, `useTemplateMappingReport`
    +1, `TemplateMappingSummary.test.jsx` +5). Fixtures `test/fixtures/mappingReportLocalRebuild.json`
    and `mappingReportGlobalRestrained.json`. Full suite: 109 passed, 4 failed (known, lines
    140/254/325/372), 1 skipped. `npm run lint`: 1386 problems (was 1450).
- Live check (API :5000 and Vite :5174 running, left running): headless Chrome driven over CDP
  (script in the session scratchpad, not kept): restore of template `218b5179` chain P with the meN/dK
  BILN through the `pp-conformer-job-resume` event. With saved `template_mode=local_rebuild` the request
  carried it, 3 markers (meN10, dK13 full; H14 side chain), popover plan "local rebuild (A) … Fragment
  F1: M8–H14" and pre-flight; with no saved settings the request carried `global_restrained`, no
  markers, badge 2 (chirality + geometry conflict).
- Left behind: session `pr12-live-check` (browser profile in the scratchpad only).
- Half-done / uncommitted: none.
- Exact next action: ask the user the PR 13 default question (Q26), then add `embedding_options` to the
  benchmark CLI.

## Progress

| PR | Commits (branch `improvement/conformer-generation-for-longer-peptides`) | Result |
|---|---|---|
| Plan | `498d2bf` | approved (rounds 1–3) |
| 1 — capabilities + pin | `188a021` | done (10 tests) |
| 1b — `pypept-db` RDKit floor | not started (separate repo `/home/nche/projects/pypept-db`) | verified safe (Q15) |
| 2 — benchmark harness + baseline | `1d66270`, `6704d87`; results `88db06d` | done; [`bench/baseline-2026-11-13.md`](bench/baseline-2026-11-13.md) |
| 2b — centre template coordMap | `a666be8` (mirror `improvement/embedding-pr2b-center-coordmap`) | done; 8FLQ 0/2 → 4/4 successes |
| 3 — options + factory + legacy adapter | `9583229` (mirror `improvement/embedding-pr3-options`) | done (42 tests); full suite 369, only the 2 known failures |
| 4 — failure tracking + log storage | `4b3e258`, `0764f71` (Q16) (mirror `improvement/embedding-pr4-failure-tracking`) | done (29 tests); service output bit-identical to PR 3 |
| 5 — options and log endpoints | `2982ae0` (mirror `improvement/embedding-pr5-api`) | done (21 tests); README and architecture doc updated |
| 6 — mode B + size-aware timeouts | `2cea8ac`, `ff1341b`, `1cb2d73`, `21d7b9b`, `0755cfa` (mirror `improvement/embedding-pr6-mode-b`) | done (27 tests); [`bench/comparison-pr6.md`](bench/comparison-pr6.md) |
| 7 — template model + rebuild plan | `a13c39e` (mirror `improvement/embedding-pr7-rebuild-plan`) | done (53 tests); report only, no embedding change |
| 7b — chemistry-based residue identity (Q17) | `3d4fa49` (mirror `improvement/embedding-pr7b-chemistry-identity`) | done (+18 tests); report only |
| 8 — fragments + grafting (mode A opt-in) | `b88a677` (mirror `improvement/embedding-pr8-local-rebuild`) | done (+28 tests); opt-in, Q18–Q20 |
| 9 — minimisation + validation, A↔B fallbacks | `73fda35` (mirror `improvement/embedding-pr9-minimize-validate`) | done (+26 tests); Q21, Q22; 8FLQ mode A 0 clashes |
| 10 — options dialog (pp-editor) | pp-editor `fff099c` (mirror `improvement/embedding-pr10-options-dialog`) | done (+27 frontend tests); live round-trip checked |
| 11 — log dialog (pp-editor) | pp-editor `99eb845` (mirror `improvement/embedding-pr11-log-dialog`) | done (+24 frontend tests); live check on running and finished jobs |
| 12 — rebuild plan in mapping summary (pp-editor) | pp-editor `5586807` (mirror `improvement/embedding-pr12-mapping-plan`) | done (+14 frontend tests); Q24, Q25; live check modes A and B |
| 13 — "after" benchmark, `local_rebuild` default | — | **next** |
| 14 — cleanup of `conformer.py` | — | |

Benchmark after PR 6: summary and per-case tables in [`bench/comparison-pr6.md`](bench/comparison-pr6.md)
(40-mers no template 0/12 → 12/12; 8FLQ template 0/12 → 12/12; synthetic 40-mer templates 1/18 → 9/18).

## Repository and branches

- Work branch: `improvement/conformer-generation-for-longer-peptides`. All PRs are committed on it in
  order.
- After each PR, mirror the head to `improvement/embedding-pr<N>-<slug>`:
  `git branch -f improvement/embedding-pr7-rebuild-plan HEAD`.
- Nothing is pushed. Do not push without asking.
- Frontend (PRs 10–12):
  - Root project: `/home/nche/projects/pp-editor` (the git root).
  - Frontend work: `/home/nche/projects/pp-editor/frontend` (React 18, Vite, MUI 6, react-hook-form,
    progress by Mongo polling; `npm test`, `npm run lint`).
  - Both folders have a `.github/copilot-instructions.md` that points back to this workstream.
  - pp-editor branch: `improvement/conformer-generation-for-longer-peptides` (= `development` `a0201dd` +
    docs `d3b1195`; the user chose to keep committing on it for PRs 10–12, Q23). Mirror each PR head to
    `improvement/embedding-pr<N>-<slug>` there too. Nothing pushed.
- Related unmerged branches: see the plan, *Related unmerged branches*.

## Environment and commands

- Interpreter: `/home/nche/.virtualenvs/pypept-api/bin/python` (Python 3.10.12, RDKit 2025.09.1).
- Tests:
  `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`.
  - The output is noisy with Mongo logs, so read the counts from the junit XML.
  - Expected after PR 9: **566 tests**, of which only these 2 fail (they failed before this work):
    `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
    `::test_stereo_apply_threonine_two_centers`.
- Local Mongo at `localhost:27017`, db `pepedit`, holding the monomer library. `tests/test_template_mode_b.py`
  needs it. Monomer symbols include `dA`…, `meA`…, `Nle`, `Aib`.
- Mongo fake for unit tests: the `fake_db` fixture in `tests/conftest.py`.
- Frontend (`/home/nche/projects/pp-editor/frontend`): `npx vitest run` (or `npm test`);
  `npx eslint --max-warnings 0 <files>` for the files you touch.
  - `npm test` after PR 11: 95 passed, 1 skipped; only `src/hooks/tests/useConformerJob.test.jsx` fails (4 tests:
    "polls and exposes progress updates", "treats cancel_requested=true…", "restores last successful
    job…", "treats backend job failure…"); they failed before this work.
  - `npm run lint` is red repo-wide (1450 problems after PRs 10 and 11, 1453 before): the "lint passes" target
    means no new problems; new files must be clean.
  - Live check: API `python wsgi.py` on :5000 and Vite on :5174 (proxy `/api` → :5000) were already
    running; do not stop them.
- Benchmark: `scripts/bench_embedding.py {list,run,report,compare}`.
  - Results are written to `docs/dev/work/embedding-refactor/bench/`.
  - Cache at `~/.cache/pepedit-bench`: templates (40-mer self-templates already built) and runs.
  - `--embed-params` defaults to null. The baseline used `{"use_random_coords": true, "timeout": 50}`.

## Deviations from the plan

Backend PRs 3–9: plan §16 *Deviations recorded during implementation*. Still relevant:

- PR 10 (frontend): explicit-only switches handled as client defaults, settings stored as a diff from
  the preset, payload filtered by the endpoint's modes; details in plan §9 *As delivered (PR 10)*.
- PR 11 (frontend): the log is polled by `useConformerJob` only once the job is `running` (first fetch
  after one interval) plus a final fetch; the dialog uses that polled log only while the job is live and
  otherwise fetches a fresh one. The plan's `crosslink` / `cap_fallback` entries (§7.2) are not emitted
  by the API; caps come from `fragment_result.caps` and the rebuild plan's `synthetic_caps`, and the
  crosslink notices render only if such entries appear. Details in plan §9 *As delivered (PR 11)*.
- PR 12 (frontend): the mapping report always sends `template.template_mode` (the report resolves its
  plan as `local_rebuild`, so omitting it would describe mode A under a mode B job). Plan errors are
  shown in the summary but not added to the Generate 3D blocking dialog. Details in plan §9 *As
  delivered (PR 12)*. PR 13: when the default becomes mode A, `clientDefaults` follows `endpoint_modes`,
  so the report request follows too.
- `embedding_options_service.ENDPOINT_MODES` maps the template endpoint to `global_restrained` until
  PR 13; mode A runs only on an explicit `template.template_mode="local_rebuild"` (Q19,
  `template_job_mode`).

## Gotchas

- `.gitignore` has a `lib/` rule, so new files under `app/lib/` need `git add -f`. A `git add` that
  lists tracked `app/lib/` paths without `-f` aborts the whole add. The ripgrep-based search tool also
  skips `app/lib/`: use shell `grep -rn` there. `app/lib/conformer_test.py` is untracked (local
  prototype): changes to it are not recoverable from git.
- RDKit's BFGS keeps a dense inverse Hessian: one iteration on ~580 atoms (8FLQ with H) costs
  ~30 ms whatever the number of fixed points. Fixed atoms do not shrink the problem; only a smaller
  molecule does (hence the cut-out context for scoring).
- Kept atoms move up to `restraint_tolerance` (flat bottom) in the final minimisation: end-to-end
  checks of kept coordinates must allow tolerance + ε, or disable minimisation
  (`minimization.enabled=false`) to check exact template coordinates.
- `EmbedParameters` cannot be deep-copied. `build_embed_params` is the **only** place that creates one;
  a test enforces this.
- `build_embed_params` raises if `timeout_s` is None and no explicit `timeout_s=` is given. Use
  `effective_timeout_s(emb, n_atoms)`.
- `GetFailureCounts()` resets on every call. An impossible coordMap returns -1 with zero counts; this is
  recorded as `BOUNDS_INCONSISTENT`.
- `GetMoleculeBoundsMatrix` always forces trans amides; it has no `forceTransAmides` argument.
- `schedule.py` keeps the legacy random-draw order. Per attempt it draws one `random.sample` per map,
  then one `random.randrange` for the seed. Do not reorder these draws.
- `embedFragmentsSeparately = not(n_fragments > 1)` is a preserved quirk.
- Template coordinates can sit far from the origin (8FLQ: about 190 Å). Always centre them
  (`center_coord_maps`) and realign the result.
- Progress events keep the legacy `mode` key (`coordmap`/`no_coordmap`). The new pipeline mode is in
  `pipeline_mode`.
- Result file names from the benchmark use the host date when the run ends.
- Running `cat >>` in bash in parallel with the edit tool once corrupted a file. Check the file after
  mixed edits.
- Library residue names are not CCD codes: `meA`→`MBI` (its N-methyl carbon is named `CG`), `dA`→`DA0`,
  `dF`→`DBL` (CCD: `DPN`), `Nle`→`NLF`. Many are valid CCD codes of *other* compounds. Never compare
  residue or atom names to decide chemistry (Q17).
- `other`-type monomers (statine, Abz, dehydro residues…) use generic atom names (`C1`…) and have no
  `CA`. The template slot model (`structures._chains_from_pdb`) skips such template residues, so a
  designed monomer there is always rebuilt. `tests/test_rebuild_plan.py::_all_slots` builds slots by
  hand to test the keep path.
- Some caps (`_Me`, `NHEt`) and `NMe24Abz` raise `StopIteration` in pypeptdb `Sequence` when placed where
  their R-groups do not fit. This is a BILN error raised before our code runs, not a plan bug.
- Designed PDB residue numbers are global across chains: chain 2 continues the numbering. The global
  residue index used by the plan = monomer index = residue number − 1.
- In test PDBs, splice altloc lines in place. Appended at the end, gemmi reads them as a second
  residue, and `_residue_index` keeps the first one.
- The architecture doc says jobs expire after 7 days, but `CONFORMER_JOBS_TTL_DAYS` defaults to 30. This
  mismatch predates the refactor and is left alone.
- RDKit holds coordMap atoms exactly only with `useRandomCoords=True` (mode A default): anchor RMSD
  0.000. With the eigenvector start some conformers end ~1 Å off, with or without template bounds.
- The library's Trp names `CD1`/`CD2` the other way round from the CCD (library `CD2` is bonded to
  `NE1`). Graph matching places the atoms right, but name-based metrics (bench `kept_heavy_rmsd`) report
  ~0.19 Å on 8FLQ from Trp23 alone.
- `get_molecule` returns a heavy-only mol; `protonate_romol_for_ph` keeps its heavy order, and
  `AddHs` appends Hs, so the job molecule's first N atoms are the rebuild plan's indices (verified on
  8FLQ native/mut3 and a disulfide peptide). `heavy_atom_frame` raises if this ever breaks.
- Frontend (PR 10):
  - Flask `jsonify` sorts JSON keys, so the live schema's fields arrive alphabetically.
    `schemaSections` re-orders them by `FIELD_LABELS` (declaration order); add new option fields there.
  - `prop-types` is not in `package.json` (it comes in through MUI) but existing components import it;
    new components declare PropTypes to satisfy `react/prop-types`. Helpers must live outside component
    files (`react-refresh/only-export-components` warnings count with `--max-warnings 0`).
  - jsdom: `getByRole(..., {name})` and `getByLabelText` are very slow on the options dialog (~0.7 s per
    query before `unmountOnExit`); the dialog tests select inputs by id (`emb-opt-<section>-<field>`,
    non-alphanumerics → `-`).
  - The integrated browser's Playwright has no `page.request` (Storage.getCookies missing): call the API
    with `page.evaluate(fetch)`.
  - Vitest fetch mocks in `useConformerJob.test.jsx` are sequenced (`mockResolvedValueOnce`): any extra
    request made by the hook steals a response. Route new mocks by URL instead (see
    `useEmbedLog.test.jsx` `makeServer`). Check that the 4 known failures keep their assertion lines
    (140, 254, 325, 372).
  - The cancel endpoint sets the job `canceled` at once, but the worker writes the log summary only when
    the running RDKit call returns (up to its timeout). On success/failure the task flushes the log
    before updating the state. The dialog shows an info line and Reload for this case.
  - ESLint 8 needs `--ext .js,.jsx` to lint a folder.
  - The integrated browser's Playwright snippet has no `URL` global outside `page.evaluate`; split strings.
  - A user value equal to the preset baseline is not sent. Only `embedding.timeout_scale` can hit this:
    presets set it per mode (`embedding_by_mode`), so an explicit 1.0 under `fast` is dropped and the
    server uses 0.5 in mode B.
- Frontend (PR 12):
  - The report's `rebuild_plan` / `preflight` are whole-peptide keys, not per chain; plan residue
    `index` is the designed index in the chain (= cell index), template slot = index − offset.
  - The API always builds the plan with options resolved as `local_rebuild`; `requested_mode` comes from
    `template.template_mode` in the request.
  - `embedding_options.embedding.force_trans_amides` must be a string enum (`"auto"`, `"true"`, `"false"`); a JSON
    boolean gives a 400.
  - Live check without the integrated browser: `/usr/bin/google-chrome --headless=new
    --remote-debugging-port=…` driven by a Node 22 script (global `WebSocket`, CDP). The data notice
    appears a few seconds after load and makes the rest `aria-hidden`: click "Accept" before
    interacting. Restore a mapping by dispatching `pp-conformer-job-resume` with `{biln, templateId,
    scaffoldMappings: [{enabled, chainId, start, end, offset, manualMasks}]}` after the notice, or the
    auto-mapping may pick another chain. MUI hover tooltips did not open in headless Chrome; test them
    in jsdom (`fireEvent.mouseOver` + `findByText`).
