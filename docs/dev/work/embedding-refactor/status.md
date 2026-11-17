# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-17 (after PR 11)

## Next step

**PR 12: rebuild plan and pre-flight in the mapping summary (frontend, pp-editor)** (plan §11 row 12).
Same pp-editor branch (`improvement/conformer-generation-for-longer-peptides`, head `99eb845`).

Read in the plan:

- §9 *Frontend changes* item 6 (`TemplateMappingSummary`, `TemplateSequence`);
- §8 *API changes*, row `POST …/template_mapping_report` (accepts `embedding_options`; response gains
  `rebuild_plan` and `preflight`);
- §4.2 *Residue classification* (actions keep / rebuild_sidechain / rebuild_full / unmapped and their
  reasons) and §5 *Pre-flight conflict check*.

Deliverables (in `/home/nche/projects/pp-editor/frontend`):

1. `useTemplateMappingReport` sends the template part of the saved embedding options (at least
   `template.template_mode`, built like the Generate 3D payload: `buildEmbeddingOptionsPayload(schema,
   settings, TEMPLATE_ENDPOINT)`) so the plan matches the mode the job will use; today it sends none.
2. `TemplateSequence`: per-residue action from `rebuild_plan.residues[]` (`action`, `reasons`,
   `details`, `slot_status`) as a colour/marker, reasons in the tooltip.
3. `TemplateMappingSummary`: plan line (mode, route reasons, counts, fragments, blocking errors) and
   `preflight.conflicts` (`label_i`, `label_j`, `distance`, `lower`, `upper`, `violation`, `kind`) and
   `cis_bonds` as warnings next to the existing issues.
4. Vitest from a mapping report recorded from the local API (fixture in `frontend/test/fixtures/`, as in
   PRs 10–11; template `218b5179-…` chain P, BILN `S-V-S-E-I-Q-L-M-H-meN-L-G-dK-H`, see Handoff).

Out of scope: any API change; making `local_rebuild` the default (PR 13).

Done when: new tests pass and `npm test` shows only the 4 known failures; new files lint clean;
the summary shows a real report from the local API.

## Handoff from the last session

- Done: PR 11 in pp-editor, commit `99eb845` on `improvement/conformer-generation-for-longer-peptides`,
  mirrored to `improvement/embedding-pr11-log-dialog`. API repo untouched apart from these docs.
  - `src/utils/conformerJobsApi.js`: `getConformerJobEmbedLog({jobId, sinceSeq})`,
    `getConformerJobEmbedLogUrl({jobId, sinceSeq, download})`.
  - `src/utils/embedLog.js`: pure helpers (`mergeEmbedLog` by `seq`, `summarizeEmbedCalls`,
    `groupEmbedCalls` iteration → fragment, `causeGlossary`, `capNotices`, `readLiveEmbedding`,
    `formatLiveEmbedding`/`formatLiveCounts`, labels).
  - `src/hooks/useEmbedLog.js`: full fetch, then `since_seq` every 1 s while `live`, one final fetch when
    `live` turns off; `initialDelayMs` option.
  - `useConformerJob` returns `liveEmbedding`, `embedLog`, `embedLogCounts` (passed through
    `useGenerate3D`).
  - `src/components/output/EmbeddingLog/`: `EmbeddingLogDialog` (container: own fetch or the caller's
    live log, glossary from `useEmbeddingOptionsSchema`, Download JSON), `EmbeddingLogView`,
    `CauseChips`.
  - Entry points: Log icon per `ConformerJobsPanel` row (action column 100 → 128 px); "Log" button +
    live counts line in the 3D canvas progress overlay; "Embedding log" button in the 3D side Log panel.
  - Tests: 24 new (`embedLog.test.js` 7, `conformerJobsApi.test.js` +2, `useEmbedLog.test.jsx` 7,
    `EmbeddingLogDialog.test.jsx` 8). Fixtures `test/fixtures/embedLogLocalRebuild.json` (meN variant,
    stereo hint) and `embedLogNoTemplateTimeouts.json` (30-mer, `timeout_s` 3, 16 timed-out calls,
    canceled). Full suite: 95 passed, 4 failed (known, same assertions as before), 1 skipped.
- Live check (API :5000 and Vite :5174 were running; left running): finished local-rebuild job opened
  from the jobs row (all sections, download returns the attachment); a running no-template job resumed in
  the editor showed live counts in the overlay, `since_seq` polls about 1/s, the live dialog appended
  rows, and polling stopped once the job ended.
- Left behind: in the integrated browser's session `13342457…`, the data notice was accepted and two jobs
  exist (local rebuild `adfbf8e3…`, canceled no-template `ddc993b0…`, now its current job). Jobs of session
  `pr11-fixture-session` in Mongo (fixtures source) expire through the TTL.
- Half-done / uncommitted: none.
- Exact next action: start PR 12 by recording a `template_mapping_report` response (with
  `embedding_options.template.template_mode = "local_rebuild"`) from the local API as a fixture.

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
| 12 — rebuild plan in mapping summary (pp-editor) | — | **next** |
| 13 — "after" benchmark, `local_rebuild` default | — | |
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
