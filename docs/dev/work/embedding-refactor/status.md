# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-17 (after PR 10)

## Next step

**PR 11: log dialog, live counts and download (frontend, pp-editor)** (plan §11 row 11). Same pp-editor
branch as PR 10 (`improvement/conformer-generation-for-longer-peptides`, head `fff099c`).

Read in the plan:

- §9 *Frontend changes* items 4, 5 and 7 (live progress, `EmbeddingLogDialog`, tests);
- §7.2 *Data model* (log entries, summary) and §7.3 *Cause glossary* (served as
  `failure_causes` in the schema payload, already cached by `useEmbeddingOptionsSchema`);
- §8 *API changes*: `GET …/conformer_jobs/<id>/embed_log` (`?since_seq=`, `?download=1`), and
  `serialize_job` (`embed_log_summary`, `embedding_options`, `progress.raw` keys).

Deliverables (in `/home/nche/projects/pp-editor/frontend`):

1. `conformerJobsApi.getConformerJobEmbedLog({jobId, sinceSeq})` and a download URL helper
   (`?download=1`; same `db_name`/`session_id` query as `getConformerJob`).
2. `useConformerJob`: read `progress.raw.pipeline_mode`, `fragment_id`, `iteration`,
   `failure_counts_last`; while a job runs, poll `embed_log?since_seq=` every second and append entries.
3. `EmbeddingLogDialog` (`maxWidth="md"`): summary card (mode, outcome, elapsed, fallbacks, hints as
   `Alert`s), table grouped by iteration → fragment (range, conformers obtained/requested, time,
   outcome, cause chips with counts and glossary tooltips), validation results, cap/crosslink
   notices, **Download JSON** button.
4. Open it from a "Log" icon on each `ConformerJobsPanel` row and from the live progress area.
5. Vitest: log rendering from a fixture log (record one from the local API, as PR 10 did for the
   schema in `frontend/test/fixtures/`), download URL, `since_seq` polling.

Done when: new tests pass and `npm test` shows only the 4 known failures; new files lint clean
(`npx eslint --max-warnings 0 <files>`); the dialog shows a real job log from the local API.

## Handoff from the last session

- Done: PR 10 in pp-editor, commit `fff099c` on `improvement/conformer-generation-for-longer-peptides`
  (user's choice), mirrored to `improvement/embedding-pr10-options-dialog`. API repo untouched apart from
  these docs.
  - `src/utils/embeddingOptions.js`: pure helpers — `clientDefaults`, `presetBaseline`,
    `settingsToValues` / `valuesToSettings`, `buildEmbeddingOptionsPayload(schema, settings, endpoint)`,
    `activeModes`, `modeDefaultHints`, `mapServerErrors`, labels.
  - `src/utils/embeddingOptionsApi.js` (schema GET with If-None-Match, validate POST);
    `src/hooks/useEmbeddingOptionsSchema.js` (memory + `sessionStorage` key
    `pp-editor:embedding-options-schema:v1`); `src/hooks/useEmbeddingOptionsSettings.js`
    (`localStorage` key `pp-editor:embedding-options:v1`).
  - `src/components/peptide-editor/EmbeddingOptions/`: `EmbeddingOptionsDialog`, `SchemaSection`,
    `SchemaField`, `AttemptScheduleField`, `fieldRules.js`. `FieldLabel` moved to
    `src/components/common/FieldLabel.jsx`.
  - Wiring: gear button + "custom" dot badge in the Generate 3D header (`PeptideEditorMain.jsx`);
    `triggerGenerate` → `generate3D(..., {embeddingOptions})` → `useConformerJob.start` →
    `startConformerJob` / template body `embedding_options`.
  - Tests: 27 new (`embeddingOptions.test.js` 13, `useEmbeddingOptionsSchema` 3, dialog 8, payload
    wiring 4 across `conformerJobsApi.test.js`, `useGenerate3D.test.jsx`,
    `useConformerJobEmbeddingOptions.test.jsx`). Full suite: 71 passed, 4 failed (known, below).
- Live check (API + Vite dev server already running on :5000 / :5174): the dialog renders from the live
  schema; Save → validate (200, source `user`) → stored → badge; a real no-template job sent
  `{"embedding":{"timeout_s":120}}` and the job's `embedding_options` reported `timeout_s` 120, source
  `user`. Test state was removed from the browser afterwards; two small test jobs (A-G-A, A-G-A-G) remain
  in that browser session's job list.
- Not checked live: the template path (needs a mapped template). Covered by unit tests only.
- Half-done / uncommitted: none.
- Exact next action: start PR 11 with the `embed_log` API helper and a fixture log recorded from the
  local API.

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
| 11 — log dialog (pp-editor) | — | **next** |
| 12 — rebuild plan in mapping summary (pp-editor) | — | |
| 13 — "after" benchmark, `local_rebuild` default | — | |
| 14 — cleanup of `conformer.py` | — | |

### Benchmark after PR 6

See the [comparison](bench/comparison-pr6.md). Successes are counted over 3 seeds per case, on the same
machine and parallel load as the baseline.

| Case group | Baseline | After PR 6 |
|---|---|---|
| 40-mers, no template (size-aware timeout, Q16) | 0/12 | **12/12**, median 314–465 s |
| 8FLQ chain P, template (centring + mode B) | 0/12 | **12/12**, median 79–106 s |
| 8FLQ chain P, no template | 12/12, median 108–1291 s | 12/12, median 57–83 s |
| 30-mers, no template | 12/12 | 12/12, mixed timing |
| Synthetic 30-mer templates | 18/18 | 17/18 |
| Synthetic 40-mer templates (20-residue disulfide loop) | 1/18 | 9/18 |

Every successful template result has 0 stereo mismatches. The remaining failures are the synthetic 40-mer
templates:

- **Native templates:** no attempt finishes within the ~134 s per-call timeout.
- **Edited templates:** every embedded structure has a wrong stereocentre and is rejected.

Mode A (PRs 7–9) targets these cases.

Baseline highlights: [`bench/baseline-2026-11-13.md`](bench/baseline-2026-11-13.md). Two of them matter
for mode A:

- Unchanged residues end up with side chains 0.9–2.7 Å from the template, because only the backbone is
  restrained.
- Building a self-template for a 40-mer takes up to 22 min. These templates are cached.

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
    docs `d3b1195`; the user chose to keep committing on it for PRs 10–12). Mirror each PR head to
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
  - `npm test` before and after PR 10: only `src/hooks/tests/useConformerJob.test.jsx` fails (4 tests:
    "polls and exposes progress updates", "treats cancel_requested=true…", "restores last successful
    job…", "treats backend job failure…"); they failed before this work.
  - `npm run lint` is red repo-wide (1450 problems after PR 10, 1453 before): the "lint passes" target
    means no new problems; new files must be clean.
  - Live check: API `python wsgi.py` on :5000 and Vite on :5174 (proxy `/api` → :5000) were already
    running; do not stop them.
- Benchmark: `scripts/bench_embedding.py {list,run,report,compare}`.
  - Results are written to `docs/dev/work/embedding-refactor/bench/`.
  - Cache at `~/.cache/pepedit-bench`: templates (40-mer self-templates already built) and runs.
  - `--embed-params` defaults to null. The baseline used `{"use_random_coords": true, "timeout": 50}`.

## Deviations from the plan

- PR 10 (frontend): explicit-only switches handled as client defaults, settings stored as a diff from
  the preset, payload filtered by the endpoint's modes; details in plan §9 *As delivered (PR 10)*.
- PR 3:
  - `set_parameters` / `update_parameters` were **removed** rather than wrapped (no other user).
  - `assign_chirality_geometric`, `embed_from_scaffold_mappings` and the demo code run at import were
    also removed early (Q11 verified).
  - A `num_conformers` option carries the legacy `num_confs`.
  - The legacy `track_failures` / `verbose` keys are reported as notices and ignored.
- PR 4: `debug_max_calls` default lowered from 200 to 20, because each single-iteration call is a full
  attempt: about 15 s for a 20-mer and 38 s for a 30-mer.
- PR 6: mode B sets `enforce_chirality=False` and checks stereo after embedding instead
  (`template.reject_stereo_mismatch=True`, `validate.py`). RDKit enforcement made long restrained jobs fail
  on `CHECK_CHIRAL_CENTERS2`.
- PR 6: coordMap stays the default `restraint_mode`. `bounds_tolerance` gives an RMSD of about
  1.3–1.6 Å, because its bounds are soft and mirror-symmetric.
- `embedding_options_service.ENDPOINT_MODES` maps the template endpoint to `global_restrained` until
  PR 13; mode A runs only on an explicit `template.template_mode="local_rebuild"` (Q19,
  `template_job_mode`).
- PR 7 (details in plan §2.1 and the *As delivered* notes of §4.2 and §4.4):
  - `FragmentSpec` holds `chains` plus **global** residue indices (monomer index), so windows can span
    chains.
  - `classify_residues` takes `ChainMapping`s and `backbone_by_chain`; `merge_windows` takes `units`.
  - `synthetic_caps` entries are dicts.
  - Residue-name aliases come from an explicit table, not MODRES (dropped by standardisation) or gemmi
    parents (DAL/AIB/MAA → ALA).
  - Extra crosslink status `new`: a link between two fixed atoms that the template lacks rebuilds both
    ends.
  - `blocking` is set only when the plan routes to `local_rebuild`.
  - A missing terminal OXT gives `rebuild_sidechain`.
- PR 7b (Q17, plan §4.2 and §4.4 *As delivered (PR 7b)*):
  - Residue and atom names no longer decide anything. Identity comes from a graph match plus
    stereocentre and planarity checks against the template.
  - The reasons `identity_changed` and `atom_match_failed` are gone. A changed side chain with an
    unchanged backbone class is now `rebuild_sidechain` (`missing_atoms`, `extra_template_atoms`,
    `sidechain_changed`, `stereo_changed`, `geometry_changed`) instead of `rebuild_full`. The anchors are
    the same as before (backbone kept).
  - Non-amino-acid monomers can be `keep`.
  - Cuts are made at link atoms (`n_link`/`c_link`), which replace `n_neighbours`.
  - The template's D/L and the `backbone_cb` anchors use the bond graph, not atom names.
  - `template_mapping_report` always computes the plan. On an exception it sets
    `rebuild_plan: null` + `rebuild_plan_error`, so the mapping report stays usable.

- PR 8 (plan §2.1 *as delivered*, Q18–Q20):
  - Synthetic ACE/NME caps are built from the neighbour's **real** link atoms (C/O/CA, N/CA[/CD]) without
    anchors, not from new atoms: exact acetyl / N-methyl amide for amino acids, and chiral parity kept
    for other links. Cap dicts in the plan gain `atoms` (labels in `to_dict` and warnings).
  - Placement uses an in-house Kabsch (`graft.kabsch_transform`) instead of `AlignMol`; with < 3
    anchors the conformer is only translated back from the centred frame.
  - `score_in_context` takes a `GraftContext` (placed atoms, topological distances, radii) and also
    rejects candidates that invert a stereocentre among the grafted atoms or their neighbours
    (penalty 1e6, `FragmentRebuildError(reason="stereo_mismatch")` if all do). `energy` is `None` until
    PR 9: score = 100·clash + anchor RMSD.
  - Fragments use template-consistent bounds (`template.template_bounds`, skipped with a cis template).
  - Mode A logs a fallback when routed to B, with a `fallback_options` notice (B's resolved
    embedding); the log header and the job's stored `embedding_options` stay mode A's.
- PR 9 (plan §2.1 *as delivered*, Q21, Q22):
  - B → A runs only when the client sends `template.fallback_to_local_rebuild = true` (Q21); the log
    header stays mode B's. Validation is attached to mode A results only; mode B output is unchanged.
  - MMFF uses a distance-dependent dielectric (ε = 4r) and a 9 Å non-bonded list for both the context
    and the final minimisation (speed: the full pair list cost ~30 % more for the same energy).
  - Minimisation stops on an energy plateau (< 0.5 kcal/mol per 50 iterations): RDKit's force criterion
    is rarely met with the flat-bottom restraints, and its energy criterion can fire on a stalled line
    search (8FLQ mut3: "converged" at 50 iterations, 230 kcal/mol too high). `MinimizationResult.stop`
    records why.
  - Context energy: placed atoms within **6 Å** (not the whole molecule) of any candidate's grafted
    atoms; 8 Å doubled the scoring time (~19 s on 8FLQ mut3) for the same choices.
  - `CheckResult.severity` is the outcome (`info` when passed); `passed` is false on a warning too.
    `validation` in the result is `{passed, round, checks}`.
  - Omega: a bond is compared with the template only when its four atoms are restrained template atoms;
    otherwise trans is expected within `omega_tolerance_deg` (cis on a tertiary N = warning).
  - With `warn`, a fragment whose candidates all invert a stereocentre is grafted anyway; validation
    then reports it. Embedding failures still fail (`warn` cannot produce a structure).
  - `add_hydrogens_with_coords` was not added: `add_hydrogens_like` (PR 8) already does it.
  - The prototype helpers stay in the local, untracked `app/lib/conformer_test.py`; `minimize.py` has
    its own versions.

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
  - A user value equal to the preset baseline is not sent. Only `embedding.timeout_scale` can hit this:
    presets set it per mode (`embedding_by_mode`), so an explicit 1.0 under `fast` is dropped and the
    server uses 0.5 in mode B.
