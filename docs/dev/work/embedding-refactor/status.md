# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-20 (after PR 13)

## Next step

**PR 14: cleanup of `app/lib/conformer.py` (API)** (plan §11 row 14). Last PR of the workstream.
Branch `improvement/conformer-generation-for-longer-peptides` (head after these docs).

Read in the plan:

- §1.3 finding 12 (*`conformer.py` contains dead or broken code*);
- §11 row 14 and Q11 (*Decisions taken, round 2*);
- §16, PR 3 item: `assign_chirality_geometric`, `embed_from_scaffold_mappings` and the demo code run at
  import were **already removed** in PR 3.

Deliverables:

1. Remove what is still dead in `app/lib/conformer.py` (1039 lines): `load_templates_from_specs`,
   `_set_atom_mapping_with_masks`, `update_bounds_matrix_from_templates`, `plot_bounds_matrix`,
   `specs_from_scaffold_mappings`, and the imports only they use (`click`, `matplotlib`, `requests`,
   `app.prototypes.*`: `ROOT_PATH`, `load_template_fragment_as_rdkit`, `compute_mcs_match`). Check each
   with shell `grep -rn` first (app/lib is skipped by ripgrep). Only the untracked local prototype
   `app/lib/conformer_test.py` uses them; tell the user before breaking it (it is not in git).
2. Check that importing `app.lib.conformer` no longer pulls matplotlib/click (e.g. `python -X importtime`).
3. Full API suite: only the 2 known failures; no behaviour change (no benchmark needed).
4. Close the workstream: state `done` in `INDEX.md` and here; say which branches to merge or push, and
   ask the user (nothing pushed so far). PR 1b (`pypept-db` RDKit floor) is still not started: ask whether
   to do it or drop it.

Out of scope: further mode A tuning (see *Open follow-ups* below); frontend changes.

Done when: dead code and imports removed, suite green apart from the 2 known failures, workstream closed.

## Handoff from the last session

- Done: PR 13 in this repo, commits `b777148`, `6a5c106`, `c8f3481`, `70cdc1f` (mirror
  `improvement/embedding-pr13-after-benchmark`). Decisions Q26 (plain `local_rebuild` default; A→B stays
  `fail`, B→A explicit-only), Q27 (adaptive fragment conformers, size-aware timeout), Q28 (non-planar
  tertiary amide = warning). The user asked to keep digging in PR 13 rather than defer the mode A failures.
  - Benchmark: [`bench/comparison-pr13.md`](bench/comparison-pr13.md). Mode A default 84/84 template runs
    (baseline 55/84, mode B 81/84), kept-heavy RMSD 0.16–0.30 Å. Q14 met except the time target on edited
    30-mers (26–198% of baseline). Short peptides with 3–5 edits are slower in A than in B (27–82 s vs
    2–86 s).
  - Root causes fixed: `-1` conformer id on timeout; all-or-nothing `EmbedMultipleConfs` timeout (Q27);
    pyramidal anchored sp2 centres from template noise (`planarize_trigonal_anchors`); RDKit chirality
    enforcement on large fragments (mode A `enforce_chirality=false`); B→A fallback routed back to B.
  - Tests: 570 (+4), only the 2 known failures.
  - pp-editor: no code change. Checked with this branch's API on a temporary port (:5055, stopped): the
    dialog default is `local_rebuild`, a default user sends no options (server runs A), the mapping report
    asks for A, and the report on template `218b5179` chain P plans mode A.
- Left behind: the live API on :5000 (started before this session) still runs the **old** code
  (`endpoint_modes` says `global_restrained`): restart it to see the new default. Vite :5174 untouched.
- Half-done / uncommitted: none.
- Exact next action: start PR 14 deliverable 1 (grep each dead helper in `app/lib/conformer.py`).

### Open follow-ups (not planned in a PR)

- Mode A speed on short peptides with several edits: a disulfide loop pulls the whole peptide into one
  fragment, embedded with 10 conformers; B embeds one. Idea: fewer fragment conformers when the fragment
  covers most of the molecule.
- Mode B could also planarise its anchors (`planarize_trigonal_anchors`); not needed by the benchmark.
- The sweep in `bench/after-pr13-sweep-2026-11-19.md` ran before the `c8f3481` fixes.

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
| 13 — "after" benchmark, `local_rebuild` default | `b777148`, `6a5c106`, `c8f3481`, `70cdc1f` (mirror `improvement/embedding-pr13-after-benchmark`) | done (+4 tests); Q26–Q28; [`bench/comparison-pr13.md`](bench/comparison-pr13.md): mode A 84/84 |
| 14 — cleanup of `conformer.py` | — | **next** |

Benchmark after PR 6: [`bench/comparison-pr6.md`](bench/comparison-pr6.md) (40-mers no template
0/12 → 12/12; 8FLQ template 0/12 → 12/12). After PR 13: [`bench/comparison-pr13.md`](bench/comparison-pr13.md)
(template runs: baseline 55/84, mode B 81/84, mode A default 84/84 at 0.16–0.30 Å kept-heavy RMSD).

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
  - Expected after PR 13: **570 tests**, of which only these 2 fail (they failed before this work):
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
  - `--scenarios C,B-coordmap,A-default,…` runs named `embedding_options` sets (see `SCENARIOS` in the
    script; each runs only on cases of its kind); `--embedding-options '<json>'` adds a `custom` one.
    `A-*` scenarios send `embedding.num_threads = 1`: the mode A default (half the cores) would
    oversubscribe the host with `--jobs 16`. The template set is 28 cases (84 runs with 3 seeds).
  - Full "after" runs take ~1 h (mode B on 40-mers runs up to its 1500 s budget); `--filter tpl
    --scenarios A-default` alone takes ~15 min.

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
  delivered (PR 12)*. Since PR 13 `clientDefaults` follows `endpoint_modes` (`local_rebuild`), checked
  without frontend change.
- PR 13: mode A defaults changed (size-aware timeout, `enforce_chirality=false`), anchors planarised,
  B → A fallback forces `local_rebuild`; details in plan §16 *PR 13*.

## Gotchas

- PR 13 (mode A):
  - `EmbedMultipleConfs` returns `[-1]` (no conformer added) when the call times out, and one timeout
    covers all the requested conformers: a timed-out call loses every conformer.
  - coordMap atoms are held fixed: an anchored sp2 centre that is even 0.05 Å pyramidal makes ETKDG's
    planarity check after the ETK stage fail on every attempt (`ETK_MINIMIZATION` in the thousands,
    0.1 s once planarised). Flattened by `planarize_trigonal_anchors`.
  - To reproduce a mode A fragment outside the job, capture `extract_fragment` and `build_embed_params`
    by monkeypatching `app.lib.embedding.modes.local_rebuild` (they are imported names there).
  - The "cis" self-templates (`self-L*-cis`) are separate embeddings: their failures need not involve
    the cis bond (L20/L30 failed at the C-terminal side chain, from pyramidal anchors).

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
  - Vitest fetch mocks in `useConformerJob.test.jsx` are sequenced (`mockResolvedValueOnce`): any extra
    request made by the hook steals a response. Route new mocks by URL instead (see
    `useEmbedLog.test.jsx` `makeServer`). Check that the 4 known failures keep their assertion lines
    (140, 254, 325, 372).
  - The cancel endpoint sets the job `canceled` at once, but the worker writes the log summary only when
    the running RDKit call returns (up to its timeout). On success/failure the task flushes the log
    before updating the state. The dialog shows an info line and Reload for this case.
  - ESLint 8 needs `--ext .js,.jsx` to lint a folder.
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
