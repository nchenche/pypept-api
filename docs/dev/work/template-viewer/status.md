# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (step 3 done; step 4 next)

## Next step

**Step 4: View control** (plan §3 row 4; design in plan §2.4, finding #3, decision Q3). Repo: pp-editor
`/home/nche/projects/pp-editor/frontend`, branch `improvement/template-viewer`.

- Goal: one toolbar control switches the 3D view between Peptide / Both / Template, with the template
  opacity next to it (5–100%), instead of the switch and slider hidden in the template side panel.
- Deliverables:
  - `TemplateViewControl` component (own file + tests) on the 3D toolbar, shown when a template is
    loaded: toggle button group `Peptide | Both | Template` and an opacity popover 5–100%. Before any
    conformer only "Template" is offered. Default after a template job: Both.
  - Modes drive the viewer: Peptide → `templateVisible` false; Template → main structure hidden (needs
    a way to hide the conformer reps in `Viewer3D.jsx`/`useMolstarStructure.js`); Both → both.
    `templateOverlayShown` in `PeptideEditorMain.jsx` (step 1) must follow the new mode; the step-1
    placeholder logic (`getViewerPlaceholder`) must still show the template when no conformer exists.
  - Remove the "Template overlay" switch and the opacity slider from the template side panel; "Lock
    camera" and "Show other chains" (step 2) stay.
  - localStorage: new key for the mode; migrate `pp-editor:molstar-template-overlay:v1` (`false` →
    Peptide); opacity key `pp-editor:molstar-template-opacity:v1` now clamps to 5–100 (was 5–60).
  - Pure helper for mode → viewer props and the migration, with tests. Manual check in the app.
- Out of scope: fit colouring, summary, hover line, log section (step 5).
- Done when: `npm test` = 138 + new tests, only the 4 known failures; lint not above baseline; build OK;
  manual check done.

## Handoff from the last session

- Done: step 2 manual check OK (user). Step 3 in pypept-api `89bc4b5`:
  - `app/lib/embedding/template_fit.py`: `template_fit(mol, plan, *, pipeline_mode, conf_id)` →
    `{pipeline_mode, conf_id, n_residues, counts, thresholds, backbone, side_chain, kept, focus,
    residues}`; each residue: `chain, index, global_index, label, pdb {chain, resnum, icode, resname},
    template, action, reasons, edited, rebuilt, backbone, side_chain, worst_atom, deviation, bin`.
    `deviation` = max of backbone/side-chain RMSD; `bin` good < 0.5 ≤ fair < 1.5 ≤ poor (Q5).
    `template_fit_log_entry` = compact log entry (global numbers, `bins` counts, 10 worst residues).
  - Service: `mapping_context` always filled; `_local_rebuild_job(fit_state=...)` hands its plan over;
    `_record_template_fit` runs before `RemoveHs` for every pipeline, builds the plan for plain mode B,
    never fails the job (notice `template_fit_failed`). `report["rebuild_plan"]` is still not set for
    plain mode B. Task copies `template_fit` into `result_ref`.
  - Tests: `tests/test_template_fit.py` (8 units) + 3 end-to-end in `tests/test_local_rebuild.py`
    (mode A `kept` == `validation.template_rmsd` n/rmsd/max; mode B; failure isolation).
  - Cost (plan §6): building the plan for a 36-mer mode-B job: 0.29 s of a 110.7 s job.
- Half-done: none.
- Exact next action: step 4.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `c81ff57` | approved 2026-12-02 (by starting step 1) |
| 1 Empty-viewer fix | pp-editor `88633f8` | tests 132 (127 passed, 1 skipped, 4 known failures); lint 71 → 71 on the touched files; build OK; manual check OK (user, 2026-12-02) |
| 2 Setup view | pp-editor `54d9064` | tests 138 (133 passed, 1 skipped, 4 known failures); lint 82 → 83 (one new `react/prop-types` for `showOtherChains`, like every other `Viewer3D` prop); build OK; manual check OK (user, 2026-12-02) |
| 3 Per-residue fit | pypept-api `89bc4b5` | 623 tests (612 + 11), only the 2 known failures; plan cost 0.29 s on a 36-mer mode-B job |

## Repository and branches

- pypept-api: `improvement/template-viewer` (from `development` `b9b7ec1`; holds the design and this
  workstream's docs). Commit backend step 3 here.
- pp-editor: `improvement/template-viewer`, created from `development` (`66307bd`) at step 1.
- pp-editor has untracked files not from this work (`CLAUDE.md`, `.vscode/`, `frontend/.vite/`,
  `frontend/package-lock.json`, `package-lock.json`): leave them alone. `master` tracks
  `frontend/package-lock.json` but `development` does not.
- Pushed: no.

## Environment and commands

- Backend tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. After step 3: **623 tests, 2 failures**. Baseline 2026-12-02 (`development` `b9b7ec1`): **612 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Frontend tests: `cd /home/nche/projects/pp-editor/frontend && npm test`. Baseline 2026-12-02
  (`development` `66307bd`): **127 tests: 122 passed, 1 skipped, 4 failed**, all in
  `src/hooks/tests/useConformerJob.test.jsx` (pre-existing). After step 1: **132 tests, 127 passed**,
  same 4 failures. After step 2: **138 tests, 133 passed**. Lint: `npx eslint <files>` (pre-existing problems: compare before/after;
  `PeptideEditorMain.jsx` + `Viewer3D.jsx` = 71 after step 1; with `useMolstarStructure.js` = 83 after
  step 2).
- Build check (no test imports `PeptideEditorMain.jsx`): `npx vite build --outDir <scratch dir>`.
- Service tests need the live monomer DB (`pepedit` in Mongo), available here.

## Deviations from the plan

- Step 2: the "other chains" are drawn by keeping the whole base template faint (not a separate
  component for the non-chosen chains); the chosen chains get the gold active-chain layer on top.
- Step 2: fixed stacked Mol* reps on opacity/colour change in `useMolstarStructure.js` (not planned;
  needed because "Show other chains" changes the base alpha).
- Step 3: `edited` also counts a residue whose residue type differs from the template's (normalised
  names), not only the "user changed it" reasons of finding #12: Ala→Phe is classified
  `missing_atoms` (the template residue is a subgraph of the design), like an incomplete template.
- Step 3: extra fields beyond plan §2.3: `kept` (fit over `fixed_coords`, = `validation.template_rmsd`
  in mode A), `deviation`, `bin`, `pdb` labels (for the viewer's residue addressing, plan §6 risk),
  `global_index`; the embed-log entry is compact (10 worst residues), the full list is in `result_ref`.
- Step 2: no test on the `Viewer3D` prop wiring (Mol* is not testable in vitest here); the logic is in
  the tested helper.

## Gotchas

- New files under `app/lib/` in pypept-api need `git add -f` (generic `lib/` rule in `.gitignore`);
  `git add app/lib/...` fails for tracked files too and aborts the whole add.
- `iterative_embed` (mode B) can return `True` instead of conformer ids: take conformer ids from the
  molecule, not from `result`.
- `tests/` is not a package: end-to-end template tests live in `tests/test_local_rebuild.py` (its
  `_run` / `_self_template` helpers). `_self_template` fails to embed for 36-mers and longer (no
  `useRandomCoords`).
- `EmbedLog.notice(code, **details)`: details cannot use the key `code`.
- The template is drawn only when `templateOverlayShown` (template mode, template loaded, overlay switch
  not off) in `PeptideEditorMain.jsx`; step 4 replaces the switch, so update that flag there.
- Template chain ids in the mappings are PDB **author** ids: use `auth_asym_id` for the template, while
  conformer chains use `label_asym_id`.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
