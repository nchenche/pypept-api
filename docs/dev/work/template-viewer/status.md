# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (step 4 done and checked; step 5 next)

## Next step

**Step 5: Fit display** (plan §3 row 5; design in plan §2.5, findings #5–#8, decisions Q1, Q5, Q6;
risks plan §6 "Residue addressing" and "Mol* colouring"). Repo: pp-editor
`/home/nche/projects/pp-editor/frontend`, branch `improvement/template-viewer`. The last step.

- Goal: in Both, the conformer is coloured per residue by its fit on the template, rebuilt/edited
  residues stand out, and the numbers are readable (summary, hover, log).
- Input: `resultRef.template_fit` (shape in the step-3 handoff below and in pypept-api
  `app/lib/embedding/template_fit.py`); embed-log entry `{type: "template_fit", ...}`
  (`template_fit_log_entry`: global numbers, `bins`, `worst_residues`).
- Deliverables:
  - Fixture first: a real `template_fit` and log from pypept-api (e.g. `_run(monkeypatch, MUTANT, OPT_IN)`
    in `tests/test_local_rebuild.py`, dump `report["template_fit"]` and `log.entries`) into
    `frontend/test/fixtures/`.
  - Expose `templateFit` from `useGenerate3D.js` like `ssQuality` (successful jobs only, restored on
    resume).
  - Colouring in `Viewer3D.jsx` when the view is Both and a fit exists: conformer residues by `bin`
    (green/yellow/red, unmeasured neutral), template grey. Custom colour theme or overpaint (plan
    §6): pick one and make sure it survives reloads. Residue addressing: `residues[].pdb {chain,
    resnum, icode}` of the delivered PDB (conformer chains are `label_asym_id` in the viewer; check on a
    multi-chain peptide).
  - Rebuilt/edited residues: side chains as ball-and-stick.
  - Summary next to `TemplateViewControl` (global backbone / side-chain RMSD; rebuilt/edited residues
    with the worst); click a residue → `focusResidue`. "Fit not available for this job" when absent.
  - Hover line per residue (`useMolstarSelection` hover, finding #6).
  - "Template fit" section in `EmbeddingLogView.jsx` (+ `utils/embedLog.js` helpers, tests).
  - Pure helpers (bin colours, summary lines, residue key mapping) with tests; manual check in the app.
- Done when: `npm test` = 151 + new tests, only the 4 known failures; lint not above baseline; build
  OK; manual check done. Then close the workstream (state `done`, INDEX, merge plan per Q8).

## Handoff from the last session

- Done: step 4 in pp-editor `b9188f9`:
  - `utils/templateView.js`: `resolveTemplateView({mode, hasTemplate, isTemplateMode, hasConformer})`
    → `{mode, available, showTemplate, showPeptide}`; `readStoredTemplateView` (key
    `pp-editor:molstar-template-view:v1`, migrates `...template-overlay:v1` `false` → Peptide);
    `clampTemplateOpacityPct` (5–100, default 25). 8 tests.
  - `Viewer3D/TemplateViewControl.jsx` (+ 5 tests): toggle group + opacity popover; hidden without a
    template; only "Template" before any conformer.
  - `PeptideEditorMain.jsx`: `templateViewMode` state replaces `templateOverlayEnabledRaw`;
    `templateOverlayShown = templateView.showTemplate`; a template job going queued/running →
    success sets Both; control placed after `SSQualityButton` in the toolbar; "Template overlay"
    switch and slider removed from the template panel ("Show other chains", "Lock camera" stay).
  - `Viewer3D.jsx`: prop `mainVisible` (false → conformer reps and labels off, structure kept).
- Step 4 manual check (user): two problems, see below. Camera fix in pp-editor `4b09e80`:
  - Cause: modes removed/re-added representations (scene commits) and Mol* resets the camera when
    something appears outside the visible bounds (`shouldResetCamera` in `mol-canvas3d/canvas3d.js`);
    the step-2 chain focus also re-fired when the template was shown again (its signature was gated
    on `templateVisible`).
  - Fix: `templateVisible` / `templatePdbRawData` now follow template mode only; the mode sets
    `mainVisible` / `templateHidden`, applied in `Viewer3D.jsx` with `setSubtreeVisibility` (cell
    visibility, no commit; re-applied on `state.data.events.changed`). Chain focus and template-only
    focus run once per chain choice / template load (refs). Lock camera sets
    `canvas3d.camera.manualReset` and is a lock button in `TemplateViewControl` (removed from the
    template panel). 2 new tests (153 tests, 148 passed).
- Single-monomer peptide not shown in Peptide mode (user report): gone after the camera fix
  (visibility-based modes; Peptide no longer rebuilds the conformer reps). Cause not isolated.
- Re-check by the user after `4b09e80`: camera stays put, monomer shows. Step 4 done.
- Found in the check: identical C-terminal Phe loses its side chain (OXT `missing_atoms`, plan Q9).
  Follow-up workstream to create with `/work-new` (backend: keep matched atoms for
  `missing_atoms`, place only the missing ones). Evidence: job `207cc604-…` (`E-T-F`, template
  `b527c552-…` = 1YCR, chain B 17–22): F3 side chain RMSD 0.90 Å, CZ 1.25 Å; E1/T2 within 0.3 Å.
- Earlier the viewer showed nothing: `Need "MAX_VERTEX_TEXTURE_IMAGE_UNITS" >= 8` at plugin init =
  the browser gave a lost WebGL context; fixed by restarting the browser (not code). Known weakness,
  not fixed: `useMolstarPlugin.js` leaks the plugin (and its WebGL context) when the viewer unmounts
  during the async `plugin.init()`.
- Exact next action: step 5. Previously: user re-checks step 4 (modes keep the camera; lock button; 1-monomer case),
  (done) → step 5.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `c81ff57` | approved 2026-12-02 (by starting step 1) |
| 1 Empty-viewer fix | pp-editor `88633f8` | tests 132 (127 passed, 1 skipped, 4 known failures); lint 71 → 71 on the touched files; build OK; manual check OK (user, 2026-12-02) |
| 2 Setup view | pp-editor `54d9064` | tests 138 (133 passed, 1 skipped, 4 known failures); lint 82 → 83 (one new `react/prop-types` for `showOtherChains`, like every other `Viewer3D` prop); build OK; manual check OK (user, 2026-12-02) |
| 3 Per-residue fit | pypept-api `89bc4b5` | 623 tests (612 + 11), only the 2 known failures; plan cost 0.29 s on a 36-mer mode-B job |
| 4 View control | pp-editor `b9188f9` | tests 151 (146 passed, 1 skipped, 4 known failures); lint 72 → 73 on `PeptideEditorMain.jsx` + `Viewer3D.jsx` (one `react/prop-types` for `mainVisible`); build OK; manual check pending |
| 4 fix: camera on mode switch | pp-editor `4b09e80` | tests 153 (148 passed, 1 skipped, 4 known failures); lint 73 → 74 (`react/prop-types` for `templateHidden`); build OK; manual re-check OK (user, 2026-12-02) |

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
  same 4 failures. After step 2: **138 tests, 133 passed**. After step 4: **151 tests, 146 passed**. Lint: `npx eslint <files>` (pre-existing problems: compare before/after;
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
- Step 4 fix: "Lock camera" moved from the template panel to `TemplateViewControl` (user request) and
  now means no automatic camera move at all (Mol* `manualReset` + our focus moves skipped).
- Step 4: the control sits in the left toolbar group (after the SS button), not next to the canvas
  tools; a finished template job always switches to Both, even if the user chose another mode before.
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
- What the viewer draws comes from `templateView = resolveTemplateView(...)` in `PeptideEditorMain.jsx`
  (`templateOverlayShown` = `templateView.showTemplate`, `mainVisible` = `templateView.showPeptide`).
- Large Python edits to `PeptideEditorMain.jsx` by string slicing: check neighbouring blocks survive
  (step 4 removed "Lock camera" by accident and restored it).
- Template chain ids in the mappings are PDB **author** ids: use `auth_asym_id` for the template, while
  conformer chains use `label_asym_id`.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
