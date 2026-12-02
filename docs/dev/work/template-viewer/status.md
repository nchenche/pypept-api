# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `done` · Last updated: 2026-12-02 (closed after step 5; merged into `development`)

## Next step

None: the workstream is closed. Follow-up: **missing terminal OXT side chains** (plan Q9) needs its own
workstream (`/work-new`): for `missing_atoms`, keep every matched template atom and place only the
missing ones. Evidence and the test case are in the handoff below (1YCR job `207cc604-…`, F3 yellow).

## Handoff from the last session

- Done: step 5 in pp-editor `28a798f`:
  - Fixture `frontend/test/fixtures/templateFit1YCR.json`: real job `207cc604-…` (`E-T-F` on 1YCR B17–22,
    local rebuild) fetched from the local API (`result_ref` + embed log; no owner/session ids).
  - `utils/templateFit.js`: bins/colours (good 0x2e9d4f, fair 0xe6b400, poor 0xd64541, unmeasured
    0xb0b0b0, template grey 0x9a9a9a), residue key `chain:resnum+icode` from `residues[].pdb`,
    `fitColorEntries`, `fitEmphasisResidues`, `fitSummary`, `fitHoverLine`. 10 tests.
  - `Viewer3D/molstar/templateFitColorTheme.js`: custom Mol* colour theme `pp-template-fit` (colours in
    the rep params `entries`, so reloads/rebuilds keep them; plan §6 risk); registered at plugin init
    (`useMolstarPlugin.js`). 3 tests, one on a real Mol* structure parsed from PDB (auth chain /
    number / insertion code).
  - `useMolstarStructure.js`: options `colorThemeParams` / `colorThemeKey` (rebuild when the key changes).
  - `Viewer3D.jsx`: props `templateFit`, `fitActive`; conformer coloured by fit in Both; template
    active-chain and mapped layers grey; rebuilt/edited residues as ball-and-stick (tag
    `main:fit-emphasis`); hover label adds the fit line (not for template atoms);
    `focusResidue({auth: true})` addresses the conformer by PDB author ids.
  - `useGenerate3D.js`: `templateFit` (successful jobs). `PeptideEditorMain.jsx`: fit shown when the view
    is Both with a conformer; `TemplateFitSummary` after `TemplateViewControl` (3 tests).
  - `EmbeddingLogView.jsx`: "Template fit" section (global, kept, focus, bins, worst residues). 2 tests.
- Manual check of step 5 done by the user 2026-12-02 (fit colours show). Workstream closed; branches
  merged into `development` in both repos (not pushed).
- Former check list: On the 1YCR `E-T-F` job: Both → E1/T2
  green, F3 yellow, template grey, ball-and-stick on rebuilt residues; summary "Fit: backbone 0.20 Å ·
  side chain 0.64 Å", popover F3 first, click focuses F3; hover F3 shows "F3 on B:PHE19 · … CZ 1.25 Å
  · rebuilt"; Peptide/Template views use normal colours; log dialog has "Template fit"; an older job
  shows "Fit not available for this job"; colour-by change and opacity change keep the fit colours
  in Both; multi-chain peptide: residues coloured on the right chain (plan §6 risk).
- Exact next action: none here; see the Q9 follow-up.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `c81ff57` | approved 2026-12-02 (by starting step 1) |
| 1 Empty-viewer fix | pp-editor `88633f8` | tests 132 (127 passed, 1 skipped, 4 known failures); lint 71 → 71 on the touched files; build OK; manual check OK (user, 2026-12-02) |
| 2 Setup view | pp-editor `54d9064` | tests 138 (133 passed, 1 skipped, 4 known failures); lint 82 → 83 (one new `react/prop-types` for `showOtherChains`, like every other `Viewer3D` prop); build OK; manual check OK (user, 2026-12-02) |
| 3 Per-residue fit | pypept-api `89bc4b5` | 623 tests (612 + 11), only the 2 known failures; plan cost 0.29 s on a 36-mer mode-B job |
| 4 View control | pp-editor `b9188f9` | tests 151 (146 passed, 1 skipped, 4 known failures); lint 72 → 73 on `PeptideEditorMain.jsx` + `Viewer3D.jsx` (one `react/prop-types` for `mainVisible`); build OK; manual check OK (user, 2026-12-02) |
| 4 fix: camera on mode switch | pp-editor `4b09e80` | tests 153 (148 passed, 1 skipped, 4 known failures); lint 73 → 74 (`react/prop-types` for `templateHidden`); build OK; manual re-check OK (user, 2026-12-02) |
| 5 Fit display | pp-editor `28a798f` | tests 171 (166 passed, 1 skipped, 4 known failures); lint 74 → 76 on `PeptideEditorMain.jsx` + `Viewer3D.jsx` (prop-types for `templateFit`, `fitActive`), other touched files unchanged (14 → 14), new files clean; build OK; manual check OK (user, 2026-12-02) |
| Close | merge commits on `development` (both repos) | acceptance criteria plan §5 met (checked by the user); Q9 follow-up open |

## Repository and branches

- pypept-api: `improvement/template-viewer` (from `development` `b9b7ec1`; holds the design and this
  workstream's docs). Commit backend step 3 here.
- pp-editor: `improvement/template-viewer`, created from `development` (`66307bd`) at step 1.
- pp-editor has untracked files not from this work (`CLAUDE.md`, `.vscode/`, `frontend/.vite/`,
  `frontend/package-lock.json`, `package-lock.json`): leave them alone. `master` tracks
  `frontend/package-lock.json` but `development` does not.
- Merged into `development` 2026-12-02 (both repos). Pushed: no.

## Environment and commands

- Backend tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. After step 3: **623 tests, 2 failures**. Baseline 2026-12-02 (`development` `b9b7ec1`): **612 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Frontend tests: `cd /home/nche/projects/pp-editor/frontend && npm test`. Baseline 2026-12-02
  (`development` `66307bd`): **127 tests: 122 passed, 1 skipped, 4 failed**, all in
  `src/hooks/tests/useConformerJob.test.jsx` (pre-existing). After step 1: **132 tests, 127 passed**,
  same 4 failures. After step 2: **138 tests, 133 passed**. After step 4: **151 tests, 146 passed**. After step 5: **171 tests, 166 passed**. Lint: `npx eslint <files>` (pre-existing problems: compare before/after;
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
- Step 5: colouring by a custom Mol* colour theme (not overpaint); summary placed after the view
  control in the left toolbar group; "Fit not available" shows for any Both view without a fit (the
  frontend cannot tell a template job without fit from another job).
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
- Mol* `molstar/lib/mol-model/structure` barrel: under vitest an import cycle leaves `Structure` /
  `StructureElement` undefined when a module imports it first; use deep imports
  (`.../structure/structure/element`, `.../properties`, `.../unit/bonds`).
- Fit colouring overrides the user's "Color by" while the view is Both and a fit exists.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
