# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (step 1 done; step 2 next)

## Next step

**Step 2: Setup view** (plan §3 row 2; design in plan §2.2, findings #1–#3, decision Q4). Repo: pp-editor
`/home/nche/projects/pp-editor/frontend`, branch `improvement/template-viewer`.

- Goal: with a chain chosen, only the chosen template chain(s) are drawn; the other chains are hidden
  unless asked; all chains are drawn while no chain is chosen.
- Deliverables:
  - A pure helper (e.g. in `utils/templateResidues.js` or a new `utils/templateChains.js`) that returns
    the chains to draw from `templateMappings` (enabled mappings' `chainId` / `chain_id`; empty
    result = all chains) and the "other" chains, with tests.
  - `Viewer3D.jsx`: the template representations (`useMolstarStructure` with `tagPrefix: 'template'`,
    reps `cartoon` + `line`) cover the chosen chains only. New prop `showOtherChains` (default false)
    adds the other chains at a faint opacity. Mapped-run emphasis unchanged.
    `focusChain({ target: 'template', chainId })` when the chosen chain changes (note: `focusChain`
    matches `label_asym_id`; template mappings use auth chain ids: check).
  - `PeptideEditorMain.jsx`: "Show other chains" switch in the template side panel next to the
    overlay switch, persisted in localStorage; pass `showOtherChains` to the viewer.
  - Manual check: multi-chain template, choose a chain, the others disappear; toggle shows them faint.
- Out of scope: the toolbar Peptide/Both/Template control and opacity range (step 4).
- Done when: `npm test` = 132 + new tests, only the 4 known failures; lint count not above baseline;
  manual check done.

## Handoff from the last session

- Done: plan committed (pypept-api `c81ff57`; `/work-next` taken as plan approval). Step 1 in pp-editor
  `88633f8`: `utils/viewerPlaceholder.js` (`getViewerPlaceholder` → `blocking` | `caption` | `none`) +
  5 tests; `PeptideEditorMain.jsx` derives `templateOverlayShown` once (replaces two inline IIFEs for
  `templatePdbRawData` / `templateVisible`), draws the opaque layer only for `blocking` and a
  `pointer-events: none` caption for `caption`; `Viewer3D.jsx` focuses the camera on the whole template
  (`Structure.toStructureElementLoci`) when there is no main source, the template is visible and the
  camera is not locked.
- Half-done: **manual check of step 1 not done** (no browser in the session): empty sequence, template
  mode, upload a template → it shows, caption on top, camera on it. Do it at the start of step 2.
- Exact next action: manual check of step 1, then step 2.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `c81ff57` | approved 2026-12-02 (by starting step 1) |
| 1 Empty-viewer fix | pp-editor `88633f8` | tests 132 (127 passed, 1 skipped, 4 known failures); lint 71 → 71 on the touched files; build OK; manual check pending |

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
  read counts from the junit XML. Baseline 2026-12-02 (`development` `b9b7ec1`): **612 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Frontend tests: `cd /home/nche/projects/pp-editor/frontend && npm test`. Baseline 2026-12-02
  (`development` `66307bd`): **127 tests: 122 passed, 1 skipped, 4 failed**, all in
  `src/hooks/tests/useConformerJob.test.jsx` (pre-existing). After step 1: **132 tests, 127 passed**,
  same 4 failures. Lint: `npx eslint <files>` (pre-existing problems: compare before/after;
  `PeptideEditorMain.jsx` + `Viewer3D.jsx` together = 71).
- Build check (no test imports `PeptideEditorMain.jsx`): `npx vite build --outDir <scratch dir>`.
- Service tests need the live monomer DB (`pepedit` in Mongo), available here.

## Deviations from the plan

- none

## Gotchas

- New files under `app/lib/` in pypept-api need `git add -f` (generic `lib/` rule in `.gitignore`);
  `git add app/lib/...` fails for tracked files too and aborts the whole add.
- `EmbedLog.notice(code, **details)`: details cannot use the key `code`.
- The template is drawn only when `templateOverlayShown` (template mode, template loaded, overlay switch
  not off) in `PeptideEditorMain.jsx`; step 4 replaces the switch, so update that flag there.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
