# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (step 2 done, manual check pending; step 3 next)

## Next step

**Step 3: Per-residue fit** (plan §3 row 3; design in plan §2.3, findings #9–#14, decisions Q1, Q2,
Q5–Q7). Repo: pypept-api, branch `improvement/template-viewer`.

- Goal: every template job reports how far each conformer residue sits from its template atoms, in
  `result_ref.template_fit` and in the embed log.
- Deliverables:
  - `app/lib/embedding/template_fit.py` (`git add -f`, see Gotchas): `template_fit(mol, plan, *,
    pipeline_mode, conf_id=-1)` as in plan §2.3 (pairs from `ResidueUnit.template_coords`; backbone =
    `unit.backbone`; side chain only for non-edited residues; per-residue and global `{n, rmsd,
    max}`, `focus` over rebuilt/edited residues, counts per action).
  - `generate_conformer_from_template` (`app/services/pypept_service.py`): build the rebuild plan when
    the job did not (plain mode B, finding #11), call `template_fit` before `RemoveHs`, never fail the
    job (log a warning), store `report["template_fit"]`, add `{"type": "template_fit", ...}` to the
    embed log. `generate_conformer_from_template_task` (`app/tasks/conformer_tasks.py`) copies it into
    `result_ref`.
  - Tests: `tests/test_template_fit.py` (synthetic plan: edited → backbone only; unmapped; global
    numbers) and service tests in modes A and B, including mode-A fit over kept atoms ==
    `validation.template_rmsd`.
  - Measure the extra plan cost on a large mode-B template job (plan §6) and record it here.
  - Risk from plan §6: give each residue the PDB chain/residue labels if the viewer needs them in step 5.
- Out of scope: any frontend display (steps 4–5).
- Done when: backend suite = 612 + new tests, only the 2 known failures.

## Handoff from the last session

- Done: step 2 in pp-editor `54d9064`:
  - `utils/templateChains.js`: `getChosenTemplateChains` (enabled mappings' auth chain ids) and
    `getTemplateChainDisplay` → `{chosenChains, drawAll, allFaint}`; 6 tests.
  - `Viewer3D.jsx`: new prop `showOtherChains`. Base template reps (cartoon + line) are drawn only when
    no chain is chosen, or faint (alpha × 0.35) with "Show other chains". The chosen chains are drawn by
    the existing active-chain layer, which now adds a line rep too. The camera focuses on the chosen
    chains (auth ids) when they change or the template loads (not with "Lock camera"). The step-1
    whole-template focus is skipped when a chain is chosen. `focusChain({target: 'template'})` now
    matches `auth_asym_id` (no caller used the template target before).
  - `PeptideEditorMain.jsx`: "Show other chains" switch under "Template overlay" (localStorage
    `pp-editor:molstar-template-other-chains:v1`, default off).
  - `useMolstarStructure.js`: on a colour/alpha change, tagged reps are removed before being re-added
    (they used to stack; the opacity slider was affected too).
- Half-done: **manual check of step 2 not done** (no browser): multi-chain template, choose a chain →
  only it is drawn and the camera goes to it; "Show other chains" → the others appear faint; before
  choosing a chain all chains are drawn; move the opacity slider a few times → no darkening from
  stacked reps.
- Exact next action: the user's manual check of step 2, then step 3.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `c81ff57` | approved 2026-12-02 (by starting step 1) |
| 1 Empty-viewer fix | pp-editor `88633f8` | tests 132 (127 passed, 1 skipped, 4 known failures); lint 71 → 71 on the touched files; build OK; manual check OK (user, 2026-12-02) |
| 2 Setup view | pp-editor `54d9064` | tests 138 (133 passed, 1 skipped, 4 known failures); lint 82 → 83 (one new `react/prop-types` for `showOtherChains`, like every other `Viewer3D` prop); build OK; manual check pending |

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
- Step 2: no test on the `Viewer3D` prop wiring (Mol* is not testable in vitest here); the logic is in
  the tested helper.

## Gotchas

- New files under `app/lib/` in pypept-api need `git add -f` (generic `lib/` rule in `.gitignore`);
  `git add app/lib/...` fails for tracked files too and aborts the whole add.
- `EmbedLog.notice(code, **details)`: details cannot use the key `code`.
- The template is drawn only when `templateOverlayShown` (template mode, template loaded, overlay switch
  not off) in `PeptideEditorMain.jsx`; step 4 replaces the switch, so update that flag there.
- Template chain ids in the mappings are PDB **author** ids: use `auth_asym_id` for the template, while
  conformer chains use `label_asym_id`.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
