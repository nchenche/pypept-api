# Template 3D viewer: setup view, fit comparison, empty-viewer fix — status

Plan: [`plan.md`](plan.md) · Design: [`../../../superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `planning` · Last updated: 2026-12-02 (plan written; step 1 next)

## Next step

**Step 1: Empty-viewer fix** (plan §3 row 1; design in plan §2.1, finding #4). Repo: pp-editor
`/home/nche/projects/pp-editor/frontend`.

- Goal: a template uploaded with an empty sequence (no conformer) is visible in the 3D viewer.
- Deliverables:
  - `PeptideEditorMain.jsx`: the opaque "Click Generate 3D…" `Box` renders only when there is neither
    a conformer nor a loaded template (`scaffoldTemplate` in template mode); otherwise a small
    non-blocking caption (no background, `pointer-events: none`).
  - `Viewer3D.jsx`: focus the camera on the template when it is the only structure (no
    `pdbRawData`), after it loads.
  - Tests: extract the placeholder decision into a small helper or component and test it (template
    only → no blocking layer; nothing → placeholder; conformer → none). Manual check in the app:
    empty sequence, upload a template, it shows.
- Out of scope: chain visibility (step 2), toolbar control (step 4).
- Done when: `npm test` = baseline + new tests, only the 4 known failures; manual check done.

## Handoff from the last session

- Done: design approved (`2df3156`), plan and status written (this commit).
- Half-done / uncommitted: none.
- Exact next action: create pp-editor branch `improvement/template-viewer` from `development`
  (`66307bd`) and do step 1.

## Progress

| Step | Commits | Result |
|---|---|---|
| Design | `2df3156` | approved 2026-12-02 |
| Plan | `docs(work): plan template-viewer` | draft |

## Repository and branches

- pypept-api: `improvement/template-viewer` (from `development` `b9b7ec1`; holds the design and this
  workstream's docs). Commit backend step 3 here.
- pp-editor: `improvement/template-viewer`, to create from `development` (`66307bd`) at step 1.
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
  `src/hooks/tests/useConformerJob.test.jsx` (pre-existing). Lint: `npx eslint <files>` (44
  pre-existing problems in `PeptideEditorMain.jsx` / `useGenerate3D.js`: compare before/after).
- Service tests need the live monomer DB (`pepedit` in Mongo), available here.

## Deviations from the plan

- none

## Gotchas

- New files under `app/lib/` in pypept-api need `git add -f` (generic `lib/` rule in `.gitignore`);
  `git add app/lib/...` fails for tracked files too and aborts the whole add.
- `EmbedLog.notice(code, **details)`: details cannot use the key `code`.
- `PeptideEditorMain.jsx` is ~3,800 lines with no direct tests: put new UI in small components with
  their own tests.
