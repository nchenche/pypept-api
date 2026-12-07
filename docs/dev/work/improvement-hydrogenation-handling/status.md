# Hydrogen handling — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `done` · Last updated: 2026-12-04 (closed after step 5)

## Next step

None: the workstream is closed. Not pushed (pypept-api `development`, pypeptdb `development`
`d98294f`, pp-editor `development` `491a922`). Follow-ups: plan §8 (force-field naming, atom indices in
reports).

## Handoff from the last session

- Done: step 5 in pp-editor `0ceddf9` (`/home/nche/projects/pp-editor`, branch `development`):
  - New `frontend/src/utils/hydrogenSettings.js`: `buildHydrogenRequestParams`, `hydrogenSignature`
    (protonation + pH + hydrogens; pH ignored when protonation is off), `isGenerationStale`,
    `hydrogenSettingsFromRequestParams` (query-string or payload values), localStorage keys
    `pp-editor:protonation:v1`, `pp-editor:hydrogens-3d:v1` (defaults on/on).
  - `PeptideEditorMain.jsx`: `isProtonated` / `hydrogens3D` state; `loadData` sends `is_protonated`;
    `triggerGenerate` sends `is_protonated` + `no_hydrogens`; `lastGenRef` / `lastGeneratedInputs` key
    `ph` replaced by `hydrogens` (the signature); resume restores pH, protonation and hydrogens
    (the resume listener also gained `phValue` in its deps); "New" (`clearData`) resets both switches.
    The **Hydrogens** switch sits next to **Auto sync** in the 3D header.
  - `BilnEditorInterface.jsx`: Protonation switch before the pH slider (props `isProtonated`,
    `onChangeProtonated`); slider disabled and value dimmed when off.
  - `ConformerJobsPanel.jsx` `extractResumeInputsFromStored`: `is_protonated` / `no_hydrogens` /
    `ph_value` fall back to the job payload when absent from `query_params`.
  - `embedLog.js`: label "Protonation failed (neutral form used)". `result_ref.warnings` is still not
    shown in the jobs panel (optional; the notice is in the embed log).
  - `Documentation.jsx`: switch + neutral form in "Protonation (pH)" and the toolbar table (range fixed
    0-14 → 0-12), Hydrogens in the 3D main controls, "3D files: hydrogens and atom order" under
    "Output & export formats" (residue blocks, wwPDB names, `gmx pdb2gmx -ignh`, no force-field
    residue names).
  - `useGenerate3D.js` `effectiveParams` defaults already matched (`is_protonated: true`,
    `no_hydrogens: false`): unchanged.
- Browser check (Vite on :5174, backend :5000, Celery): K-D-C-H. Defaults send
  `is_protonated=true&no_hydrogens=false`. Protonation off → 2D `is_protonated=false`, SMILES neutral
  (`…CC(=O)O…`, no `[NH3+]`), slider disabled, auto sync regenerates with `is_protonated=false`.
  Hydrogens off → `no_hydrogens=true`, PDB 34 heavy atoms, no H, no charges, one block per residue.
  Auto sync off: each switch toggles "Generate 3D" ↔ "Update 3D". Resume restores on/on and off/off
  without a stale mark. Documentation renders.
- Half-done / uncommitted: none.
- Exact next action: none (optionally push the three repos, and plan the §8 follow-ups).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `b8a55b5` | approved 2026-12-04 (Q1–Q10) |
| 1 Shared hydrogen preparation, defaults | `d8157e4` | 643 tests, 2 known failures (+10 tests: `tests/test_hydrogens.py` 4, endpoint defaults 4, task warnings 1, template protonation-failure regression 1). Legacy `generate_pdb` smoke on K-D-C-H: protonated → `N/NZ +1`, `OD2/OXT -1`; neutral → no charges; 31 H both |
| 2 Residue-contiguous output | `4a8e971` | 657 tests, 2 known failures (+14 in `tests/test_hydrogens.py`); `tests/test_ss_ideal_service.py` helper now maps build indices by (chain, residue, atom name). Probes in the handoff |
| 3 Amide NH2 hydrogen names | `e428c96` | 658 tests, 2 known failures (+1 in `tests/test_hydrogens.py`). Probe: tleap `all20_H` creates only TRP `HD2` |
| 4 TRP `CD1`/`CD2` (pypeptdb) | pypeptdb `d98294f` | pypeptdb test (L, D) passes; pypept-api 658 tests, 2 known failures (no new tests here). Probe: tleap OK on all 4 PDBs, `pdb2gmx -ignh` OK |
| 5 Editor switches (pp-editor) | pp-editor `0ceddf9` | vitest 193 tests: 188 passed, 1 skipped, 4 failed (pre-existing `useConformerJob.test.jsx`, same 4 without the change; +9 in `utils/tests/hydrogenSettings.test.js`). Lint red before and after (1392 → 1393 problems: +2 `react/prop-types` for the new props, the pattern of every prop there; −1 `exhaustive-deps` warning). Browser check in the handoff |

## Repository and branches

- Work branch: `development` in each repo: pypept-api (step 3 HEAD `e428c96`), pypeptdb (step 4
  `d98294f`), pp-editor (step 5 `0ceddf9`).
- Pushed: no. The venv checkout `/home/nche/.virtualenvs/pypept-api/src/pypeptdb` is at `d98294f`, one
  commit ahead of its GitLab `origin`; ask the user where to push pypeptdb (GitLab `origin` and/or GitHub
  `nche` in the sibling repo).

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-04 (`d12b1d7`): **633 tests, 2 failures**, both
  known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`. After step 1 (`d8157e4`): **643 tests, 2 failures**
  (same two). After step 2 (`4a8e971`): **657 tests, 2 failures** (same two). After step 3 (`e428c96`): **658 tests,
  2 failures** (same two). After step 4 (pypeptdb `d98294f`): **658 tests, 2 failures** (same two). Takes ~3 min.
- Targeted: `… -m pytest -p no:cacheprovider tests/test_hydrogens.py tests/test_local_rebuild.py tests/test_conformer_job_endpoints.py tests/test_conformer_job_logs.py -q`.
- Probe: `generate_conformer(biln="K-D-C-H", no_hydrogens=False, is_protonated=True|False,
  embedding_options={"embedding": {"num_conformers": 1}})` then `Chem.MolToPDBBlock` (plan §1); needs
  the live monomer DB (`pepedit` in Mongo), available here.
- Frontend (step 5): `cd /home/nche/projects/pp-editor/frontend && npm test` and `npm run lint`.
  Baseline on `6cf5786`: 184 tests, 4 failures in `src/hooks/tests/useConformerJob.test.jsx`; lint
  1392 problems (1321 errors, 71 warnings). Both are red before this workstream.
- MD tools: tleap `conda run -n ambertools tleap`, GROMACS `conda run -n molecular-dynamics gmx pdb2gmx`.
  Probe: `/home/nche/.virtualenvs/pypept-api/bin/python docs/dev/work/improvement-hydrogenation-handling/probe_md_tools.py /tmp/mdcheck/probe`
  (~1 min; results after step 2 in its docstring).

## Deviations from the plan

- Step 1: `generate_pdb` now returns the RDKit canonical SMILES of the (protonated) heavy-atom molecule
  instead of the Dimorphite-DL SMILES string: same molecule, possibly a different string.
- Step 1: the template job's protonation progress message is now "Protonating molecule at pH …" (was
  "Protonating"), shared with the no-template job.
- Step 1: the 2D depiction still raises (HTTP 400) when protonation fails; only the 3D paths fall back.
  The editor always asked for protonation, so this is not new for it; API clients that omit
  `is_protonated` now get it too (Q5).
- Step 2: residues are ordered by chain (first appearance), then residue number and insertion code
  (plan §2.1 said first appearance only); identical for linear sequences, PDB-friendlier otherwise.
- Step 2: the legacy `/generate_3d` file `<outname>.pdb` is now the returned `pdb_string` (RDKit block
  with CONECT records and `HXT`, honours `no_hydrogens`) instead of pypeptdb's Biopython re-save, which
  dropped `HXT` atoms and CONECT records and always kept the H.
- Step 2: `tests/test_ss_ideal_service.py` `_phi_psi_errors` assumed the delivered molecule keeps the
  build atom order; it now maps atoms by (chain, residue number, atom name).
- Step 5: the Hydrogens switch sits in the 3D viewer header next to Auto sync (the brief allowed it),
  not in the editor toolbar. "Done when lint passes" could not hold: lint was already red (see
  *Environment*); the step adds only the two `react/prop-types` errors that every prop of
  `BilnEditorInterface` has.
- Step 5: "New" (`clearData`) also resets the two switches to on, as it resets the pH.

## Gotchas

- Hydrogens are always added for embedding; `no_hydrogens` only strips them from the result (finding #7).
- `generate_pdb` (legacy `/generate_3d`) calls pypeptdb `Conformer.generate_conformer` with
  `generate_pdb=False` and writes `<outname>.pdb` itself (the route serves and zips that file);
  pypeptdb adds and names its own H (hence `prepare_hydrogens(..., add_hs=False)`).
- **The delivered molecule's atom order is not the build order** since step 2. Index-based reports
  computed before `finalize_output_mol` (`result_ref.validation` checks' `atoms`, embed-log entries)
  use the internal numbering; their residue/atom labels are correct. The editor uses labels and
  residue keys only. Tests that read a delivered conformer with build indices must map by
  (chain, residue number, atom name), as `tests/test_ss_ideal_service.py` does.
- `.gitignore` has a generic `lib/` rule: `git add app/lib/...` prints an "ignored" warning and exits 1
  even for tracked files, which breaks `git add … && git commit`; use `git add -f app/lib/...`.
- The editor shows `result_ref.template_warnings` but not `result_ref.warnings`; the
  `protonation_failed` warning is visible in the embed log as a notice (label added in step 5).
- Editor, pre-existing, **fixed 2026-12-07** in pp-editor `491a922`: with Auto sync on, each sequence
  change sent two identical `generate_conformer` POSTs ~0.5 s apart. Cause: the SS constraints were
  reshaped to the new residues only when the 2D depiction returned, which changed the SS signature
  after the first job. Generation now uses `shapeConstraintsToBiln(constraintsBySeq, committedBiln)`
  (`utils/bilnUtils.js`). vitest 196 tests, same 4 pre-existing failures; lint unchanged (1393).
- Editor settings in localStorage: `pp-editor:protonation:v1`, `pp-editor:hydrogens-3d:v1` (`"true"`
  / `"false"`); the stale-check signature is `hydrogenSignature` in `utils/hydrogenSettings.js`.
- Non-canonical monomers and caps use generic atom names (`C1 N2 …`, finding #14): never assume `N/CA/C`
  exist in a residue.
- pypeptdb `Conformer.fix_hydrogen_atom_names` sets the H names; it lives in the external package
  (`/home/nche/.virtualenvs/pypept-api/src/pypeptdb`, sibling repo `/home/nche/projects/pypept-db`).
- pypeptdb exists twice: the venv runs an **editable checkout at
  `/home/nche/.virtualenvs/pypept-api/src/pypeptdb`** (remote GitLab `rpbs/pypept-db`), while the sibling
  repo `/home/nche/projects/pypept-db` has remotes GitHub `nche` and GitLab `origin`. A fix committed in
  the sibling repo is active only after `git pull --ff-only /home/nche/projects/pypept-db development`
  in the venv checkout (done for step 4; both at `d98294f`).
- pypeptdb tests: `cd /home/nche/projects/pypept-db/tests && PYTHONPATH=../src /home/nche/.virtualenvs/pypept-api/bin/python -m unittest sequence_Test`
  (needs Mongo `pepedit`). `test_sequence_perception` fails before and after step 4 (attachment index
  `0` vs `3` for `A-am`), not ours.
- `greekify` `fix_aa` maps names generated from the monomer's atom order; a monomer re-ingested with a
  different atom order would break them. The step-4 test checks Trp by bonds and would catch that.
- pdb2gmx with amber99sb-ildn stops on `HB3` when H are kept (finding #18, by design, Q13): check
  GROMACS with the no-H file or `-ignh`.
