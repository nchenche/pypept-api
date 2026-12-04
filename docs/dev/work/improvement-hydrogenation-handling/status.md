# Hydrogen handling — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-04 (step 2 done; decision round 2 added steps 3–4)

## Next step

**Step 3: Amide NH2 hydrogen names** (plan §3 row 3; findings #16, #19; decision Q12; test plan §4 step 3).

- Goal: the two H of a side-chain amide NH2 are numbered 1, 2 (Asn `HD21/HD22`, Gln `HE21/HE22`), the
  convention shared by wwPDB, Amber ff14SB, GROMACS amber99sb-ildn, charmm27 and OPLS-AA.
- Deliverables: a pass in `app/lib/hydrogens.py` called by `finalize_output_mol` before
  `dedupe_atom_names`. Generic rule: an N with exactly two H, bonded to a carbon that carries a double-bonded
  O, whose name is not the backbone `N` and has a Greek-letter form (`ND2`, `NE2`, …): its H become
  `H` + name without the element + `1`/`2` (keep their current relative order). Other NH2 (neutral
  N-terminus, neutral Lys `NZ`, generic-named monomers) are untouched (Q12, plan §8). Tests in
  `tests/test_hydrogens.py` (plan §4 step 3).
- Out of scope: TRP names (step 4, pypeptdb); force-field flavours (plan §8); frontend (step 5).
- Done when: full suite = 657 + new tests with only the 2 known failures;
  [`probe_md_tools.py`](probe_md_tools.py) (`… probe_md_tools.py /tmp/mdcheck/probe`): tleap on `all20_H`
  no longer creates `HD23`/`HE23` (only TRP `HD2` left until step 4).

### Queued: step 5 (editor switches) notes

**Step 5: Editor switches** (plan §3 row 5; design in plan §2.3; findings #3, #7; decisions Q6, Q7, Q13).
Repository: `/home/nche/projects/pp-editor` (frontend in `frontend/`), branch `development`
(HEAD `6cf5786` at the end of step 2). Commit the code there and the workstream docs here.

- Goal: users choose protonation (on/off, global: 2D, 1D exports, 3D) and hydrogens in the 3D output
  (on/off, a generation parameter) instead of the hard-coded `is_protonated: true` /
  `no_hydrogens: false`.
- Deliverables:
  - `BilnEditorInterface.jsx`: a Protonation switch next to the pH slider (slider disabled when off) and
    a Hydrogens switch (or put the latter with the 3D generation controls if that fits the UI better);
    props from `PeptideEditorMain.jsx` like `ph` / `onChangePh`.
  - `PeptideEditorMain.jsx`: state persisted in localStorage like `PH_VALUE_STORAGE_KEY`
    (`pp-editor:ph-value:v1`); `loadData` (2D request) sends `is_protonated`; `triggerGenerate`
    `requestParams` sends `is_protonated` and `no_hydrogens`; both join the "3D is stale" check
    (`lastGenRef` / `lastGeneratedInputs`, today `{biln, ss, ph}`); a resumed job restores them from its
    `requestParams` (like `resumedPh`, around the `resumedPh` handler). With protonation off, the pH is
    irrelevant to staleness.
  - `hooks/useGenerate3D.js` `effectiveParams`: keep defaults consistent with the API
    (`is_protonated: true`, `no_hydrogens: false` for the editor).
  - `utils/embedLog.js`: a label for the `protonation_failed` notice (and optionally show
    `result_ref.warnings` in the jobs panel).
  - `pages/Documentation.jsx`: "Protonation (pH)" section (switch, neutral form) and the 3D export
    section (hydrogens switch; PDB with one block per residue, H after the residue's heavy atoms;
    wwPDB atom names, so GROMACS users run `pdb2gmx -ignh`, Q13).
  - vitest tests for the request parameters and the stale check.
- Out of scope: backend changes; force-field naming (plan §8).
- Done when: `cd /home/nche/projects/pp-editor/frontend && npm test` and `npm run lint` pass (record the
  counts); a manual check in the browser: toggling each switch regenerates as expected, the 2D shows
  the neutral form with protonation off.


## Handoff from the last session

- Done: step 2 in `4a8e971`. `app/lib/hydrogens.py`: `order_atoms_by_residue`, `dedupe_atom_names`,
  `normalize_pdb_atom_names`, `finalize_output_mol(mol, *, no_hydrogens)`; the latter replaces the
  `RemoveHs` block in `generate_conformer` and `generate_conformer_from_template` and runs in
  `generate_pdb`, which now writes `<outname>.pdb` itself (pypeptdb called with `generate_pdb=False`).
  K-D-C-H probe: 4 residue blocks (24/12/11/18 atoms), Biopython reads 4 residues, Open Babel MOL2 export
  has 4 residue blocks; names `" H1 "`, `" HA "`, `" H  "`. Library probe
  ([`probe_atom_names.py`](probe_atom_names.py)): 7 duplicate-name residues before, 0 after
  `finalize_output_mol`. No GROMACS/AmberTools/OpenMM installed locally, so no `pdb2gmx`/`tleap` check.
- Half-done / uncommitted: none.
- After step 2 (same day): MD-tool check with tleap and pdb2gmx (plan finding #16,
  [`probe_md_tools.py`](probe_md_tools.py)) found findings #17–#19. Decision round 2 (Q11–Q14) added
  step 3 (amide NH2 names, pypept-api) and step 4 (TRP `CD1`/`CD2`, pypeptdb); the editor switches moved
  to step 5; force-field naming and report indices became follow-ups (plan §8).
- Exact next action: start step 3 (see **Next step**).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `b8a55b5` | approved 2026-12-04 (Q1–Q10) |
| 1 Shared hydrogen preparation, defaults | `d8157e4` | 643 tests, 2 known failures (+10 tests: `tests/test_hydrogens.py` 4, endpoint defaults 4, task warnings 1, template protonation-failure regression 1). Legacy `generate_pdb` smoke on K-D-C-H: protonated → `N/NZ +1`, `OD2/OXT -1`; neutral → no charges; 31 H both |
| 2 Residue-contiguous output | `4a8e971` | 657 tests, 2 known failures (+14 in `tests/test_hydrogens.py`); `tests/test_ss_ideal_service.py` helper now maps build indices by (chain, residue, atom name). Probes in the handoff |

## Repository and branches

- Work branch: `development` (pypept-api; step 2 HEAD `4a8e971`); pp-editor `development` for step 3.
- Pushed: no.

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-04 (`d12b1d7`): **633 tests, 2 failures**, both
  known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`. After step 1 (`d8157e4`): **643 tests, 2 failures**
  (same two). After step 2 (`4a8e971`): **657 tests, 2 failures** (same two). Takes ~3 min.
- Targeted: `… -m pytest -p no:cacheprovider tests/test_hydrogens.py tests/test_local_rebuild.py tests/test_conformer_job_endpoints.py tests/test_conformer_job_logs.py -q`.
- Probe: `generate_conformer(biln="K-D-C-H", no_hydrogens=False, is_protonated=True|False,
  embedding_options={"embedding": {"num_conformers": 1}})` then `Chem.MolToPDBBlock` (plan §1); needs
  the live monomer DB (`pepedit` in Mongo), available here.
- Frontend (step 5): `cd /home/nche/projects/pp-editor/frontend && npm test` and `npm run lint`.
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
- `.gitignore` has a generic `lib/` rule: new files under `app/lib/` need `git add -f` (the existing
  ones are tracked).
- The editor shows `result_ref.template_warnings` but not `result_ref.warnings`; the
  `protonation_failed` warning is visible in the embed log (notice). Step 3 may surface it.
- Non-canonical monomers and caps use generic atom names (`C1 N2 …`, finding #14): never assume `N/CA/C`
  exist in a residue.
- pypeptdb `Conformer.fix_hydrogen_atom_names` sets the H names; it lives in the external package
  (`/home/nche/.virtualenvs/pypept-api/src/pypeptdb`, sibling repo `/home/nche/projects/pypept-db`).
- pypeptdb exists twice: the venv runs an **editable checkout at
  `/home/nche/.virtualenvs/pypept-api/src/pypeptdb`** (remote GitLab `rpbs/pypept-db`), while the sibling
  repo `/home/nche/projects/pypept-db` has a GitHub remote (`nchenche/pypept-db`); both at `dc9b616` on
  2026-12-04. A step-4 fix committed in the sibling repo is not active in pypept-api until the venv
  checkout gets it (pull or `pip install -e /home/nche/projects/pypept-db`); record which one was done.
- pdb2gmx with amber99sb-ildn stops on `HB3` when H are kept (finding #18, by design, Q13): check
  GROMACS with the no-H file or `-ignh`.
