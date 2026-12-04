# Hydrogen handling — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-04 (step 1 done)

## Next step

**Step 2: Residue-contiguous output** (plan §3 row 2; design in plan §2.1 `order_atoms_by_residue`,
`dedupe_atom_names`, `normalize_pdb_atom_names`, `finalize_output_mol`; findings #8–#10, #13–#15;
decisions Q1–Q4, Q9, Q10; test plan §4 step 2).

- Goal: every residue is one contiguous block of atoms (heavy atoms `N CA C O`, side chain, `OXT`, then
  its H) in all 3D formats, H names aligned to PDB columns 13–16, no duplicate atom name inside a residue.
- Deliverables: the four functions in `app/lib/hydrogens.py`; `finalize_output_mol` replaces the
  `if no_hydrogens: Chem.RemoveHs(...)` block just before `setup_molecular_properties` in
  `generate_conformer` and `generate_conformer_from_template` (after `_record_template_fit`), and runs
  in `generate_pdb` before `MolToPDBBlock` (see the gotcha on the file pypeptdb writes); rename notes
  logged; tests (plan §4 step 2) in `tests/test_hydrogens.py`; re-run
  [`probe_atom_names.py`](probe_atom_names.py) through `finalize_output_mol` (expect 0 duplicates).
- Out of scope: frontend (step 3); force-field residue names (Q8).
- Done when: full suite = 643 + new tests with only the 2 known failures; K-D-C-H probe PDB shows one
  block per residue; Biopython `PDBParser` reads 4 residues with the expected atom counts.

## Handoff from the last session

- Done: step 1 in `d8157e4`. `app/lib/hydrogens.py` `prepare_hydrogens(rd_mol, *, is_protonated,
  ph_value, add_hs=True, progress_callback)` → `(mol, warnings)`, used by the three 3D paths
  (`generate_pdb` with `add_hs=False`). `pypept_service._record_warnings` adds each warning to
  `report["warnings"]` and as an embed-log notice; mode A now extends `report["warnings"]` instead of
  replacing it; the no-template task forwards `report["warnings"]` to `result_ref.warnings` (the
  template task already did). `is_protonated` defaults to `true` in the 2D, `generate_3d` and template
  routes and in `generate_2d_depiction` / `generate_pdb`. Route docstrings updated.
- Half-done / uncommitted: none.
- Exact next action: start step 2 (see **Next step**).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `b8a55b5` | approved 2026-12-04 (Q1–Q10) |
| 1 Shared hydrogen preparation, defaults | `d8157e4` | 643 tests, 2 known failures (+10 tests: `tests/test_hydrogens.py` 4, endpoint defaults 4, task warnings 1, template protonation-failure regression 1). Legacy `generate_pdb` smoke on K-D-C-H: protonated → `N/NZ +1`, `OD2/OXT -1`; neutral → no charges; 31 H both |

## Repository and branches

- Work branch: `development` (pypept-api; step 1 HEAD `d8157e4`); pp-editor `development` for step 3.
- Pushed: no.

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-04 (`d12b1d7`): **633 tests, 2 failures**, both
  known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`. After step 1 (`d8157e4`): **643 tests, 2 failures**
  (same two). Takes ~3 min.
- Targeted: `… -m pytest -p no:cacheprovider tests/test_hydrogens.py tests/test_local_rebuild.py tests/test_conformer_job_endpoints.py tests/test_conformer_job_logs.py -q`.
- Probe: `generate_conformer(biln="K-D-C-H", no_hydrogens=False, is_protonated=True|False,
  embedding_options={"embedding": {"num_conformers": 1}})` then `Chem.MolToPDBBlock` (plan §1); needs
  the live monomer DB (`pepedit` in Mongo), available here.
- Frontend (step 3): `cd /home/nche/projects/pp-editor/frontend && npm test` and `npm run lint`.

## Deviations from the plan

- Step 1: `generate_pdb` now returns the RDKit canonical SMILES of the (protonated) heavy-atom molecule
  instead of the Dimorphite-DL SMILES string: same molecule, possibly a different string.
- Step 1: the template job's protonation progress message is now "Protonating molecule at pH …" (was
  "Protonating"), shared with the no-template job.
- Step 1: the 2D depiction still raises (HTTP 400) when protonation fails; only the 3D paths fall back.
  The editor always asked for protonation, so this is not new for it; API clients that omit
  `is_protonated` now get it too (Q5).

## Gotchas

- Hydrogens are always added for embedding; `no_hydrogens` only strips them from the result (finding #7).
- `generate_pdb` (legacy `/generate_3d`) calls pypeptdb `Conformer.generate_conformer`, which adds and
  names its own hydrogens (hence `add_hs=False`) and, with `generate_pdb=True`, **writes
  `<outname>.pdb` itself**; the route serves and zips that file (`pdb_download_url`). Step 2 must
  rewrite that file from the finalized molecule (or stop pypeptdb from writing it), not only the
  returned `pdb_string`.
- `.gitignore` has a generic `lib/` rule: new files under `app/lib/` need `git add -f` (the existing
  ones are tracked).
- The editor shows `result_ref.template_warnings` but not `result_ref.warnings`; the
  `protonation_failed` warning is visible in the embed log (notice). Step 3 may surface it.
- Non-canonical monomers and caps use generic atom names (`C1 N2 …`, finding #14): never assume `N/CA/C`
  exist in a residue.
- pypeptdb `Conformer.fix_hydrogen_atom_names` sets the H names; it lives in the external package
  (`/home/nche/.virtualenvs/pypept-api/src/pypeptdb`, sibling repo `/home/nche/projects/pypept-db`).
