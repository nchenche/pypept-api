# Hydrogen handling — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-04 (plan approved)

## Next step

**Step 1: Shared hydrogen preparation, defaults** (plan §3 row 1; design in plan §2.1 `prepare_hydrogens`
and §2.2; findings #2, #4–#6; decisions Q5, Q9).

- Goal: one helper for protonation + `AddHs` + H naming used by the three 3D paths; a protonation
  failure becomes a reported warning instead of a silent fallback (or a crash in the template path).
- Deliverables: new helper module (plan §2.1 `prepare_hydrogens`); calls from `generate_pdb`,
  `generate_conformer` and `generate_conformer_from_template` in `app/services/pypept_service.py`;
  `protonation_failed` warning in the job report and embed log; `is_protonated` default `true` on the 2D
  depiction, `generate_3d`, `generate_conformer`, `generate_3d_from_template` (routes, Celery tasks,
  service signatures; Q5); route docstrings; tests (plan §4, step 1).
- Out of scope: atom reordering and H names (step 2); frontend (step 3).
- Done when: full suite = baseline + new tests, only the 2 known failures.

## Handoff from the last session

- Done: exploration (plan §1, findings #1–#15), plan, decision round 1 (Q1–Q10), baseline tests,
  monomer-name scan ([`probe_atom_names.py`](probe_atom_names.py)).
- Half-done / uncommitted: none once the plan commit is made.
- Exact next action: start step 1 (see **Next step**).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | (this commit) | approved 2026-12-04 (Q1–Q10) |

## Repository and branches

- Work branch: `development` (pypept-api, HEAD `d12b1d7` at planning); pp-editor `development` for step 3.
- Pushed: no.

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-04 (`d12b1d7`): **633 tests, 2 failures**, both
  known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`. Takes ~3 min.
- Probe: `generate_conformer(biln="K-D-C-H", no_hydrogens=False, is_protonated=True|False,
  embedding_options={"embedding": {"num_conformers": 1}})` then `Chem.MolToPDBBlock` (plan §1); needs
  the live monomer DB (`pepedit` in Mongo), available here.
- Frontend (step 3): `cd /home/nche/projects/pp-editor/frontend && npm test` and `npm run lint`.

## Deviations from the plan

- None yet.

## Gotchas

- Hydrogens are always added for embedding; `no_hydrogens` only strips them from the result (finding #7).
- `generate_pdb` (legacy `/generate_3d`) calls pypeptdb `Conformer.generate_conformer`, which adds its own
  hydrogens: check before reusing `prepare_hydrogens` there with `add_hs=True` (plan §2.1).
- Non-canonical monomers and caps use generic atom names (`C1 N2 …`, finding #14): never assume `N/CA/C`
  exist in a residue.
- pypeptdb `Conformer.fix_hydrogen_atom_names` sets the H names; it lives in the external package
  (`/home/nche/.virtualenvs/pypept-api/src/pypeptdb`, sibling repo `/home/nche/projects/pypept-db`).
