# Keep matching atoms: mode A keeps every matched template atom of an incomplete residue — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (plan approved; next: step 1)

## Next step

**Step 1: Keep matched atoms of `missing_atoms` residues** (plan §3 row 1; design plan §2; tests plan §4).

- Goal: in mode A, a `rebuild_sidechain` residue with reason `missing_atoms` (and no geometry issue)
  keeps and anchors every matched template atom; only the unmatched atoms are grafted.
- Deliverables: `app/lib/embedding/rebuild_plan.py` (`ResidueUnit.keep_matched`, `fixed_coords`,
  `_classify_mapped` reasons per Q2, `select_anchors`, `apply_new_crosslinks`, `to_dict`); docstrings
  in `rebuild_plan.py` and `template_fit.py`; tests in `tests/test_rebuild_plan.py` and
  `tests/test_local_rebuild.py` (plan §4), including the updated Ala→Phe expectation (`grafted_atoms` 6).
- Out of scope: mode B (Q4), `design_subset` / `failed` residues (Q1), routing (Q3), frontend.
- Done when: full suite = baseline + new tests with only the 2 known failures; [`probe_1ycr.py`](probe_1ycr.py)
  shows F3 grafting 1 atom (record its numbers in the progress row).

## Handoff from the last session

- Done: exploration, plan, decisions Q1–Q4 (all four as recommended), baseline tests and the 1YCR
  baseline probe (plan §1 finding #10).
- Half-done / uncommitted: none.
- Exact next action: on branch `improvement/keep-matching-atoms`, start step 1 (Next step above).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | see `git log -- docs/dev/work/keep-matching-atoms` (`docs(work): plan keep-matching-atoms`) | approved 2026-12-02 |

## Repository and branches

- pypept-api: `improvement/keep-matching-atoms`, from `development` (`5975394`). Holds the docs and
  the code of both steps.
- Pushed: no.

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-02 (`development` `5975394`): **623 tests,
  2 failures**, both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine`
  and `::test_stereo_apply_threonine_two_centers`. Takes ~3 min.
- Targeted: `… -m pytest -p no:cacheprovider tests/test_rebuild_plan.py tests/test_local_rebuild.py tests/test_template_fit.py -q`.
- 1YCR probe: `/home/nche/.virtualenvs/pypept-api/bin/python docs/dev/work/keep-matching-atoms/probe_1ycr.py 2>&1 | grep -v "INFO\|DEBUG\|WARNING"`
  (needs Mongo `pepedit` with scaffold `b527c552-b684-4bad-979f-d3417d8d797d`, present locally).
  Baseline: F3 grafts 8 atoms, side-chain RMSD 4.50 / 4.67 / 4.50 Å, `kept` n = 20.
- Service tests need the live monomer DB (`pepedit` in Mongo), available here.

## Deviations from the plan

- None yet.

## Gotchas

- New files under `app/lib/` need `git add -f` (generic `lib/` rule in `.gitignore`).
- `tests/` is not a package: end-to-end template tests use the `_run` / `_self_template` helpers of
  `tests/test_local_rebuild.py` (duplicate what you need; `_self_template` fails for 36-mers and longer).
- `fixed_coords()` drives placement, restraints, validation (`template_rmsd`) **and** the fit's
  `kept`: changing it changes all four consistently (plan §1 finding #5, #7).
