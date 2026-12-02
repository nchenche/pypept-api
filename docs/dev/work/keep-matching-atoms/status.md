# Keep matching atoms: mode A keeps every matched template atom of an incomplete residue — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-02 (step 1 done; next: step 2)

## Next step

**Step 2: Acceptance and close** (plan §3 row 2; criteria plan §5).

- Goal: confirm the change on real and benchmark cases, get the user's viewer check, close the workstream.
- Deliverables:
  - §5.1 1YCR probe: already met in step 1 (numbers in the progress row); re-run once on the final branch.
  - §5.2 mode-A benchmark, before/after: `before` on `development` `5975394` (e.g. a `git worktree`
    at that commit, run its `scripts/bench_embedding.py`), `after` on this branch:
    `python scripts/bench_embedding.py run --label kma-<before|after> --filter tpl --scenarios A-default --seeds 2 --out docs/dev/work/keep-matching-atoms/bench/kma-<before|after>.json`,
    then `compare` into `bench/comparison.md`. Pass: no lost successes, wall time not worse beyond noise.
  - §5.3 ask the user to re-run the 1YCR `E-T-F` job in pp-editor (backend restarted on this branch)
    and check F3 is green in the Both view.
  - Close: State `done`, INDEX row, template-viewer status/INDEX Q9 pointer marked resolved; merge
    into `development` only if the user asks.
- Out of scope: code changes, unless the benchmark shows a regression (then record it and ask).
- Done when: §5 criteria recorded in the progress table and the user confirmed §5.3.

## Handoff from the last session

- Done: step 1 in `5eb441b`. `rebuild_plan.py`: `ResidueUnit.keep_matched` (set by
  `_classify_mapped` for a `template_subset` match without issues), `fixed_coords()` returns every
  matched atom for it, `select_anchors` anchors them for a target, `apply_new_crosslinks` releases a
  `keep_matched` end (side chain → `keep_matched=False`; backbone atom → `rebuild_full`),
  `to_dict()` adds `keep_matched` and `n_fixed_atoms`. A `template_subset` match with issues now has
  reasons `["missing_atoms", <issue reasons>]` and keeps the backbone only (Q2). API doc:
  `docs/architecture-and-lifecycle.md` (`rebuild_plan.residues[]`).
- Tests: `tests/test_rebuild_plan.py` (+2 unit: anchors / crosslink release; +1 C-terminal OXT plan;
  +2 partial match with issues, Cha/aIle at the C-terminus; edited-residue test checks
  `keep_matched` and the CB anchor); `tests/test_local_rebuild.py` (Ala→Phe now grafts 6 atoms and
  keeps F6 CB; anchor-set test expects `F6:CB` anchored; new end-to-end
  `test_c_terminal_oxt_grafts_only_the_oxt`).
- Half-done / uncommitted: none.
- Exact next action: step 2, start the `kma-before` benchmark (longest part) in a worktree of `5975394`.

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `0f11111` | approved 2026-12-02 |
| 1 Keep matched atoms | `5eb441b` | 629 tests (623 + 6), only the 2 known failures. 1YCR probe seeds 1–3: F3 grafts 1 atom (OXT) with 19 anchors (was 8 / 12); F3 side-chain RMSD 0.203 / 0.204 / 0.204 Å (was 4.50 / 4.67 / 4.50), max 0.30 Å; `kept` n = 27 (was 20), RMSD 0.213 Å; E1/T2 unchanged |

## Repository and branches

- pypept-api: `improvement/keep-matching-atoms`, from `development` (`5975394`). Holds the docs and
  the code of both steps.
- Pushed: no.

## Environment and commands

- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read counts from the junit XML. Baseline 2026-12-02 (`development` `5975394`): **623 tests,
  2 failures**; after step 1: **629 tests, 2 failures**. Both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine`
  and `::test_stereo_apply_threonine_two_centers`. Takes ~3 min.
- Targeted: `… -m pytest -p no:cacheprovider tests/test_rebuild_plan.py tests/test_local_rebuild.py tests/test_template_fit.py -q`.
- 1YCR probe: `/home/nche/.virtualenvs/pypept-api/bin/python docs/dev/work/keep-matching-atoms/probe_1ycr.py 2>&1 | grep -v "INFO\|DEBUG\|WARNING"`
  (needs Mongo `pepedit` with scaffold `b527c552-b684-4bad-979f-d3417d8d797d`, present locally).
  Baseline: F3 grafts 8 atoms, side-chain RMSD 4.50 / 4.67 / 4.50 Å, `kept` n = 20. After step 1:
  1 atom, 0.20 Å, n = 27.
- Service tests need the live monomer DB (`pepedit` in Mongo), available here.

## Deviations from the plan

- Step 1: no change to `template_fit.py` docstrings: they already define `kept` through
  `fixed_coords()`, which is still accurate.
- Step 1 tests: the plan-level OXT case uses the 10-mer `A-K-L-A-E-F-L-K-A-F` template; the
  end-to-end one ends the design at F10 of `TEMPLATE` (`A-K-L-A-E-A-L-K-A-F`, `end=10`), because
  `_self_template(MUTANT)` cannot embed (see Gotchas). The partial-match-with-issues case uses the
  existing Cha-on-Phe / aIle-on-Ile edits placed at the C-terminus (design OXT → `template_subset`).

## Gotchas

- New files under `app/lib/` need `git add -f` (generic `lib/` rule in `.gitignore`).
- `tests/` is not a package: end-to-end template tests use the `_run` / `_self_template` helpers of
  `tests/test_local_rebuild.py` (duplicate what you need; `_self_template` fails for 36-mers and longer).
- `tests/test_local_rebuild.py::_self_template(MUTANT)` (seed 11) fails to embed: `MUTANT` cannot be
  used as a template there. `_run` takes `end=` to map a design shorter than the template.
- Do not run pytest in the same tool batch as the edits to the test files: it may start before the
  edits land and report stale failures.
- `fixed_coords()` drives placement, restraints, validation (`template_rmsd`) **and** the fit's
  `kept`: changing it changes all four consistently (plan §1 finding #5, #7).
