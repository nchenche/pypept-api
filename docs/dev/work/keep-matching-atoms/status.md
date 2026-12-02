# Keep matching atoms: mode A keeps every matched template atom of an incomplete residue — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `done` · Last updated: 2026-12-02 (closed after step 2)

## Next step

None: the workstream is closed. Left to the user: merge `improvement/keep-matching-atoms` into
`development` (not done, not pushed).

## Handoff from the last session

- Done: step 2 (acceptance, no code change).
  - §5.1 1YCR probe re-run on `4232f43`: same numbers as step 1 (F3 grafts 1 atom, side chain 0.20 Å,
    `kept` n = 27).
  - §5.2 mode-A benchmark: [`bench/comparison.md`](bench/comparison.md) (`kma-before` on `5975394`
    from a temporary worktree, `kma-after` on `4232f43`; 28 template cases × 2 seeds, `A-default`,
    both runs concurrent with `--jobs 8` on 32 cores). 56/56 successes in both; per-case median time
    −18 % to +8 %, no consistent direction (noise). Quality metrics differ on the 4 mut5 cases, whose
    `A1F` edit is a `missing_atoms` residue (template Ala CB now kept), and on L40-mut3 (no such residue:
    run-to-run variation): |Δ| ≤ 0.07 Å on kept-heavy / backbone RMSD (L20-mut5
    backbone 0.322 → 0.255 Å), no stereo mismatch or clash change. The real 8FLQ template has no
    `missing_atoms` residue (identical metrics).
  - §5.3 viewer check by the user 2026-12-02 (Celery worker restarted on this branch): OK.
  - template-viewer status and INDEX row point to this workstream for Q9.
- Half-done / uncommitted: none.
- Exact next action: none (merge on request).

## Progress

| Step | Commits | Result |
|---|---|---|
| Plan | `0f11111` | approved 2026-12-02 |
| 1 Keep matched atoms | `5eb441b` (docs `4232f43`) | 629 tests (623 + 6), only the 2 known failures. 1YCR probe seeds 1–3: F3 grafts 1 atom (OXT) with 19 anchors (was 8 / 12); F3 side-chain RMSD 0.203 / 0.204 / 0.204 Å (was 4.50 / 4.67 / 4.50), max 0.30 Å; `kept` n = 27 (was 20), RMSD 0.213 Å; E1/T2 unchanged |
| 2 Acceptance and close | this commit (`docs(work): keep-matching-atoms closed after step 2`) | plan §5 met: probe unchanged on the final branch; benchmark 56/56 before and after, times within noise ([`bench/comparison.md`](bench/comparison.md)); viewer check OK (user) |

## Repository and branches

- pypept-api: `improvement/keep-matching-atoms`, from `development` (`5975394`). Holds the docs and
  the code of both steps. Not merged into `development`.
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
- Before/after benchmarks: `scripts/bench_embedding.py` imports `app` from its own checkout
  (`REPO = parents[1]`), so `git worktree add /tmp/<dir> <sha>` and running the script from there
  benchmarks the old code; pass `--out` to keep the results here. Its `kept_heavy_atoms` metric
  matches atoms by name, so it does not count newly kept side-chain atoms.
- The Celery worker does not reload code: restart it before a manual check of a backend change.
- `fixed_coords()` drives placement, restraints, validation (`template_rmsd`) **and** the fit's
  `kept`: changing it changes all four consistently (plan §1 finding #5, #7).
