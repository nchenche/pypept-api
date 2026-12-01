# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (step 1 done; step 2 next)

## Next step

**Step 2: Feasibility and bounds** (plan §3 row 2; design in plan §2.1 "Feasibility", study F5).

- Goal: turn the segments of step 1 into one distance-bounds matrix that triangle smoothing accepts,
  and an accept hook that fixes mirror images.
- Deliverables in `app/lib/embedding/ss_segments.py`:
  - `segment_bounds(mol, segments, *, tolerance) -> (bounds | None, kept, dropped)`: start from
    `default_bounds(mol)` (`bounds.py`); add segments longest first; for every anchor pair set
    `[d − tol, d + tol]` (merge with `WIDEN_EPS`, relax H···O via `_hbond_hydrogen_pairs` /
    `HBOND_H_O_LOWER`); keep a segment only if `DistanceGeometry.DoTriangleSmoothing` still
    succeeds, else `DroppedSegment(reason="conflict")`. Port `segment_bounds` / `_apply` from
    [`probes/ss_proto.py`](probes/ss_proto.py).
  - `mirror_fix(mol, conf_id, reference)`: an `AcceptCheck` (`schedule.py`) that compares CIP
    codes from 3D with the graph's (`stereo_mismatches` / `graph_stereo` in `validate.py`, or
    `_inverted` from the prototype); more than half inverted → reflect z → −z and re-check;
    any left inverted → reject. Check the `AcceptCheck` signature and return shape first.
  - Tests (extend `tests/test_ss_segments.py`): helix inside a short disulfide loop dropped as
    `conflict` while the outer segments are kept; a mirrored conformer is reflected and accepted;
    a partly inverted conformer is rejected; bounds hold the ideal anchor distances within tol.
- Out of scope: options, `generate_conformer` (step 3), quality report (step 4).
- Done when: new tests pass; full suite 588 + new tests, only the 2 known failures; no change to
  any existing code path.

## Handoff from the last session

- Done: step 1, `f91beeb` (`app/lib/embedding/ss_segments.py` + `tests/test_ss_segments.py`, 15 tests).
  API: `ideal_backbone(phis, psis, chirality=None)` returns per-residue dicts `N, CA, C, O` (+ `CB`
  for `L`/`D`); `find_segments(mol, backbone_by_chain, constraints)` returns `(List[SSSegment],
  List[DroppedSegment])`; segments carry `anchors: Dict[int, Point3D]` and a 1-based `label`
  (`H12-20`) ready for the step-3 notice.
- Half-done / uncommitted: none.
- Exact next action: on `improvement/ss-ideal-segments`, do step 2.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |

## Repository and branches

- Work branch: `improvement/ss-ideal-segments` (created 2026-12-01), branched from `6b1410e` on
  `improvement/conformer-generation-for-longer-peptides` (not merged into `main` yet). Mirror branch
  per step: optional, `improvement/ss-step<n>-<slug>`.
- Step 7: pp-editor (`/home/nche/projects/pp-editor/frontend`), branch to create from
  `improvement/conformer-generation-for-longer-peptides` there.
- Pushed: no.

## Environment and commands

- Interpreter: `/home/nche/.virtualenvs/pypept-api/bin/python`.
- Tests: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`;
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 1: **588 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Study probes: `docs/dev/work/ss-constraints/probes/` (commands in study §7). They need the monomer DB
  (Mongo) for BILN peptides.
- Benchmark (step 5): `scripts/bench_embedding.py`; run legacy and new scenarios in the same sweep
  (host load changes times by ±30%).

## Deviations from the plan

- Step 1: D-proline gets φ = +65° (the plan only states −65° for Pro; mirrored as for every D target).
- Step 1: `SSSegment` / `DroppedSegment` have a `label` property (`H12-20`, 1-based) and
  `SSSegment.length`; residues with unknown chirality use L targets (`get_phi_psi` would return coil).
- Step 1: `find_segments` keeps the prototype's ring split on the CA–C bond only; `ring` drop reasons
  come from step 2 smoothing (`conflict`), so step 1 never emits `ring`.

## Gotchas

- Distance bounds cannot tell a structure from its mirror image (study F5): keep CB anchors and the
  stereo check; never trust a bounds-only result without the CIP comparison.
- After protonation the molecule has **no** conformer; without protonation it keeps a flat 2D one
  (fixed for `legacy` in `98c4db4`). The new path must not read any input conformer.
- `EmbedLog` entries: filter `log.entries` by `type == "embed_call"` / `"notice"` (no `.calls`).
- `.gitignore` has a generic `lib/` rule that matches `app/lib/`: new files there need `git add -f`
  (tracked files are unaffected).
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
