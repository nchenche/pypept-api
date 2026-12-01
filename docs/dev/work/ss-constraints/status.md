# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (step 2 done; step 3 next)

## Next step

**Step 3: Opt-in `ideal_segments`** (plan §3 row 3; design in plan §2.2 "Option" and §2.3 points 1–4;
decisions Q1–Q3, Q5).

- Goal: a no-template job with SS constraints can use the ideal segments, opt-in, with `legacy` unchanged.
- Deliverables:
  - Options (`app/lib/embedding/options.py`, `EmbeddingOptions`): `ss_method` (string enum
    `legacy` | `ideal_segments`, default `legacy`, `modes=("no_template",)`) and advanced
    `ss_bounds_tolerance` (number, Å, default 0.25 = `DEFAULT_BOUNDS_TOLERANCE`, `unit="Å"`). Follow
    the `opt(...)` pattern of the existing fields (e.g. line ~107). Update the schema tests in
    `tests/test_embedding_options.py` / `tests/test_embedding_api.py` if they list fields.
  - `generate_conformer` (`app/services/pypept_service.py`, ~line 1213), branch on
    `emb.ss_method == "ideal_segments"` when `constraints`:
    1. `find_segments(rd_mol, get_backbones(pp_mol, add_chirality=True), constraints)` →
       `segment_bounds(..., tolerance=emb.ss_bounds_tolerance)`; one
       `embed_log.notice("ss_segment_dropped", chain=, code=, residues=seg.label, reason=)` per
       dropped segment (from both calls; `too_short` and `conflict`).
    2. No `preset_backbone_dihedrals`; `coord_maps = kept[0].anchors`; the other kept segments are
       held by the bounds: pass `params_factory` that builds params with `bounds_mat=bm` (see how
       mode C / `global_restrained` does it, and `build_embed_params(..., bounds_mat=, coord_map=)`).
    3. `accept=make_mirror_fix(graph_stereo(rd_mol), embed_log=embed_log)`; keep the size-aware
       timeout (`effective_timeout_s`) and `emb.attempt_schedule`.
    4. No kept segment → plain embedding as with `constraints=None`, plus a notice
       (`ss_no_segment_kept`).
  - Service tests (new `tests/test_ss_ideal_service.py`): SMILES/BILN peptides that need no monomer
    DB (or `fake_db`), Ala-rich 10–20-mers with H, E, capH, and a disulfide; assert no
    `ss_preset` embed call, notices, 0 stereo mismatches, φ/ψ within 5° on kept segments. Check how
    `generate_conformer` can be called without Mongo first (it calls `get_molecule(biln)`).
- Out of scope: `ss_quality` report (step 4), benchmark (step 5), default switch (step 6).
- Done when: new tests pass; full suite 595 + new tests, only the 2 known failures; `legacy`
  output unchanged (`tests/test_ss_preset.py` passes).

## Handoff from the last session

- Done: step 2, `e025332`. In `app/lib/embedding/ss_segments.py`:
  - `segment_bounds(mol, segments, *, tolerance=0.25)` returns `(smoothed bm | None, kept, dropped)`,
    longest first, so `kept[0]` is the largest segment (the coordMap of step 3).
  - `mirror_fix(mol, conf_id, reference=None, *, embed_log=None)` and `make_mirror_fix(reference, embed_log=)`
    (the `AcceptCheck` for `iterative_embed`). It returns `None` to accept, or
    `{"reason": "stereo_inverted", "inverted", "stereocentres", "reflected", "atoms"}`, which
    `schedule._Runner` logs as an `attempt_rejected` notice. A successful reflection logs
    `ss_conformer_reflected`.
  - 7 new tests (22 in `tests/test_ss_segments.py`).
- Half-done / uncommitted: none.
- Exact next action: on `improvement/ss-ideal-segments`, do step 3.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `4fe9765` | approved 2026-12-01 |
| 1 Ideal SS builder | `f91beeb` | done 2026-12-01: 588 tests, 2 known failures |
| 2 Feasibility and bounds | `e025332` | done 2026-12-01: 595 tests, 2 known failures |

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
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01 after step 2: **595 tests, 2 failures**,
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
- Step 2: segments are added to the bounds incrementally (unsmoothed accumulator, one smoothing per
  segment) instead of re-applying all kept segments each time as in the prototype; same result.
- Step 2: `make_mirror_fix` added (the plan's `mirror_fix(mol, conf_id, reference)` does not have the
  `AcceptCheck` signature); `mirror_fix` takes an optional `embed_log` for the reflection notice.
- Step 2: a strand (not a helix) inside a C-x3-C disulfide loop is the conflict test case; a helix
  becomes infeasible from C-x4-C (probe, 2026-12-01).

## Gotchas

- Distance bounds cannot tell a structure from its mirror image (study F5): keep CB anchors and the
  stereo check; never trust a bounds-only result without the CIP comparison.
- After protonation the molecule has **no** conformer; without protonation it keeps a flat 2D one
  (fixed for `legacy` in `98c4db4`). The new path must not read any input conformer.
- `EmbedLog` entries: filter `log.entries` by `type == "embed_call"` / `"notice"` (no `.calls`).
- `.gitignore` has a generic `lib/` rule that matches `app/lib/`: `git add app/lib/...` fails for
  **every** file there, tracked or not, and aborts the whole add. Use `git add -f` (or `git commit -a`
  for tracked files), then check that `git log -1` moved.
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
