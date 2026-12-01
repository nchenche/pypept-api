# Secondary-structure constraints: ideal-geometry segments — status

Plan: [`plan.md`](plan.md) · Study: [`study.md`](study.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-12-01 (plan approved; step 1 next)

## Next step

**Step 1: Ideal SS builder** (plan §3 row 1; design in plan §2.1).

- Goal: a pure geometry module that turns per-residue SS codes into ideal backbone coordinates for
  each `H`/`E` segment.
- Deliverables:
  - `app/lib/embedding/ss_segments.py` with `ideal_backbone` (NeRF, Engh–Huber values in plan §2.1,
    ω = 180°, CB for L and D, Pro φ = −65°) and `find_segments` (maximal runs ≥ 2 residues of one
    code per chain, split at ring entry/exit, `SSSegment` / `DroppedSegment` dataclasses).
  - Port from [`probes/ss_proto.py`](probes/ss_proto.py): `_place`, `ideal_segment`, `segments`,
    `_cb_index`. φ/ψ targets come from `get_phi_psi` / `PHI_PSI_DICT` in `app/lib/conformer.py`.
  - `tests/test_ss_segments.py`: helix O(i)···N(i+4) 3.0–3.1 Å, φ/ψ of the built backbone equal the
    targets, strand rise 3.2–3.4 Å per residue, CB of an ideal L residue gives CIP `S` for Ala
    (D gives `R`), two-chain input, segment split at a disulfide.
- Out of scope: bounds, smoothing, embedding, options (steps 2–3).
- Done when: new tests pass; full suite 573 + new tests, only the 2 known failures; no change to
  any existing code path.

## Handoff from the last session

- Done: study ([`study.md`](study.md), commit `6b1410e`); plan approved with decisions Q1–Q7.
- Half-done / uncommitted: none after the plan commit.
- Exact next action: on branch `improvement/ss-ideal-segments` (already created; holds the plan commit), do step 1.

## Progress

| Step | Commits | Result |
|---|---|---|
| Study | `98c4db4` (flat-2D preset fix), `6b1410e` (study) | done |
| Plan | `docs(work): plan ss-constraints` (first commit on `improvement/ss-ideal-segments`) | approved 2026-12-01 |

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
  read the counts from the junit XML (output is noisy). Baseline 2026-12-01: **573 tests, 2 failures**,
  both known: `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
  `::test_stereo_apply_threonine_two_centers`.
- Study probes: `docs/dev/work/ss-constraints/probes/` (commands in study §7). They need the monomer DB
  (Mongo) for BILN peptides.
- Benchmark (step 5): `scripts/bench_embedding.py`; run legacy and new scenarios in the same sweep
  (host load changes times by ±30%).

## Deviations from the plan

- none

## Gotchas

- Distance bounds cannot tell a structure from its mirror image (study F5): keep CB anchors and the
  stereo check; never trust a bounds-only result without the CIP comparison.
- After protonation the molecule has **no** conformer; without protonation it keeps a flat 2D one
  (fixed for `legacy` in `98c4db4`). The new path must not read any input conformer.
- `EmbedLog` entries: filter `log.entries` by `type == "embed_call"` / `"notice"` (no `.calls`).
- `generate_conformer` receives `constraints` as one string per chain (`constraints[chain_idx]`).
