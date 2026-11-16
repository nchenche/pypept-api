# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-16 (after PR 6 + session-workflow setup)

## Next step

**PR 7: template full-residue model and rebuild plan** (plan §11 row 7). This PR adds a report only, with
**no embedding change**.

Read in the plan:

- §2.1 *Key signatures* (`template_model.py`, `rebuild_plan.py`);
- §4.1 *Pipeline* (routing to mode B);
- §4.2 *Residue classification*;
- §4.3 *Windows and merging*;
- §4.4 *Fragment extraction and capping* (boundary atoms only; extraction itself is PR 8);
- §4.5 *Anchor sets*;
- §8 *API changes* (the `template_mapping_report` row);
- decisions Q4, Q5 and Q7.

Deliverables:

1. `app/lib/embedding/template_model.py`
   - `TemplateResidue` and `extract_slot_residues(pdb_text, chain_id, slots)`. They read **all heavy
     atoms** and resolve altlocs (highest occupancy, then first).
   - Reuse the gemmi/PDB helpers in `app/services/structures.py`: `resolve_slot_slice`,
     `_load_pdb_text`, `parse_pdb_file`. Today `extract_slot_backbones` reads N/CA/C/O only.
   - `match_residue_atoms(design, design_atom_idx, tmpl)` matches by name first, then by element and
     graph (RDKit substructure on heavy atoms).
2. `app/lib/embedding/rebuild_plan.py`
   - `ResidueAction`, `ResidueUnit`, `FragmentSpec`, `CrosslinkInfo`.
   - `classify_residues` assigns keep / rebuild_sidechain / rebuild_full / unmapped. It uses:
     - residue identity vs the template resname (MODRES normalised);
     - chirality;
     - backbone class (N-methyl, Pro, D/L, β/γ);
     - atom completeness;
     - masked or unresolved slots.
   - `build_windows(units, flank_size, circular_chains=)` builds one-sided windows for tails (Q4).
   - `merge_windows` merges on overlap or a gap of at most one residue.
   - Boundary atoms:
     - N-side: C, O, CA;
     - C-side: N, CA, plus Pro CD or the N-methyl carbon (Q5).
   - Synthetic-cap fallback is recorded.
   - Crosslinks are anchored or merged when present in the template. A new crosslink absent from the
     template makes the job fail with an explicit message (Q7).
   - `select_anchors` supports `backbone`, `backbone_cb` and `flank_heavy`. The edited residue's own
     backbone is mapped only when `backbone_unchanged`.
   - Route to mode B when the rebuild fraction is above `template.max_rebuild_fraction` (0.6) or a
     whole chain is unmapped (Q4).
3. `template_mapping_report` (`app/services/pypept_service.py`) adds a `rebuild_plan` key. Existing keys
   are unchanged; the `preflight` key already exists.
4. Tests in `tests/test_rebuild_plan.py` and `tests/test_template_model.py`, as described in plan §12:
   - classification;
   - windows and merging;
   - boundary atoms, including Pro and N-methyl;
   - anchors;
   - crosslinks;
   - routing;
   - altlocs.
5. Update §1.3 / §4 in the plan if the code deviates. Update `docs/architecture-and-lifecycle.md` (the
   mapping report section).

Out of scope: fragment extraction and embedding, grafting (PR 8), minimisation (PR 9), frontend.

Done when:

- the new tests pass;
- the full suite has no new failures (baseline below);
- 8FLQ chain P and one synthetic edited template give a sensible `rebuild_plan`, checked by hand through
  the service function.

## Handoff from the last session

- Done:
  - PR 6 and the after-PR 6 benchmark, committed.
  - The workstream workflow was set up: the docs moved to `docs/dev/work/embedding-refactor/`, and this
    status file and the prompts `/work-new`, `/work-next` and `/work-handoff` were added (`96b67ff`).
  - pp-editor (root and `frontend/`) got `.github/copilot-instructions.md` files pointing here.
- Half-done / uncommitted: none.
- Exact next action: start PR 7 by creating `app/lib/embedding/template_model.py`. Start from
  `extract_slot_backbones` in `app/services/structures.py`. Mirror branch when done:
  `improvement/embedding-pr7-rebuild-plan`.

## Progress

| PR | Commits (branch `improvement/conformer-generation-for-longer-peptides`) | Result |
|---|---|---|
| Plan | `498d2bf` | approved (rounds 1–3) |
| 1 — capabilities + pin | `188a021` | done (10 tests) |
| 1b — `pypept-db` RDKit floor | not started (separate repo `/home/nche/projects/pypept-db`) | verified safe (Q15) |
| 2 — benchmark harness + baseline | `1d66270`, `6704d87`; results `88db06d` | done; [`bench/baseline-2026-11-13.md`](bench/baseline-2026-11-13.md) |
| 2b — centre template coordMap | `a666be8` (mirror `improvement/embedding-pr2b-center-coordmap`) | done; 8FLQ 0/2 → 4/4 successes |
| 3 — options + factory + legacy adapter | `9583229` (mirror `improvement/embedding-pr3-options`) | done (42 tests); full suite 369, only the 2 known failures |
| 4 — failure tracking + log storage | `4b3e258`, `0764f71` (Q16) (mirror `improvement/embedding-pr4-failure-tracking`) | done (29 tests); service output bit-identical to PR 3 |
| 5 — options and log endpoints | `2982ae0` (mirror `improvement/embedding-pr5-api`) | done (21 tests); README and architecture doc updated |
| 6 — mode B + size-aware timeouts | `2cea8ac`, `ff1341b`, `1cb2d73`, `21d7b9b`, `0755cfa` (mirror `improvement/embedding-pr6-mode-b`) | done (27 tests); [`bench/comparison-pr6.md`](bench/comparison-pr6.md) |
| 7 — template model + rebuild plan | — | **next** |
| 8 — fragments + grafting (mode A opt-in) | — | |
| 9 — minimisation + validation, A↔B fallbacks | — | |
| 10–12 — frontend (pp-editor) | — | |
| 13 — "after" benchmark, `local_rebuild` default | — | |
| 14 — cleanup of `conformer.py` | — | |

### Benchmark after PR 6

See the [comparison](bench/comparison-pr6.md). Successes are counted over 3 seeds per case, on the same
machine and parallel load as the baseline.

| Case group | Baseline | After PR 6 |
|---|---|---|
| 40-mers, no template (size-aware timeout, Q16) | 0/12 | **12/12**, median 314–465 s |
| 8FLQ chain P, template (centring + mode B) | 0/12 | **12/12**, median 79–106 s |
| 8FLQ chain P, no template | 12/12, median 108–1291 s | 12/12, median 57–83 s |
| 30-mers, no template | 12/12 | 12/12, mixed timing |
| Synthetic 30-mer templates | 18/18 | 17/18 |
| Synthetic 40-mer templates (20-residue disulfide loop) | 1/18 | 9/18 |

Every successful template result has 0 stereo mismatches. The remaining failures are the synthetic 40-mer
templates:

- **Native templates:** no attempt finishes within the ~134 s per-call timeout.
- **Edited templates:** every embedded structure has a wrong stereocentre and is rejected.

Mode A (PRs 7–9) targets these cases.

Baseline highlights: [`bench/baseline-2026-11-13.md`](bench/baseline-2026-11-13.md). Two of them matter
for mode A:

- Unchanged residues end up with side chains 0.9–2.7 Å from the template, because only the backbone is
  restrained.
- Building a self-template for a 40-mer takes up to 22 min. These templates are cached.

## Repository and branches

- Work branch: `improvement/conformer-generation-for-longer-peptides`. All PRs are committed on it in
  order.
- After each PR, mirror the head to `improvement/embedding-pr<N>-<slug>`:
  `git branch -f improvement/embedding-pr7-rebuild-plan HEAD`.
- Nothing is pushed. Do not push without asking.
- Frontend (PRs 10–12):
  - Root project: `/home/nche/projects/pp-editor` (the git root).
  - Frontend work: `/home/nche/projects/pp-editor/frontend` (React 18, Vite, MUI 6, react-hook-form,
    progress by Mongo polling; `npm test`, `npm run lint`).
  - Both folders have a `.github/copilot-instructions.md` that points back to this workstream.
  - pp-editor is currently checked out on a branch that is also called
    `improvement/conformer-generation-for-longer-peptides`. Its head `a0201dd` ("pre-flight mapping check
    and template notes") is earlier template work, not part of this plan. Before PR 10, ask the user
    whether to build on that branch or create a new one.
- Related unmerged branches: see the plan, *Related unmerged branches*.

## Environment and commands

- Interpreter: `/home/nche/.virtualenvs/pypept-api/bin/python` (Python 3.10.12, RDKit 2025.09.1).
- Tests:
  `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`.
  - The output is noisy with Mongo logs, so read the counts from the junit XML.
  - Expected after PR 6: **441 tests**, of which only these 2 fail (they failed before this work):
    `tests/test_molecule_stereo_endpoints.py::test_stereo_analyze_and_apply_alanine` and
    `::test_stereo_apply_threonine_two_centers`.
- Local Mongo at `localhost:27017`, db `pepedit`, holding the monomer library. `tests/test_template_mode_b.py`
  needs it. Monomer symbols include `dA`…, `meA`…, `Nle`, `Aib`.
- Mongo fake for unit tests: the `fake_db` fixture in `tests/conftest.py`.
- Benchmark: `scripts/bench_embedding.py {list,run,report,compare}`.
  - Results are written to `docs/dev/work/embedding-refactor/bench/`.
  - Cache at `~/.cache/pepedit-bench`: templates (40-mer self-templates already built) and runs.
  - `--embed-params` defaults to null. The baseline used `{"use_random_coords": true, "timeout": 50}`.

## Deviations from the plan

- PR 3:
  - `set_parameters` / `update_parameters` were **removed** rather than wrapped (no other user).
  - `assign_chirality_geometric`, `embed_from_scaffold_mappings` and the demo code run at import were
    also removed early (Q11 verified).
  - A `num_conformers` option carries the legacy `num_confs`.
  - The legacy `track_failures` / `verbose` keys are reported as notices and ignored.
- PR 4: `debug_max_calls` default lowered from 200 to 20, because each single-iteration call is a full
  attempt: about 15 s for a 20-mer and 38 s for a 30-mer.
- PR 6: mode B sets `enforce_chirality=False` and checks stereo after embedding instead
  (`template.reject_stereo_mismatch=True`, `validate.py`). RDKit enforcement made long restrained jobs fail
  on `CHECK_CHIRAL_CENTERS2`.
- PR 6: coordMap stays the default `restraint_mode`. `bounds_tolerance` gives an RMSD of about
  1.3–1.6 Å, because its bounds are soft and mirror-symmetric.
- `embedding_options_service.ENDPOINT_MODES` maps the template endpoint to `global_restrained` until
  PR 8/13.

## Gotchas

- `.gitignore` has a `lib/` rule, so new files under `app/lib/` need `git add -f`.
- `EmbedParameters` cannot be deep-copied. `build_embed_params` is the **only** place that creates one;
  a test enforces this.
- `build_embed_params` raises if `timeout_s` is None and no explicit `timeout_s=` is given. Use
  `effective_timeout_s(emb, n_atoms)`.
- `GetFailureCounts()` resets on every call. An impossible coordMap returns -1 with zero counts; this is
  recorded as `BOUNDS_INCONSISTENT`.
- `GetMoleculeBoundsMatrix` always forces trans amides; it has no `forceTransAmides` argument.
- `schedule.py` keeps the legacy random-draw order. Per attempt it draws one `random.sample` per map,
  then one `random.randrange` for the seed. Do not reorder these draws.
- `embedFragmentsSeparately = not(n_fragments > 1)` is a preserved quirk.
- Template coordinates can sit far from the origin (8FLQ: about 190 Å). Always centre them
  (`center_coord_maps`) and realign the result.
- Progress events keep the legacy `mode` key (`coordmap`/`no_coordmap`). The new pipeline mode is in
  `pipeline_mode`.
- Result file names from the benchmark use the host date when the run ends.
- Running `cat >>` in bash in parallel with the edit tool once corrupted a file. Check the file after
  mixed edits.
- The architecture doc says jobs expire after 7 days, but `CONFORMER_JOBS_TTL_DAYS` defaults to 30. This
  mismatch predates the refactor and is left alone.
