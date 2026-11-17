# 3D embedding refactor — status

Plan: [`plan.md`](plan.md) · Index: [`../INDEX.md`](../INDEX.md) · Protocol: [`../README.md`](../README.md)

State: `active` · Last updated: 2026-11-17 (after PR 8)

## Next step

**PR 9: minimisation + validation, A↔B fallbacks** (plan §11 row 9). Mode A stays opt-in (Q19); the
default switch is PR 13.

Read in the plan:

- §2.1 *Key signatures* (`minimize.py`, `validate.py`; `fragments.py`, `graft.py` and
  `modes/local_rebuild.py` are as delivered);
- §4.1 *Pipeline* steps 5–7; §4.6 *Scoring in the full-molecule context* (energy term);
- §4.7 *Hydrogens and final minimisation*; §4.8 *Validation*;
- §5 *Fallback* (B → A once, never chained);
- §12 *Minimisation and validation (PR 9)* and *End-to-end*;
- decisions Q6, Q18, Q20.

Deliverables:

1. `app/lib/embedding/minimize.py`: `minimize_with_position_restraints` (MMFF94/MMFF94s →
   UFF fallback → `minimization_skipped` warning), restrained atoms = every template heavy atom
   (`ResidueUnit.fixed_coords()` of all units). Start from `set_force_field` / `minimize_with_ff` in
   `app/lib/conformer_test.py` (move, do not import). Options: `MinimizationOptions`.
2. `app/lib/embedding/validate.py`: `check_stereo` (wrap `stereo_mismatches`), `check_omegas`,
   `check_clashes` (`clash_factor` warning / `severe_clash_factor` error), `check_template_rmsd`;
   every check recorded in the log; results in `result_ref.validation`.
3. In `modes/local_rebuild.py`:
   - `graft.score_in_context` gets the `energy` term: MMFF of the heavy+H context after
     `context_minimize_steps` with every non-grafted atom fixed (score = energy + 100·clash);
   - after `add_hydrogens_like`, run the restrained minimisation, then validation;
   - on a validation error, retry the fragment once with its next-best candidate (keep the sorted
     candidates per fragment), then apply `on_fragment_failure`; implement `warn` (return the best
     structure, failed checks in `result_ref.validation`, job `warnings`).
4. Mode B → A fallback in `pypept_service._embed_global_restrained` when
   `template.fallback_to_local_rebuild` (replace the `fallback_unavailable` notice; it needs a
   mapping context and `template_rebuild_plan`). Never chain back (`after_local_rebuild`).
5. Tests per plan §12 *Minimisation and validation*; extend `tests/test_local_rebuild.py`.

Done when:

- the new tests pass; the full suite has no new failures (540 tests, the 2 known failures);
- 8FLQ chain P native/mut1/mut3/mut5 in mode A by hand: 0 clashes in the bench metric, kept-atom
  displacement within `restraint_tolerance`, all checks recorded.

## Handoff from the last session

- Done: PR 8 (`b88a677`), decisions Q18–Q20 (plan *Decisions taken during implementation (PR 8)*).
  - `app/lib/embedding/fragments.py`, `graft.py`, `modes/local_rebuild.py` (`run_local_rebuild`,
    `RebuildPlanError`, `FragmentRebuildError`, `add_hydrogens_like`).
  - `pypept_service.generate_conformer_from_template`: mode B body moved unchanged into
    `_embed_global_restrained`; mode A in `_local_rebuild_job`; opt-in via
    `embedding_options_service.template_job_mode`. `report`/`result_ref` gain `pipeline_mode` and
    `local_rebuild`; the log gets `rebuild_plan`, `fragment_result`, `fragment_failure` entries.
  - Tests: `tests/test_fragments.py` 15, `tests/test_local_rebuild.py` 13 (12-mer A6→F end to end:
    kept atoms exactly on the template, faster than mode B on the same job).
- Hand checks, 8FLQ chain P (bench cases, cached template, opt-in, `is_protonated` False and True):
  - native 3.3 s, mut1 4.4 s, mut3 5.9 s, mut5 6.8 s (mode B after PR 6: median 79–106 s); one
    embedding call per fragment, no fallback; backbone RMSD 0.00 (mut3/mut5 0.13: rebuilt dA2/meL18
    backbones); 0 stereo mismatches.
  - native rebuilds only the unobserved tail N33–F34 (one-sided window V31–F34).
  - Remaining clashes before minimisation: bench metric 1 pair (mut1/mut3/mut5, min contact ratio
    0.76–0.81), 9 pairs for mut1 protonated (tail fragment, best of 10 candidates). Short H···H
    contacts (~1.45 Å) in kept residues come from `addCoords`. Both are PR 9 targets.
- Half-done / uncommitted: none.
- Exact next action: start PR 9 with `app/lib/embedding/minimize.py`, moving the force-field helpers
  out of `app/lib/conformer_test.py`.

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
| 7 — template model + rebuild plan | `a13c39e` (mirror `improvement/embedding-pr7-rebuild-plan`) | done (53 tests); report only, no embedding change |
| 7b — chemistry-based residue identity (Q17) | `3d4fa49` (mirror `improvement/embedding-pr7b-chemistry-identity`) | done (+18 tests); report only |
| 8 — fragments + grafting (mode A opt-in) | `b88a677` (mirror `improvement/embedding-pr8-local-rebuild`) | done (+28 tests); opt-in, Q18–Q20 |
| 9 — minimisation + validation, A↔B fallbacks | — | **next** |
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
  - Expected after PR 8: **540 tests**, of which only these 2 fail (they failed before this work):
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
  PR 13; mode A runs only on an explicit `template.template_mode="local_rebuild"` (Q19,
  `template_job_mode`).
- PR 7 (details in plan §2.1 and the *As delivered* notes of §4.2 and §4.4):
  - `FragmentSpec` holds `chains` plus **global** residue indices (monomer index), so windows can span
    chains.
  - `classify_residues` takes `ChainMapping`s and `backbone_by_chain`; `merge_windows` takes `units`.
  - `synthetic_caps` entries are dicts.
  - Residue-name aliases come from an explicit table, not MODRES (dropped by standardisation) or gemmi
    parents (DAL/AIB/MAA → ALA).
  - Extra crosslink status `new`: a link between two fixed atoms that the template lacks rebuilds both
    ends.
  - `blocking` is set only when the plan routes to `local_rebuild`.
  - A missing terminal OXT gives `rebuild_sidechain`.
- PR 7b (Q17, plan §4.2 and §4.4 *As delivered (PR 7b)*):
  - Residue and atom names no longer decide anything. Identity comes from a graph match plus
    stereocentre and planarity checks against the template.
  - The reasons `identity_changed` and `atom_match_failed` are gone. A changed side chain with an
    unchanged backbone class is now `rebuild_sidechain` (`missing_atoms`, `extra_template_atoms`,
    `sidechain_changed`, `stereo_changed`, `geometry_changed`) instead of `rebuild_full`. The anchors are
    the same as before (backbone kept).
  - Non-amino-acid monomers can be `keep`.
  - Cuts are made at link atoms (`n_link`/`c_link`), which replace `n_neighbours`.
  - The template's D/L and the `backbone_cb` anchors use the bond graph, not atom names.
  - `template_mapping_report` always computes the plan. On an exception it sets
    `rebuild_plan: null` + `rebuild_plan_error`, so the mapping report stays usable.

- PR 8 (plan §2.1 *as delivered*, Q18–Q20):
  - Synthetic ACE/NME caps are built from the neighbour's **real** link atoms (C/O/CA, N/CA[/CD]) without
    anchors, not from new atoms: exact acetyl / N-methyl amide for amino acids, and chiral parity kept
    for other links. Cap dicts in the plan gain `atoms` (labels in `to_dict` and warnings).
  - Placement uses an in-house Kabsch (`graft.kabsch_transform`) instead of `AlignMol`; with < 3
    anchors the conformer is only translated back from the centred frame.
  - `score_in_context` takes a `GraftContext` (placed atoms, topological distances, radii) and also
    rejects candidates that invert a stereocentre among the grafted atoms or their neighbours
    (penalty 1e6, `FragmentRebuildError(reason="stereo_mismatch")` if all do). `energy` is `None` until
    PR 9: score = 100·clash + anchor RMSD.
  - Fragments use template-consistent bounds (`template.template_bounds`, skipped with a cis template).
  - Mode A logs a fallback when routed to B, with a `fallback_options` notice (B's resolved
    embedding); the log header and the job's stored `embedding_options` stay mode A's.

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
- Library residue names are not CCD codes: `meA`→`MBI` (its N-methyl carbon is named `CG`), `dA`→`DA0`,
  `dF`→`DBL` (CCD: `DPN`), `Nle`→`NLF`. Many are valid CCD codes of *other* compounds. Never compare
  residue or atom names to decide chemistry (Q17).
- `other`-type monomers (statine, Abz, dehydro residues…) use generic atom names (`C1`…) and have no
  `CA`. The template slot model (`structures._chains_from_pdb`) skips such template residues, so a
  designed monomer there is always rebuilt. `tests/test_rebuild_plan.py::_all_slots` builds slots by
  hand to test the keep path.
- Some caps (`_Me`, `NHEt`) and `NMe24Abz` raise `StopIteration` in pypeptdb `Sequence` when placed where
  their R-groups do not fit. This is a BILN error raised before our code runs, not a plan bug.
- Designed PDB residue numbers are global across chains: chain 2 continues the numbering. The global
  residue index used by the plan = monomer index = residue number − 1.
- In test PDBs, splice altloc lines in place. Appended at the end, gemmi reads them as a second
  residue, and `_residue_index` keeps the first one.
- The architecture doc says jobs expire after 7 days, but `CONFORMER_JOBS_TTL_DAYS` defaults to 30. This
  mismatch predates the refactor and is left alone.
- RDKit holds coordMap atoms exactly only with `useRandomCoords=True` (mode A default): anchor RMSD
  0.000. With the eigenvector start some conformers end ~1 Å off, with or without template bounds.
- The library's Trp names `CD1`/`CD2` the other way round from the CCD (library `CD2` is bonded to
  `NE1`). Graph matching places the atoms right, but name-based metrics (bench `kept_heavy_rmsd`) report
  ~0.19 Å on 8FLQ from Trp23 alone.
- `get_molecule` returns a heavy-only mol; `protonate_romol_for_ph` keeps its heavy order, and
  `AddHs` appends Hs, so the job molecule's first N atoms are the rebuild plan's indices (verified on
  8FLQ native/mut3 and a disulfide peptide). `heavy_atom_frame` raises if this ever breaks.
