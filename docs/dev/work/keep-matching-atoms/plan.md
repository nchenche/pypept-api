# Keep matching atoms: mode A keeps every matched template atom of an incomplete residue — plan

Status: **done** 2026-12-02 (approved 2026-12-02, decision round 1; closed after step 2). Live progress: [`status.md`](status.md).
Epic: OP#456 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/456), closed; steps and follow-ups are its children and relations).
Scope: pypept-api only (`app/lib/embedding/rebuild_plan.py`, tests). No frontend change.
Origin: [template-viewer plan Q9](../template-viewer/plan.md) (follow-up found in its step 4 check).

Problem: in local rebuild (mode A), a residue whose template lacks some designed atoms is classified
`rebuild_sidechain` with reason `missing_atoms`, and mode A then keeps **only its backbone**: the whole
side chain is embedded again, even the atoms the template has. The common case is a design whose
C-terminal residue sits inside the template chain: the design has an OXT that the template residue
lacks, so an identical side chain is rebuilt. On 1YCR `E-T-F` (template chain B 17–22), Phe3 is
rebuilt; the delivered job `207cc604-…` had CZ 1.25 Å off, and the probe below gives a side-chain
RMSD of 4.5–4.7 Å (CZ up to 6.7 Å) on 3 seeds. The template fit (template-viewer step 3) shows it
yellow/red although nothing about the side chain changed.

### Decisions

| # | Topic | Decision |
|---|---|---|
| Q1 | Which `rebuild_sidechain` residues keep their matched atoms | **`missing_atoms` only** (atom match `template_subset`: the template lacks designed atoms). `extra_template_atoms` (`design_subset`) and `sidechain_changed` (`failed`) are unchanged. Asked 2026-12-02. |
| Q2 | `template_subset` match that also has geometry issues (stereo / hybridisation) | **Backbone only, as today, and add the issue reasons** (`stereo_changed` / `geometry_changed`) after `missing_atoms`. Today the issues are ignored in the reasons. Asked 2026-12-02. |
| Q3 | Rebuild-fraction routing (`max_rebuild_fraction`) | **Unchanged**: a `missing_atoms` residue is still a target and still counts. Asked 2026-12-02. |
| Q4 | Mode B (`global_restrained`) | **Out of scope**: it anchors only the backbone `position_map` of the mapping, for every residue. Asked 2026-12-02. |

---

## 1. Current state (exploration report)

Call graph (mode A, `generate_conformer_from_template` in `app/services/pypept_service.py`):

```
build_template_mapping → _local_rebuild_job → build_rebuild_plan (rebuild_plan.py)
  classify_residues → _classify_mapped → match_residue (template_model.py) → _set(action, reasons, coords)
  find_crosslinks / apply_new_crosslinks      (use ResidueUnit.fixed_coords)
  build_windows → merge_windows → assign_boundaries → attach_crosslinks
  select_anchors                              (spec.anchors: design idx → template xyz)
→ run_local_rebuild (modes/local_rebuild.py)
  fixed atoms + restraints = ∪ unit.fixed_coords()
  per fragment: extract_fragment (anchors → coordMap) → embed → place_candidates → score_in_context
                → graft(graft_atoms_for = target residue atoms − spec.anchors − caps)
  minimize_with_position_restraints(restrained) → validate (check_template_rmsd(restrained))
→ template_fit (template_fit.py): per-residue fit on unit.template_coords; `kept` on unit.fixed_coords()
```

Findings:

1. `match_residue` (`app/lib/embedding/template_model.py`) pairs the designed residue's heavy atoms
   with template atoms by element graph: `full`, `template_subset` (template lacks designed atoms),
   `design_subset` (template has extra atoms), `failed`. It returns `coords` for every matched atom
   and `issues` (`stereo_mismatch`, `hybridization_mismatch`) only for atoms whose heavy neighbours
   are all matched. A template OXT absent from the design is ignored; a design OXT absent from the
   template makes the match `template_subset`.
2. `_classify_mapped` (`rebuild_plan.py`): `full` without issues → `keep`; `full` with issues →
   `rebuild_sidechain` with the issue reasons; any other method → `rebuild_sidechain` with
   `SIDECHAIN_REASONS[method]` only, **issues ignored** (Q2). `template_coords` always holds every
   matched atom (plus the validated slot backbone).
3. `ResidueUnit.fixed_coords()` returns every matched atom for `keep`, **only N/CA/C/O** for a
   rebuilt residue whose backbone is unchanged, nothing otherwise. This is the root cause.
4. `select_anchors` anchors, for a target residue, only its backbone (when unchanged); for flank
   residues the backbone (+CB / every heavy atom with `anchor_atom_set`). `add()` filters through
   `fixed_coords()`, so atoms outside it are never anchors.
5. `run_local_rebuild` places and restrains every `fixed_coords()` atom; `graft_atoms_for` grafts the
   target residue atoms minus `spec.anchors`. So an atom that is both fixed and anchored is kept, and
   the fragment embedding sees it in the coordMap (`extract_fragment`: every anchor in the window).
   Side-chain anchors already work (`flank_heavy`).
6. `find_crosslinks` measures links from the nearest **fixed** atom of each end; `apply_new_crosslinks`
   rebuilds both ends of a `new` link (both crossing atoms fixed, not bonded in the template) but only
   touches `keep` units. Once side-chain atoms of a `missing_atoms` residue are fixed, a crossing atom
   can be fixed in a non-`keep` unit: that end must be released too, else the link cannot close.
7. `template_fit`: `kept` = distances over `fixed_coords()` (equals `validation.template_rmsd` in
   mode A); per-residue side chain measured on `template_coords` unless the residue is edited
   (`EDIT_REASONS` includes `stereo_changed`, `geometry_changed`; a residue type differing from the
   template's counts as edited, e.g. Ala→Phe).
8. Mode B (`_embed_global_restrained`) uses the mapping's backbone `position_map` only: not affected.
9. Tests that pin the current behaviour: `tests/test_local_rebuild.py::test_ala_to_phe_rebuilds_one_fragment_and_keeps_the_rest`
   (`grafted_atoms == 7`, the Phe side chain including CB; template Ala has CB),
   `tests/test_rebuild_plan.py::test_classification_of_edited_residue` (reasons for F/Abu),
   `::test_backbone_only_template_rebuilds_side_chains` (only backbone matched: unchanged).
10. Evidence: [`probe_1ycr.py`](probe_1ycr.py) runs the 1YCR job (template `b527c552-…`, local DB)
    on seeds 1–3. Baseline 2026-12-02: plan `E1 keep, T2 keep, F3 rebuild_sidechain [missing_atoms]`,
    fragment F1 grafts 8 atoms (7 side chain + OXT) with 12 anchors; F3 side-chain RMSD 4.50 / 4.67 /
    4.50 Å, CZ 6.7 Å; `kept` n = 20.

## 2. Target design

All in `app/lib/embedding/rebuild_plan.py`.

- `ResidueUnit` gains `keep_matched: bool = False`: the unit is rebuilt but keeps every matched
  template atom; only the unmatched atoms are placed. Reported in `to_dict()` (with `n_fixed_atoms`).
- `_classify_mapped`, non-`full` branch:
  - `template_subset` **without** issues → `rebuild_sidechain`, `["missing_atoms"]`, `keep_matched=True`;
  - `template_subset` **with** issues → `rebuild_sidechain`, `["missing_atoms", <issue reasons sorted>]`,
    `keep_matched=False` (Q2);
  - `design_subset` / `failed`: unchanged (Q1).
- `fixed_coords()`: `keep` or `keep_matched` → every matched atom (`template_coords`); otherwise as today.
- `select_anchors`: a target with `keep_matched` anchors every fixed atom (`u.atom_indices`
  through `add()`), else its backbone as today. Docstring updated.
- `apply_new_crosslinks`: also acts on `keep_matched` units. Crossing atom in the backbone →
  `rebuild_full`, `backbone_unchanged=False`; else `keep_matched=False` (side chain rebuilt as
  before). Reason `new_crosslink` appended as today.
- No code change in `run_local_rebuild`, `graft.py`, `fragments.py`, `template_fit.py`: they follow
  `fixed_coords()` and `spec.anchors` (findings #5, #7). Docstrings that say "backbone of a rebuilt
  residue" are updated (`fixed_coords`, `select_anchors`, `template_fit` `kept`).
- Routing unchanged (Q3): `is_target` stays true for `keep_matched` units.

Behaviour visible to clients: fewer grafted atoms and more anchors per fragment; `rebuild_plan`
residues gain `keep_matched` / `n_fixed_atoms`; `template_fit.kept` and `validation.template_rmsd`
cover more atoms; a `template_subset` residue with geometry issues gains issue reasons (and is then
"edited" in the fit, finding #7).

## 3. Steps

| # | Repo | Title | Content | Behaviour change |
|---|---|---|---|---|
| 1 | pypept-api | Keep matched atoms of `missing_atoms` residues | §2 in `rebuild_plan.py`; tests §4; docstrings; update the Ala→Phe expectation (`grafted_atoms` 7 → 6: CB kept) | Mode A: `missing_atoms` residues keep every matched template atom; partial matches with issues gain issue reasons |
| 2 | pypept-api (+ user check in pp-editor) | Acceptance and close | Run [`probe_1ycr.py`](probe_1ycr.py) and the mode-A benchmark (§5); user checks the 1YCR job in the viewer (F3 green); close the workstream, update the template-viewer Q9 pointer | none (measurement only) |

## 4. Test plan

`tests/test_rebuild_plan.py` (plan level, self template, monomer DB needed):

- C-terminal OXT: template `A-K-L-A-E-F-L-K-A-F-E-K` (12-mer), design `A-K-L-A-E-F` mapped on 1–6:
  F6 is `rebuild_sidechain`, `["missing_atoms"]`, `keep_matched`, `atoms_without_template == ["OXT"]`,
  and the fragment anchors include every F6 side-chain atom (`F6:CB` … `F6:CZ`).
- Ala→Phe edit (`test_classification_of_edited_residue`, F): `F4:CB` now an anchor; Abu: CB anchored.
- `template_subset` with a geometry issue (find or build a case where the matched part contradicts
  the design and the design has an extra atom): reasons `["missing_atoms", "<issue reason>"]`, not
  `keep_matched`, backbone-only anchors.
- Backbone-only template: unchanged (only the backbone is matched).

Unit level (no DB, synthetic `ResidueUnit`s like `tests/test_template_fit.py::_unit`):

- `fixed_coords()` for `keep_matched` returns all matched atoms; for other `rebuild_sidechain`, backbone only.
- `apply_new_crosslinks` releases a `keep_matched` end (side-chain atom → `keep_matched=False`;
  backbone atom → `rebuild_full`).

`tests/test_local_rebuild.py` (end to end, mode A):

- Ala→Phe: `grafted_atoms == 6`; F6 CB within the restraint tolerance of the template CB.
- C-terminal OXT case above: one fragment grafting 1 atom (OXT); F6 side chain within 0.3 + 0.1 Å
  of the template; validation passes.
- `test_template_fit_mode_a_matches_the_validation_rmsd` still holds (`kept` = `template_rmsd` set).

Full suite: `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests --junitxml=/tmp/junit.xml -q`.

## 5. Benchmarks / acceptance criteria

1. 1YCR `E-T-F` ([`probe_1ycr.py`](probe_1ycr.py), seeds 1–3): F3 grafts 1 atom (OXT); F3 side-chain
   RMSD < 0.4 Å (baseline 4.5–4.7 Å); E1/T2 unchanged; `kept` n = 27 (20 + 7 F3 side-chain atoms).
2. Mode-A benchmark, no regression in success rate or wall time:
   `python scripts/bench_embedding.py run --label kma-after --filter tpl --scenarios A-default --seeds 2`
   compared (`compare`) with a `kma-before` run on `development`; results under `bench/`.
3. Manual (user): the 1YCR job re-run in pp-editor shows F3 green in the Both view.

## 6. Risks

- **Anchored partial side chain the embedder cannot complete** (e.g. a missing ring atom whose
  neighbours are fixed in a strained template geometry): the fragment fails to embed. Mitigation:
  `planarize_trigonal_anchors` already flattens anchored sp2 centres; step-1 tests and the
  benchmark cover it; the fallback is `on_fragment_failure`.
- **Ambiguous partial matches** (template Val → design Ile; Ser → Thr): which branch gets which
  template atom. `match_residue` checks stereocentres whose neighbours are all matched and prefers
  name agreement; a centre with an unmatched neighbour (Thr CB from Ser) is left to the embedding,
  and grafting rejects stereo inversions.
- **Crosslink status shifts**: with more fixed atoms, `find_crosslinks` measures from closer atoms,
  so a link could move between `compatible` / `new` / `incompatible`. `new` is handled (§2); a flip to
  `incompatible` would block a job that ran before. Check with the crosslink tests in
  `tests/test_rebuild_plan.py` (disulfide / lactam cases).
- Ala→Phe-type edits keep the template CB: the position the backbone implies, low risk.

## 7. Open questions

None after round 1.
