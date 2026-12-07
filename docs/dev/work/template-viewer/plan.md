# Template 3D viewer: setup view, fit comparison, empty-viewer fix — plan

Status: **done** 2026-12-02 (decisions Q1–Q8 from the approved design, Q9 follow-up). Live progress: [`status.md`](status.md).
Epic: OP#450 ([PEP-EDIT](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/450), closed; steps and follow-ups are its children and relations).
Scope: pp-editor `frontend/` (viewer: steps 1, 2, 4, 5); pypept-api (per-residue fit: step 3).
Design: [`docs/superpowers/specs/2026-12-02-template-viewer-design.md`](../../../superpowers/specs/2026-12-02-template-viewer-design.md)
(approved 2026-12-02; this plan follows it).

Problem: the 3D viewer uses one set of switches for two jobs, setting up a template and judging the
result. All template chains are drawn (overload on large templates); the overlay switch and opacity
(5–60%) are hidden in the template side panel; the template can neither be shown solid nor hidden
from the viewer; the fit of the conformer on the template is one RMSD in the log dialog. A template
uploaded before any conformer is not visible at all.

### Decisions

| # | Topic | Decision |
|---|---|---|
| Q1 | Purpose of the comparison | Judge how closely the conformer's atoms sit on the matching template atoms: backbone first, side chains where relevant. **Draw attention to rebuilt/edited residues, show the whole peptide too.** |
| Q2 | Source of the fit numbers | **Backend measures it** (design approach A) with the atom pairs the job used; the viewer only displays it. Browser-side pairing (B) and Mol* superposition (C) rejected (design §Approaches). |
| Q3 | Where the comparison lives | In the existing viewer, not a separate window. A **Peptide / Both / Template** control on the 3D toolbar replaces the "Template overlay" switch; opacity next to it, 5–100%. Default after a template job: **Both**. *Superseded 2026-12-03 (user, pp-editor `5ff5002`): the mode is never switched on job success; the active mode is kept across re-runs, and Both is shown only for the first conformer when no mode was ever chosen. The displayed conformer keeps its fit during a re-run. A newly loaded template (upload, PDB id, library) switches Peptide to Both and is focused even with the camera locked (pp-editor `c781023`).* |
| Q4 | Setup view | Chosen chain(s) only; other chains **hidden** by default ("Show other chains" shows them faint); **all chains** shown until one is chosen. Camera follows the chosen chain. |
| Q5 | Fit colours | Per residue, worse of backbone and side chain: green < 0.5 Å, yellow < 1.5 Å, red ≥ 1.5 Å. |
| Q6 | Edited residues | **Backbone only** (no side-chain pairing). |
| Q7 | Fit scope | First conformer, heavy atoms, delivered frame (no re-alignment), every template pipeline (A, B, fallbacks). New jobs only (no backfill). |
| Q8 | Branches | pypept-api `improvement/template-viewer` (from `development` `b9b7ec1`, holds the design `2df3156`); pp-editor `improvement/template-viewer` from `development` `66307bd`. Merge into `development` at the end. |
| Q9 | Missing terminal OXT (found in step 4 check) | A design whose C-terminal residue sits inside the template chain (e.g. `E-T-F` on 1YCR B17–19) has an OXT the template lacks: `template_subset` → `missing_atoms` → `rebuild_sidechain`, so the identical Phe side chain is rebuilt (up to 1.25 Å off). **Fix: for `missing_atoms`, keep every matched template atom and place only the missing ones.** Backend change, **separate follow-up workstream** (not in template-viewer). Asked 2026-12-02. |

---

## 1. Current state (exploration report)

### Frontend (pp-editor `frontend/src`)

1. **Viewer**: Mol* 4.x. `components/peptide-editor/Viewer3D/Viewer3D.jsx` holds two structures
   through `hooks/useMolstarStructure.js`: the conformer (`pdbRawData`) and the template
   (`templatePdbRawData`, `tagPrefix: 'template'`, uniform colour, per-representation alpha from
   `templateOpacity`). Handles `focusChain` / `focusResidue` (`target: 'main' | 'template'`): template
   residues by `auth_asym_id` / `auth_seq_id` / insertion code, conformer residues by `label_seq_id`.
2. **Template overlay effects** in `Viewer3D.jsx`: load on `templateKey` change (not reloaded when the
   overlay is off, so it stays cached); "active chain" highlight (tag `template:active-chain`,
   cartoon slightly above base opacity); "mapped residues" emphasis (tag `template:mapped`, cartoon +
   line). Both are computed from `templateMappings` (= `scaffoldMappings` when in template mode) and
   are skipped when `templateVisible` is false. **Every chain** of the template is drawn.
3. **Overlay controls** in `components/peptide-editor/PeptideEditorMain.jsx`, inside the template side
   panel (`active3DPanel === 'template'`): "Template overlay" `Switch` (`templateOverlayEnabledRaw`,
   default = template present, localStorage key `MOLSTAR_TEMPLATE_OVERLAY_STORAGE_KEY`), opacity
   `Slider` 5–60% (`templateOverlayOpacityPct`, localStorage), "Lock camera". The viewer gets
   `templatePdbRawData` / `templateVisible` only when `isTemplateMode` and the overlay is on.
4. **Empty-viewer bug**: when `!structureLoading && !structurePDB && !generate3DError` (and not a
   canceled job that had a structure), `PeptideEditorMain.jsx` renders an absolutely positioned,
   **opaque** `Box` (`bgcolor` = background, `zIndex: 1`, full size) with "Click Generate 3D…" over the
   viewer. A template uploaded first is loaded into Mol* (finding #2) but hidden behind it. The camera
   is also only reset for the main structure.
5. **No custom Mol* colour theme** exists (`Viewer3D/molstar/Schemes.js` lists built-in ones;
   `useMolstarStructure.js` uses `ChainIdColorThemeProvider` / `ElementSymbolColorThemeProvider`).
   Per-residue colouring needs a custom theme or overpaint.
6. **Hover**: `hooks/useMolstarSelection.js` reports the hovered conformer residue to the editor as
   `"A-3"` (chain letter, residue number) through `handleMonomerHover`; template hovers are told
   apart through `templateStructure`.
7. **Job result**: `hooks/useConformerJob.js` keeps `result_ref` as `resultRef`; `hooks/useGenerate3D.js`
   exposes `templateWarnings` and `ssQuality` from it (successful jobs only). Job resume restores it.
8. **Log dialog**: `components/output/EmbeddingLog/EmbeddingLogView.jsx` renders entries by `type`
   (`validation`, `ss_quality`, notices…), helpers in `utils/embedLog.js`.

### Backend (pypept-api)

9. **Template job**: `generate_conformer_from_template` (`app/services/pypept_service.py`) builds the
   atom mapping (`build_template_mapping` → `atom_mappings_by_chain`, `mapping_report`), then runs
   mode A (`_local_rebuild_job` → `run_local_rebuild`) or mode B (`_embed_global_restrained`, result
   superposed onto the template frame), with fallbacks A→B and B→A. The final molecule `rd_mol` (with
   hydrogens, template frame) is available just before `if no_hydrogens: rd_mol = Chem.RemoveHs(rd_mol)`
   for every path.
10. **Residue classification** (`app/lib/embedding/rebuild_plan.py`): `template_rebuild_plan(...)` →
    `RebuildPlan` with one `ResidueUnit` per designed residue: `action` (`keep`,
    `rebuild_sidechain`, `rebuild_full`, `unmapped`), `reasons`, `backbone`, `template` (label), and
    **`template_coords`: designed heavy-atom index → template xyz, matched by molecular graph** (not
    by name). `fixed_coords()` gives what mode A keeps. Fragments (`FragmentSpec.residue_indices`,
    `target_residues`) give the rebuilt residues (targets + flanks).
11. The plan is built only when mode A runs or is the fallback: `mapping_context` is `None` for a plain
    mode-B job, so the fit step must build the context and the plan itself in that case.
12. **Reasons** that mean the user changed the residue: `sidechain_changed`, `backbone_type_change`,
    `chirality_change`, `n_methylation_change`, `proline_change`, `stereo_changed`,
    `geometry_changed`, `not_amino_acid` (when not kept). Reasons that mean the template is
    incomplete: `missing_atoms`, `extra_template_atoms`, `partial_backbone`, slot statuses `masked`,
    `unresolved`, `unconstrained`.
13. **Existing fit**: `check_template_rmsd` (`app/lib/embedding/validate.py`, mode A validation): RMSD
    and worst atom over the kept atoms (`fixed_coords`), reported in `validation`.
14. **Result flow**: `generate_conformer_from_template_task` (`app/tasks/conformer_tasks.py`) copies
    `template_warnings`, `pipeline_mode`, `local_rebuild`, `validation`, `warnings` from `report` into
    `result_ref`. The job API returns `result_ref` as is.

## 2. Target design

(Full text: design doc §Design. Summary with code anchors.)

### 2.1 Empty-viewer fix (frontend)

The opaque placeholder (finding #4) renders only when there is neither a conformer nor a template to
show. With a template and no conformer: a small non-blocking caption (no background,
`pointer-events: none`) and the camera focused on the template.

### 2.2 Setup view (frontend)

In `Viewer3D.jsx`, the template representations cover the chosen chains only (enabled
`templateMappings`; all chains while none is enabled). A new prop / setting `showOtherChains`
(default false, localStorage) adds the other chains at the faint opacity. Mapped-run emphasis as
today. `focusChain({ target: 'template' })` when the chosen chain changes.

### 2.3 Per-residue fit (backend)

New module `app/lib/embedding/template_fit.py`:

```python
def template_fit(mol: Chem.Mol, plan: RebuildPlan, *, pipeline_mode: str, conf_id: int = -1) -> Dict[str, Any]
```

- Pairs: `unit.template_coords` (finding #10). Backbone = atoms in `unit.backbone` (N, CA, C, O);
  side chain = the other matched heavy atoms, **only** when the residue is not edited (Q6).
- `edited` = `action != keep` and a reason in the "user changed it" set (finding #12); `rebuilt` = in a
  mode-A fragment (`residue_indices`) when the conformer came from mode A, else `false`.
- Per residue: `chain`, `index`, `label`, `template` (label), `action`, `reasons`, `edited`,
  `rebuilt`, `backbone: {n, rmsd, max}`, `side_chain: {n, rmsd, max} | null`, `worst_atom: {name,
  distance}`; unmapped residues without distances.
- Global: `backbone` / `side_chain` `{n, rmsd, max}` over all pairs, the same over rebuilt or edited
  residues (`focus`), counts per action, `pipeline_mode`, `conf_id`.
- In `generate_conformer_from_template`: build the plan when the job did not (finding #11), call
  `template_fit` before `RemoveHs`, never fail the job on an error (log a warning). Store
  `report["template_fit"]`, add `{"type": "template_fit", ...}` to the embed log. The task copies it
  to `result_ref.template_fit`.

### 2.4 View control (frontend)

A `TemplateViewControl` on the 3D toolbar (shown when a template is loaded): `Peptide | Both |
Template` (toggle button group) and an opacity popover (5–100%). It replaces the "Template overlay"
switch and the slider in the side panel (finding #3); "Lock camera" stays. Before any conformer, the
control shows only "Template". Default after a template job: Both (Q3). Settings remembered in
localStorage (migrating the old overlay key: off → Peptide).

### 2.5 Fit display (frontend)

When `resultRef.template_fit` is present and the view is Both:
- conformer coloured per residue by Q5 bins (custom Mol* colour theme or overpaint: builder's choice;
  finding #5), template grey;
- rebuilt/edited residues: side chains shown (ball-and-stick);
- fit summary next to the control (global backbone / side-chain RMSD; rebuilt/edited residues with the
  worst); click a residue → `focusResidue`;
- hover line per residue (finding #6);
- a "Template fit" section in the log dialog (finding #8);
- without `template_fit`: "Fit not available for this job".

## 3. Steps

| # | Repo | Title | Content | Behaviour change |
|---|---|---|---|---|
| 1 | pp-editor | Empty-viewer fix | §2.1: placeholder condition, non-blocking caption, camera on template-only. Tests: template uploaded with an empty sequence is visible (placeholder absent). | bug fix |
| 2 | pp-editor | Setup view | §2.2: chosen chain(s) only, "Show other chains", all chains until one is chosen, camera focus. Tests on the chain-selection helper and the prop wiring. | UI: other chains hidden by default |
| 3 | pypept-api | Per-residue fit | §2.3: `template_fit.py`, service call for every pipeline, plan built for mode B, report/log/`result_ref`. Unit tests on synthetic plans; service tests (mode A, mode B, edited residue backbone-only, agreement with `validation.template_rmsd` over the kept atoms). | additive (new result field and log entry) |
| 4 | pp-editor | View control | §2.4: `TemplateViewControl` (Peptide/Both/Template, opacity 5–100%), side-panel switch removed, localStorage migration. Tests: modes drive `templateVisible` / main visibility; migration. | UI: control moves to the toolbar |
| 5 | pp-editor | Fit display | §2.5: deviation colouring, side-chain emphasis, summary + focus, hover line, log section, "not available". Fixture: a real job result with `template_fit` (from step 3). | UI: new fit display |

Steps 1–2 do not depend on step 3; step 5 needs steps 3 and 4.

## 4. Test plan

- Backend: `tests/test_template_fit.py` (pure function on hand-built `ResidueUnit`s / a small plan;
  edited → backbone only; unmapped; global numbers), plus service tests through
  `generate_conformer_from_template` in both modes (as the existing template-service tests do).
  Full suite after step 3: 612 + new, only the 2 known failures.
- Frontend: vitest next to the existing tests (`Viewer3D` helpers, `PeptideEditorMain` pieces split
  into testable components, `utils/embedLog.js`). `npm test` baseline: 127 tests, 4 known failures
  (`useConformerJob.test.jsx`).
- Manual check per frontend step in the running app (template with several chains; empty sequence).

## 5. Acceptance criteria

- A template uploaded with an empty sequence is visible.
- With a chain chosen, other template chains are not drawn unless asked.
- After a template job, one toolbar control switches Peptide / Both / Template, and the template can be
  hidden or shown solid.
- In Both, every mapped residue is coloured by its fit, rebuilt/edited residues are emphasised, and the
  summary and hover numbers match `result_ref.template_fit`.
- Mode-A fit over the kept atoms equals `validation.template_rmsd` (test).

## 6. Risks

- **Residue addressing**: the fit is keyed by BILN chain index / residue index; the viewer addresses
  conformer residues by chain letter and `label_seq_id`. Verify the mapping on a multi-chain peptide
  in step 5 (and give `template_fit` the PDB chain/residue labels if needed in step 3).
- **Mol* colouring**: a custom colour theme must be registered once per plugin and survive structure
  reloads; overpaint must be re-applied after reloads. Pick one in step 5 and test reload.
- **Plan cost in mode B**: building the rebuild plan for a mode-B job adds time; measure on a large
  template job in step 3 (the plan already runs for every mode-A job).
- **`PeptideEditorMain.jsx` size** (~3,800 lines, no direct tests): move new UI into small components
  with their own tests, as done for `SSQualityButton`.

## 7. Open questions

None. New questions get the next `Qn` row.
