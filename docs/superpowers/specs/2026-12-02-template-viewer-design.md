# Template 3D viewer: setup view, fit comparison, empty-viewer fix — design

Date: 2026-12-02 · Repos: pypept-api (fit measurement) and pp-editor `frontend/` (viewer).
Status: draft for approval.

## Intent

Templates are hard to work with in the 3D viewer, which uses one set of switches for two jobs:

1. **Setting up a template**: choosing the chain to thread the peptide on and seeing which residues
   map.
2. **Judging the result**: after a conformer is generated on the template, the user wants to judge
   the superposition: how closely the conformer's atoms sit on the matching template atoms. Backbone
   first, then side chains where relevant. Attention should go to the **rebuilt and edited
   residues**, with the **whole peptide** still shown.

Today:
- Every template chain is drawn, and the chosen chain and mapped residues are only slightly stronger
  (visual overload on large templates).
- The "Template overlay" switch and the opacity slider are in the template side panel, not on the
  viewer. Opacity is limited to 5–60%, so the template can never be shown solid, and the slider
  cannot hide it.
- The backend reports one RMSD and the worst atom (local rebuild only), seen only in the log dialog.
- **Bug**: with an empty sequence, a template uploaded first is not visible. Cause (from the code):
  when no conformer exists, `PeptideEditorMain.jsx` draws an opaque full-size "Click Generate 3D…"
  layer (`zIndex: 1`) over the viewer, so the template is loaded in Mol* but hidden.

## Goals

- G1. A template uploaded before any conformer is visible.
- G2. While setting up, the viewer shows the chosen chain(s) and mapped residues clearly, without
  the other chains in the way.
- G3. After generating on a template, the user can switch between peptide, both, and template with
  one visible control.
- G4. In "both", the fit is readable per residue (colour) and as numbers (summary, hover), with
  rebuilt and edited residues emphasised.
- G5. The fit numbers come from the backend's own atom pairing, so they agree with the log, the API
  and the benchmark.

## Non-goals

- A separate window or dialog for the 3D comparison (it would duplicate the viewer and move the
  comparison away from the editor).
- Re-aligning the structures (Mol* superposition tools): the conformer is already in the template
  frame, and re-alignment would change what is being judged.
- Changing the embedding (modes A and B), the mapping UI in the sequence panel, or the job history
  panel.
- Fit for jobs run before this change (no backfill).

## Anti-goals (a failure even if it works)

- More switches than today, or a viewer state the user cannot read at a glance.
- Fit numbers in the viewer that differ from the backend's (log, `validation.template_rmsd`).
- Any change to the coordinates of the conformer or the template for display.

## Constraints

- Mol* 4.x (`molstar`), existing hooks: `useMolstarStructure` (main and `template` structures,
  per-representation alpha, tags), `useMolstarSelection`, the `focusChain` / `focusResidue`
  handles of `Viewer3D.jsx`.
- Template residues are addressed by PDB author numbering (`auth_asym_id`, `auth_seq_id`, insertion
  code), conformer residues by `label_seq_id` (existing code in `Viewer3D.jsx`).
- Template jobs: `generate_conformer_from_template` (`app/services/pypept_service.py`) fills a
  `report` dict; `generate_conformer_from_template_task` copies chosen keys into `result_ref`
  (`app/tasks/conformer_tasks.py`); pp-editor reads `result_ref` through `useConformerJob` /
  `useGenerate3D` (`resultRef`).
- Mode A grafts kept residues from the template and rebuilds target residues plus flanks; mode B
  embeds the whole peptide with template restraints and superposes the result onto the template
  frame. Mode A can fall back to B and vice versa.
- Backend tests: 612, 2 known failures. Frontend `npm test`: 127, 4 known failures
  (`useConformerJob.test.jsx`).

## Approaches considered (for the fit numbers)

| | Approach | Trade-off |
|---|---|---|
| **A (chosen)** | **The backend measures the fit** with the exact atom pairs it used (mapping/anchors), per residue, and returns it in the job result. The viewer only displays it. | Exact pairing, including non-standard monomers, D-residues and renamed atoms; one source of numbers. Backend and frontend work; only new jobs. |
| B | The browser compares the two PDB files, pairing atoms by name through the residue mapping. | Frontend only, works on old jobs; fragile for non-standard and edited residues; duplicates logic; numbers can differ from the backend's. |
| C | Mol* superposition / RMSD tools. | Re-aligns by sequence and gives one global RMSD: changes the frame being judged, nothing per residue. Dropped. |

The user chose A (2026-12-02).

## Design

### 1. Empty-viewer bug (frontend, independent)

- The opaque placeholder is shown only when there is neither a conformer nor a template to show.
- With a template and no conformer, the viewer shows the template (setup view, part 2) and the
  "Generate 3D" hint becomes a small non-blocking caption (no background, `pointer-events: none`).
- The camera focuses on the template when it is the only structure loaded (today the camera follows
  the main structure).
- Test: empty sequence + template upload → template representations present and the placeholder
  layer absent.

### 2. Setup view (frontend)

Applies whenever a template is loaded, before and after generating:

- **Chosen chain(s)** (enabled `scaffoldMappings`): cartoon at a readable opacity; mapped residue
  runs coloured as today.
- **Other chains**: hidden by default; a "Show other chains" option (faint, as today) in the
  template controls. The choice is remembered (localStorage, like the overlay settings).
- Before any chain is chosen (multi-chain template, no enabled mapping yet), all chains are shown
  at the readable opacity, so the user can pick one.
- When the chosen chain changes, the camera focuses on it (`focusChain`, target `template`).

### 3. Per-residue fit (backend)

A new function, e.g. `template_fit(...)` in `app/lib/embedding/` (next to `validate.py`), called by
`generate_conformer_from_template` on the final conformer, for whichever mode produced it (A, B, or
a fallback), before hydrogens are removed. No re-alignment: distances are measured in the delivered
frame (template frame).

- **Atom pairs**: the pairs the job used. Backbone N, CA, C, O from the residue mapping
  (`AtomMapping` / template coordinates). Side-chain heavy atoms only for residues whose monomer
  is the template's (not edited), paired by template atom name, as the mapping does. Heavy atoms only.
- **Per residue** (BILN chain index + residue index, residue label, template chain/resid/icode):
  - `edited`: the residue differs from the template residue (mutation, non-canonical, D-form,
    N-methyl…);
  - `rebuilt`: inside a mode-A rebuilt fragment (target or flank); `false` for mode B;
  - `backbone`: `{n, rmsd, max}`; `side_chain`: `{n, rmsd, max}` or `null`;
  - `worst_atom` (label and distance).
- **Global**: backbone RMSD and side-chain RMSD over all paired atoms, the same over rebuilt/edited
  residues only, counts per status, `pipeline_mode`.
- **Where it goes**: `report["template_fit"]`, copied to `result_ref.template_fit` by the task, and
  one `{"type": "template_fit", ...}` entry in the embed log (shown in the log dialog). Unmapped
  residues are listed without distances.
- Its global backbone RMSD on the kept atoms must agree with `validation.template_rmsd` for mode A
  (test).

### 4. Comparison view (frontend)

Shown after a conformer generated on the current template:

```
[ Peptide | Both | Template ]  ⚙ opacity    Fit: backbone 0.42 Å · side chains 1.1 Å
                                            rebuilt/edited: 4 residues, worst L7 2.1 Å
 viewer (Both): template grey, conformer coloured by per-residue deviation
   green < 0.5 Å · yellow < 1.5 Å · red ≥ 1.5 Å; rebuilt/edited residues with side chains shown
 hover L7 → "L7 (rebuilt, edited): backbone 0.3 Å, side chain 2.1 Å, worst CD1 2.4 Å"
```

- The three-way control is on the 3D toolbar and replaces the "Template overlay" switch. Opacity
  moves next to it (small popover), range 5–100%. Default after a template job: **Both**.
- **Both**: template in grey (selected chain only, per part 2), conformer coloured by the per-residue
  deviation (max of backbone and side chain), using a Mol* colour theme fed with the backend
  values. Rebuilt and edited residues get their side chains shown (e.g. ball-and-stick) so their
  fit can be seen.
- **Fit summary** next to the control: global backbone and side-chain RMSD, and the rebuilt/edited
  residues with the worst one. Clicking a residue in it focuses the camera on that residue.
- **Hover** on a conformer residue: its fit line.
- A job without `template_fit` (old job, or template removed): the control still switches views; the
  colouring and summary are replaced by "Fit not available for this job".

## Order of work

1. Empty-viewer bug (frontend).
2. Setup view (frontend).
3. Per-residue fit (backend): function, report, result, log entry, tests.
4. Comparison view (frontend): toolbar control, colouring, summary, hover, log-dialog section.

Steps 1–2 do not depend on 3. Step 4 needs 3.

## Calls made by Claude (not discussed; check them)

- Other template chains **hidden** by default during setup (faint on request); **all chains shown**
  until one is chosen.
- Comparison default **Both**; colour thresholds **0.5 / 1.5 Å**, measured on the worse of backbone and
  side chain.
- Edited residues: **backbone only** (no side-chain pairing, even when atom names overlap, e.g. L→I).
- Opacity range widened to **5–100%**; settings remembered in localStorage as today.
- The fit is measured on the **first conformer**, heavy atoms only, no re-alignment.

## Left to the builder

- The Mol* representation details (exact colour theme implementation, how emphasis is drawn).
- The module and function names of the backend fit, and the exact JSON field names beyond the
  shape above.
- How the summary is laid out in the toolbar at narrow widths.
