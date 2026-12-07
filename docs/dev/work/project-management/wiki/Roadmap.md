Current state of PEP-EDIT and what comes next. Last updated: **2026-12-07**.

## Where we are

Five workstreams were finished in late 2026 and merged into the `development` branches (version
`2026-12`):

| Workstream | What users got | Epic |
|---|---|---|
| [3D embedding refactor](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/3d-embedding-refactor) | Long peptides and template jobs now succeed (84/84 vs 55/84 before); embedding options and failure-log dialogs in the editor | [#417](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/417) |
| [Secondary-structure constraints](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/secondary-structure-constraints) | Ideal-geometry helices/strands, much faster (no pregeneration); SS quality report in the editor | [#437](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/437) |
| [Template 3D viewer](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/template-3d-viewer) | Peptide/Both/Template views, per-residue fit colouring, template visible before the first conformer | [#450](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/450) |
| [Keep matching template atoms](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/keep-matching-template-atoms) | Side chains the template already has are kept instead of rebuilt (1YCR probe: 4.5 Å → 0.20 Å) | [#456](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/456) |
| [Hydrogen handling](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/hydrogen-handling) | Protonation and Hydrogens switches in the editor; MD-tool-friendly PDB output (tleap, pdb2gmx) | [#459](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/459) |

Also finished: **project management in OpenProject**
([#409](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/409)): this
project, its work packages, this wiki, the saved views and the GitHub integration (a pull request that
mentions `OP#<id>` appears on that work package's *GitHub* tab).

## In progress

No workstream at the moment. Smaller changes in progress appear in the
[In progress](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages?query_id=67)
view.

## What comes next

Known follow-ups, open in the `Backlog` version (none is scheduled yet; they appear under `Backlog` in
the [Open by version](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages?query_id=66)
view):

| WP | Type | Follow-up |
|---|---|---|
| [#435](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/435) | Feature | Mode A: fewer fragment conformers when one fragment covers most of the peptide (speed on short, heavily edited peptides) |
| [#436](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/436) | Feature | Mode B: planarise trigonal anchors |
| [#445](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/445) | Bug | Long isolated strand (40-mer all-strand, no disulfide) fails within the time budget |
| [#446](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/446) | Feature | Restrained minimisation after embedding |
| [#447](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/447) | Feature | Remove the legacy SS method once `ideal_segments` has run in production for a while |
| [#448](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/448) | Feature | Keep a partial SS segment inside disulfide loops instead of dropping it entirely |
| [#449](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/449) | Bug | pp-editor: 4 pre-existing failing tests in `useConformerJob.test.jsx` |
| [#465](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/465) | Feature | Force-field naming flavours for the 3D output (`HIE/HID/HIP`, GROMACS H names…) |
| [#466](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/466) | Bug | Atom indices in job reports use the internal numbering, not the delivered file's |

Saved views (public, in the work package sidebar):
[Open by version](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages?query_id=66) ·
[In progress](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages?query_id=67) ·
[Recently closed](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages?query_id=68) ·
[all work packages](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages).
