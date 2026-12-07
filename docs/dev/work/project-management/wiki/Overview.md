Welcome to the **PEP-EDIT** project wiki. This page explains what PEP-EDIT is and how it is built;
the other pages cover the [Roadmap](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/roadmap),
the [Changelog](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/changelog),
the [development setup](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/development)
and one page per finished workstream.

## What PEP-EDIT is

PEP-EDIT is a web editor for designing peptides, including non-natural ones: D-amino acids,
N-methylated and other non-canonical monomers, caps, and crosslinks such as disulfide bridges.
A peptide is written in **BILN** notation; the editor renders a 2D depiction, generates **3D
conformers**, and exports the result (PDB, SDF, XYZ, MOL2, PDBQT, mmCIF, SMILES, InChI…).

Main 3D capabilities:

- **Conformer generation** (RDKit ETKDG) as asynchronous jobs with progress, cancellation, a job
  history, and a detailed embedding log.
- **Template-based modelling**: map the designed peptide onto a PDB structure (uploaded, fetched by
  PDB id, or from a library) and rebuild only what differs from the template ("local rebuild"), with a
  per-residue fit report shown in the 3D viewer.
- **Secondary-structure constraints**: request helix/strand/coil per residue; segments are built with
  ideal geometry.
- **Protonation and hydrogens**: protonate at a chosen pH (or keep the neutral form) and deliver the 3D
  files with or without hydrogens, in an MD-tool-friendly PDB layout.

## Architecture

| Component | Role | Code |
|---|---|---|
| **pp-editor** (frontend) | React 18 + Vite + MUI web app: BILN editor, 2D depiction, Mol* 3D viewer, job panels and dialogs | [github.com/nchenche/pp-editor](https://github.com/nchenche/pp-editor) |
| **pypept-api** (backend) | Flask HTTP API + Celery workers (Redis broker): peptide chemistry (RDKit), 3D embedding pipeline, template handling, monomer DB API, exports | [github.com/nchenche/pypept-api](https://github.com/nchenche/pypept-api) |
| **pypeptdb** (library) | BILN parsing, monomer model and database access, molecule assembly | [github.com/nchenche/pypept-db](https://github.com/nchenche/pypept-db) |
| **MongoDB** | Monomer library (`public_monomers` + user-scoped collections), conformer jobs and logs, sessions, scaffold templates | — |
| **Redis** | Celery broker and task-state backend (no application data) | — |

Request flow in short: the editor calls `pypept-api`; long 3D jobs are queued to Celery and polled by
the frontend; results and logs are stored in MongoDB. Details:
[architecture-and-lifecycle.md](https://github.com/nchenche/pypept-api/blob/development/docs/architecture-and-lifecycle.md).

## Where the work is tracked

- **This OpenProject project** is the shared, human view: one **Epic** per workstream, one child
  **Task** per step, follow-ups as Feature/Bug work packages, monthly versions (`YYYY-MM`) plus a
  `Backlog`. See the [work package list](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages).
- **Git** holds the engineering detail: each workstream has a `plan.md` (design and decisions) and a
  `status.md` (progress and handoffs) under
  [docs/dev/work/](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/README.md)
  in `pypept-api`. Commits reference work packages as `OP#<id>`.

## Pages

- [Roadmap](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/roadmap) — current state and what comes next
- [Changelog](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/changelog) — what changed, per version
- [Development](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/development) — setup, tests, conventions
- Finished workstreams:
  [3D embedding refactor](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/3d-embedding-refactor) ·
  [Secondary-structure constraints](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/secondary-structure-constraints) ·
  [Template 3D viewer](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/template-3d-viewer) ·
  [Keep matching template atoms](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/keep-matching-template-atoms) ·
  [Hydrogen handling](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/hydrogen-handling)
