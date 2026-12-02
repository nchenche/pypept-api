# Workstreams index

How this works: [README.md](README.md). States: `planning` · `active` · `paused` · `done` · `abandoned`.

| Slug | Title | State | Repos | Current / next step | Status |
|---|---|---|---|---|---|
| [embedding-refactor](embedding-refactor/plan.md) | 3D embedding refactor: local rebuild, restrained mode, failure logs, shared options | `done` | pypept-api (+ `/home/nche/projects/pp-editor/frontend` for PRs 10–12) | Closed 2026-11-20 after PR 14 (`conformer.py` cleanup, `72f772d`). PR 1b dropped (Q29). Merged into `development` 2026-12-02 (pypept-api `b9b7ec1`, pp-editor `66307bd`) | [status.md](embedding-refactor/status.md) |
| [ss-constraints](ss-constraints/plan.md) | Secondary-structure constraints: ideal-geometry segments instead of pregeneration (faster, better helices) | `done` | pypept-api (+ `/home/nche/projects/pp-editor/frontend` for step 7) | Closed 2026-12-01 after step 7 (pp-editor `5152d15`; SS toolbar button `07c3e30` 2026-12-02); `ideal_segments` is the default (`ae71038`, benchmark PASS Q8). Merged into `development` 2026-12-02 (pypept-api `b9b7ec1`, pp-editor `66307bd`); follow-ups in status | [status.md](ss-constraints/status.md) |
| [template-viewer](template-viewer/plan.md) | Template 3D viewer: empty-viewer fix, setup view (chosen chain only), backend per-residue template fit, comparison view (Peptide/Both/Template, deviation colouring) | `active` | pp-editor `frontend/` (steps 1, 2, 4, 5) + pypept-api (step 3) | Step 4 (toolbar view control) done 2026-12-02, pp-editor `b9188f9` + camera fix `4b09e80` (checked); next: step 5 (fit display, last step). Follow-up to create: missing-OXT side chains (plan Q9) | [status.md](template-viewer/status.md) |
