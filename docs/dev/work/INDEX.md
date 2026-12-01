# Workstreams index

How this works: [README.md](README.md). States: `planning` · `active` · `paused` · `done` · `abandoned`.

| Slug | Title | State | Repos | Current / next step | Status |
|---|---|---|---|---|---|
| [embedding-refactor](embedding-refactor/plan.md) | 3D embedding refactor: local rebuild, restrained mode, failure logs, shared options | `done` | pypept-api (+ `/home/nche/projects/pp-editor/frontend` for PRs 10–12) | Closed 2026-11-20 after PR 14 (`conformer.py` cleanup, `72f772d`). PR 1b dropped (Q29). Branches local, not merged (Q30) | [status.md](embedding-refactor/status.md) |
| [ss-constraints](ss-constraints/plan.md) | Secondary-structure constraints: ideal-geometry segments instead of pregeneration (faster, better helices) | `active` | pypept-api (+ `/home/nche/projects/pp-editor/frontend` for step 7) | Steps 1–4 done (opt-in `ss_method=ideal_segments`, `ss_quality` report; last `d4fea94`); next: step 5, SS benchmark (`scripts/bench_embedding.py`, plan §5 verdict) on `improvement/ss-ideal-segments` | [status.md](ss-constraints/status.md) |
