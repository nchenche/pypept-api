How PEP-EDIT is developed: setup in short, tests, and the conventions that connect git and this
OpenProject project. The authoritative, detailed docs live in the repositories.

## Repositories

| Repo | Contents | Dev entry points |
|---|---|---|
| [pypept-api](https://github.com/nchenche/pypept-api) | Flask backend, Celery tasks, embedding pipeline, docs | `README.md`, [docs/architecture-and-lifecycle.md](https://github.com/nchenche/pypept-api/blob/development/docs/architecture-and-lifecycle.md) |
| [pp-editor](https://github.com/nchenche/pp-editor) | React frontend (in `frontend/`) | `frontend/README.md` |
| [pypept-db](https://github.com/nchenche/pypept-db) | `pypeptdb` library (BILN, monomers, Mongo access) | `README.md` |

The working branch in every repo is **`development`**.

## Setup and run (short version)

Backend (`pypept-api`, Python ≥ 3.10, RDKit ≥ 2025.09):

```bash
pip install -e ".[dev]"                 # install with dev tools (black, isort, mypy, pytest)
python wsgi.py --host 0.0.0.0 --port 5000 --verbose     # dev server
# production: gunicorn -c gunicorn.conf.py wsgi:application
```

Async 3D jobs need **MongoDB** (database `pepedit` with the monomer library), **Redis**
(`docker run -d -p 6379:6379 redis:7-alpine`, `export REDIS_URL=redis://localhost:6379/0`) and a
Celery worker:

```bash
celery -A app.tasks.celery_app.celery_app worker -l INFO --concurrency=1
```

Frontend (`pp-editor/frontend`, Node):

```bash
npm install
npm run dev        # Vite on :5174, proxies /api to :5000
```

## Tests

- Backend: `pytest` from the `pypept-api` root (`pip install -e ".[test]"`). The suite needs the local
  MongoDB with the monomer library. 2 failures in `tests/test_molecule_stereo_endpoints.py` are known
  and pre-date the current work.
- Frontend: `npm test` (vitest) in `pp-editor/frontend`. 4 failures in
  `src/hooks/tests/useConformerJob.test.jsx` are known
  ([#449](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/work_packages/449)).
- Embedding benchmark: `scripts/bench_embedding.py` in `pypept-api`; results land in the workstream's
  `bench/` folder.

## How work is organised

Work is done in **workstreams**: a bounded feature, fix or refactor, split into steps (one session =
one step, usually one reviewable change). Each workstream has a folder under
[docs/dev/work/](https://github.com/nchenche/pypept-api/blob/development/docs/dev/work/README.md) in
`pypept-api`:

- `plan.md` — design, decisions (`Qn` tables), numbered steps; stable.
- `status.md` — progress, handoff for the next session, gotchas; updated every session.

The same work is mirrored **one way (git → OpenProject)** into this project:

- Workstream = **Epic**, step = child **Task** (`<slug> step n: <title>`), follow-ups = Feature/Bug.
- Statuses used: New → In progress → In testing → Closed (plus On hold, Rejected).
- Versions: monthly `YYYY-MM` for work merged into `development` that month; `Backlog` for unscheduled
  follow-ups.
- Commits reference work packages as `OP#<id>`. To show a change on its work package's *GitHub* tab,
  open a pull request into `development` whose description mentions `OP#<id>` (commits alone do not
  link).
- A change outside a workstream (one-off fix, small feature, chore) gets its own Bug/Feature/Task work
  package, closed with a short comment when done.
- Command-line helper for work packages (`get`, `list`, `create`, `status`, `comment`, …):
  `python3 scripts/openproject/op.py` in `pypept-api`, with your own API token in `.env`.

Full conventions and setup (including the MCP agent access):
[docs/dev/project-management.md](https://github.com/nchenche/pypept-api/blob/development/docs/dev/project-management.md).
