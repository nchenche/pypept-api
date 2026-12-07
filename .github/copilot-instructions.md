# Copilot instructions for pypept-api

## Big picture (request flow)
- Flask app factory is `create_app()` in [app/__init__.py](app/__init__.py). It registers Blueprints:
  - Core peptide/conversion endpoints: [app/api/pypept.py](app/api/pypept.py) mounted at `/api/core`
  - Small-molecule helpers (SVG, fragmentation, molblock): [app/api/molecules.py](app/api/molecules.py) at `/api/molecules`
  - Monomer DB API (public + user-scoped): [app/api/monomers.py](app/api/monomers.py) at `/api/db`
  - Owner-id management: [app/api/owners.py](app/api/owners.py) at `/api/db`
  - PDB/template utilities: [app/api/structures.py](app/api/structures.py) at `/api/structures`
  - Mail endpoints: [app/api/mailer.py](app/api/mailer.py) at `/api/mail`
- Routes are intentionally thin and call into `app/services/*` for business logic.
- Heavy chemistry/peptide work (RDKit + pypeptdb) primarily lives in [app/services/pypept_service.py](app/services/pypept_service.py).

## External dependencies & integration points
- MongoDB access is via `pypeptdb.database.utils.db_connection.get_db(...)` (from the external `pypeptdb` package). Many endpoints accept:
  - `db_name` (default is usually `pepedit`)
  - `owner_id` / `user_id` for scoping
- RDKit is used throughout for SMILES parsing, 2D depiction, and file conversions.
- PDB parsing/standardization uses Biopython in [app/services/structures.py](app/services/structures.py).

## Project-specific conventions to keep
- Monomers:
  - Public monomers live in the Mongo collection `public_monomers` (see [app/services/monomers_service.py](app/services/monomers_service.py)).
  - Write operations to public monomers can be optionally protected: if `PUBLIC_ADMIN_TOKEN` is set, clients must send `X-Admin-Token` (see [app/api/monomers.py](app/api/monomers.py)).
  - This repo monkey-patches a pypeptdb ingestion helper to avoid regex backreference bugs when SD tag values start with digits; keep that behavior if refactoring (see `_safe_set_sd_tag_value` in [app/services/monomers_service.py](app/services/monomers_service.py)).
- Responses:
  - Most endpoints return JSON shaped like `{status: "success"|"error", data?: ..., meta?: {timestamp...}}`. Preserve these shapes when modifying routes (examples: [app/api/pypept.py](app/api/pypept.py), [app/api/structures.py](app/api/structures.py), [app/api/owners.py](app/api/owners.py)).

## Configuration & runtime
- Entrypoint is [wsgi.py](wsgi.py). The WSGI callable is `application` (not `app`).
- Config selection is via `FLASK_ENV` and maps to `dev|test|production` in [app/config.py](app/config.py).
- File/data roots:
  - `DATA_ROOT` controls where uploads/exports/scaffold files go (defaults to `<repo>/data`).
  - App ensures `UPLOAD_FOLDER`, `EXPORT_FOLDER`, `SCAFFOLD_FOLDER` exist at startup (see [app/__init__.py](app/__init__.py)).
- Logging level is shared between app + gunicorn:
  - `PYPEPT_LOG_LEVEL=INFO|DEBUG|...` (preferred)
  - `PYPEPT_VERBOSE=1` to force debug
  - See [app/logging_utils.py](app/logging_utils.py) and [gunicorn.conf.py](gunicorn.conf.py).

## Developer workflows (repo-accurate)
- Install:
  - `pip install -e .` (core)
  - `pip install -e ".[dev]"` (black/isort/mypy/pytest)
  - Dependencies are in [pyproject.toml](pyproject.toml); [requirements.txt](requirements.txt) is legacy.
- Run (dev server): `python wsgi.py --host 0.0.0.0 --port 5000 --verbose`
- Run (gunicorn): `gunicorn -c gunicorn.conf.py wsgi:application` (note: [gunicorn.conf.py](gunicorn.conf.py) contains hard-coded log paths).
- Tests: pytest is configured in [pyproject.toml](pyproject.toml); tests live in `tests/` (Mongo fake: `fake_db` fixture in `tests/conftest.py`). Run with `/home/nche/.virtualenvs/pypept-api/bin/python -m pytest -p no:cacheprovider tests`.

## Multi-session work (workstreams)
- Larger fixes and improvements are run as **workstreams** under [docs/dev/work/](docs/dev/work/README.md): one folder per workstream with `plan.md` (design + decisions) and `status.md` (progress, handoff, next step). Each session does **one step**.
- When the user says "next", "continue", or names a workstream or step, start by reading [docs/dev/work/INDEX.md](docs/dev/work/INDEX.md) and the workstream's `status.md`, then follow the session protocol in [docs/dev/work/README.md](docs/dev/work/README.md). Before ending such a session, update `status.md` and `INDEX.md`.
- Workstreams are mirrored, one way, into the OpenProject project `pep-edit` (Epic per workstream, Task per step) through the `openproject` MCP server. Conventions, sync rules and safety rules (never print the token; no delete tool without confirmation): [docs/dev/project-management.md](docs/dev/project-management.md).
- A non-trivial change **outside** a workstream (one-off fix, small feature, chore) gets one WP in `pep-edit`, referenced as `OP#<id>` in the commit/PR and closed with a short comment (guide §Work outside a workstream). Manual commands: `python3 scripts/openproject/op.py` (guide §Manual operations); never `source` `.env` in a shell.
