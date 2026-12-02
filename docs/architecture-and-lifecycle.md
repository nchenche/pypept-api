# pypept-api — Architecture & Lifecycle Reference

> Last updated: 2026-02-19

This document describes the main runtime components of **pypept-api**, how they
interact, and the lifecycle / cleanup strategy for every piece of transient
data the system produces.

---

## Table of Contents

1. [Runtime Components](#1-runtime-components)
   - [Flask (HTTP API)](#11-flask-http-api)
   - [Celery (Async Workers)](#12-celery-async-workers)
   - [Celery Beat (Periodic Scheduler)](#13-celery-beat-periodic-scheduler)
   - [Redis](#14-redis)
   - [MongoDB](#15-mongodb)
2. [Component Interaction Diagram](#2-component-interaction-diagram)
3. [Request Flows](#3-request-flows)
   - [Synchronous (generate_3d)](#31-synchronous-generate_3d)
   - [Asynchronous (conformer jobs)](#32-asynchronous-conformer-jobs)
   - [Scaffold template upload](#33-scaffold-template-upload)
4. [Data Lifecycle & Cleanup](#4-data-lifecycle--cleanup)
   - [Summary Table](#41-summary-table)
   - [Conformer Job Documents (MongoDB)](#42-conformer-job-documents)
   - [Conformer Job Embedding Logs (MongoDB)](#42b-conformer-job-embedding-logs)
   - [Session / Owner Documents (MongoDB)](#43-session--owner-documents)
   - [Scaffold Template Documents & PDB Files](#44-scaffold-template-documents--pdb-files)
   - [Email Verification Tokens](#45-email-verification-tokens)
   - [Celery Result Backend (Redis)](#46-celery-result-backend-redis)
   - [Filesystem Outputs (uploads / exports)](#47-filesystem-outputs)
5. [Configuration Reference](#5-configuration-reference)
6. [Known Limitations & Future Work](#6-known-limitations--future-work)

---

## 1. Runtime Components

### 1.1 Flask (HTTP API)

| Aspect       | Detail |
|--------------|--------|
| App factory  | `create_app()` in `app/__init__.py` |
| WSGI entry   | `wsgi.py` — callable is `application` |
| Runner (dev) | `python wsgi.py --host 0.0.0.0 --port 5000 --verbose` |
| Runner (prod)| `gunicorn -c gunicorn.conf.py wsgi:application` |
| Config       | `app/config.py` — selected via `FLASK_ENV` (`dev` / `test` / `production`) |

Flask serves all HTTP endpoints and delegates business logic to `app/services/*`.
Routes are kept thin.

**Blueprints:**

| Blueprint        | Prefix            | Module                   |
|------------------|-------------------|--------------------------|
| Core / peptide   | `/api/core`       | `app/api/pypept.py`      |
| Molecules        | `/api/molecules`  | `app/api/molecules.py`   |
| Monomers DB      | `/api/db`         | `app/api/monomers.py`    |
| Owners / sessions| `/api/db`         | `app/api/owners.py`      |
| Structures / PDB | `/api/structures` | `app/api/structures.py`  |
| Mail             | `/api/mail`       | `app/api/mailer.py`      |

### 1.2 Celery (Async Workers)

| Aspect       | Detail |
|--------------|--------|
| App instance | `celery_app` in `app/tasks/celery_app.py` |
| Init         | `init_celery()` — called by Flask factory *and* at module level for standalone workers |
| Run          | `celery -A app.tasks.celery_app.celery_app worker --loglevel=info` |
| Task modules | `app/tasks/conformer_tasks.py`, `app/tasks/cleanup_tasks.py` |

Workers execute long-running conformer generation jobs (CPU-bound, RDKit).
Results and progress are written directly to MongoDB, not via Celery's result
backend — the Redis result is only used for task state introspection (`revoke`, etc.).

### 1.3 Celery Beat (Periodic Scheduler)

| Aspect   | Detail |
|----------|--------|
| Run      | `celery -A app.tasks.celery_app.celery_app beat --loglevel=info` |
| Schedule | Configured in `celery_app.conf.update(beat_schedule={...})` |

Current periodic tasks:

| Name                              | Schedule       | Purpose |
|-----------------------------------|----------------|---------|
| `cleanup-expired-templates-hourly`| Every hour (:00)| Deletes scaffold templates + PDB files whose `expires_at` has passed |

### 1.4 Redis

Used exclusively as:

- **Celery broker** — message queue for async task dispatch.
- **Celery result backend** — stores task state (PENDING / STARTED / SUCCESS / FAILURE).
  Results auto-expire after `CELERY_RESULT_EXPIRES` seconds (default: 7 days, aligned with `CONFORMER_JOBS_TTL_DAYS`).

Redis does **not** store any application data directly.

### 1.5 MongoDB

Accessed via `pypeptdb.database.utils.db_connection.get_db(name=...)`.
Default database: `pepedit`.

Key collections:

| Collection          | Purpose | TTL mechanism |
|---------------------|---------|---------------|
| `conformer_jobs`    | Async conformer job state, inputs, results | Mongo TTL index on `expires_at` |
| `conformer_job_logs`| Embedding log of each conformer job (one entry per RDKit call) | Mongo TTL index on `expires_at` (same TTL as jobs); deleted with the job |
| `owner_ids`         | Sessions / user scopes | Mongo TTL index on `expires_at` |
| `scaffolds`         | Uploaded PDB scaffold templates | Mongo TTL index + hourly Celery Beat cleanup (also deletes PDB files) |
| `email_verification`| Email verification tokens | Mongo TTL index on `expires_at` |
| `public_monomers`   | Public monomer library | Permanent (no TTL) |
| Per-owner collections | User-scoped monomers | Permanent per session lifetime |

---

## 2. Component Interaction Diagram

```
 ┌────────────┐        HTTP          ┌──────────────────┐
 │   Client   │ ◄──────────────────► │   Flask (WSGI)   │
 └────────────┘                      │   gunicorn        │
                                     └───────┬──────────┘
                                             │
                    ┌────────────────────────┬┴───────────────────┐
                    │                        │                    │
                    ▼                        ▼                    ▼
            ┌──────────────┐       ┌──────────────┐      ┌──────────────┐
            │   MongoDB    │       │    Redis     │      │  Filesystem  │
            │  (pepedit)   │       │  (broker +   │      │  data/       │
            │              │       │   results)   │      │  uploads/    │
            │ conformer_   │       └──────┬───────┘      │  export/     │
            │ jobs         │              │              │  scaffold_   │
            │ owner_ids    │              │              │  files/      │
            │ scaffolds    │              │              └──────────────┘
            │ email_verif. │              │
            │ monomers     │              │
            └──────────────┘              │
                    ▲                     ▼
                    │             ┌──────────────┐
                    │             │ Celery Worker │
                    └─────────── │ (conformer    │
                   reads/writes  │  tasks)       │
                                 └──────────────┘
                                        ▲
                                        │ schedule
                                 ┌──────────────┐
                                 │ Celery Beat   │
                                 │ (periodic     │
                                 │  cleanup)     │
                                 └──────────────┘
```

---

## 3. Request Flows

### 3.1 Synchronous (`generate_3d`)

```
POST /api/core/molecules/generate_3d
```

1. Flask receives the request with BILN sequence + parameters.
2. `pypept_service.generate_pdb()` builds the 3D structure synchronously (RDKit).
3. The PDB file is written to `data/uploads/tmp_structure.pdb` (hardcoded basename).
4. A ZIP bundle is written to `data/export/archives/bundle_tmp_structure.zip`.
5. PDB string, SMILES, SDF, and download URLs are returned in the response.

> **Note:** The basename is hardcoded to `tmp_structure`, so every call overwrites
> the same files. This means files don't accumulate, but concurrent requests will
> clobber each other.

### 3.2 Asynchronous (conformer jobs)

```
POST /api/core/molecules/generate_conformer
POST /api/core/molecules/generate_conformer_from_template
```

1. Flask resolves the embedding options (`embedding_options`, legacy `embed_params`,
   `mapping_ratios`, `num_confs`). Invalid options → `400` with
   `data.errors = [{path, message}]`; nothing is created.
2. Flask creates a job document in `conformer_jobs` (MongoDB) with `state: "queued"`.
3. Flask dispatches a Celery task (`generate_conformer_task` or `generate_conformer_from_template_task`).
4. Flask returns 202 with `job_id`, `status_url`, `cancel_url`.
5. The Celery worker picks up the task:
   - Updates state to `"running"`, writes progress updates to MongoDB.
   - Records every RDKit embedding call (time, seed, outcome, failure counts by cause) in
     `conformer_job_logs`, flushed at most every 0.25 s so polling sees it live.
   - On success: stores `result_ref` (molecule properties dict) in MongoDB, state → `"success"`.
   - On failure: stores error + traceback in MongoDB, state → `"failed"`.
   - In every case (including the Celery soft time limit) stores `embed_log_summary` and
     `embedding_options` (the options actually used) in the job document.
6. **No files are written to disk** — all outputs are in-memory and stored as
   properties in the MongoDB job document.
7. Client polls `GET /api/core/molecules/conformer_jobs/<job_id>` for status/results, and
   `GET /api/core/molecules/conformer_jobs/<job_id>/embed_log?since_seq=<n>` for new log
   entries (`download=1` returns the log as a JSON file).

Related endpoints:

- `GET /api/core/molecules/embedding_options/schema`: JSON schema, per-mode defaults,
  presets and failure-cause glossary (ETag, cacheable).
- `POST /api/core/molecules/embedding_options/validate`: resolve options without starting a job.
- `POST /api/core/molecules/template_mapping_report`: template mapping dry run; also returns
  `preflight` (anchor-pair conflicts with RDKit's default bounds by kind, cis peptide bonds,
  resolved `force_trans_amides`, template distance from the origin). Send `"preflight": false` to skip it.
  The report also returns `rebuild_plan`, the local-rebuild plan for this mapping
  (`app/lib/embedding/rebuild_plan.py`, plan §4 of the embedding-refactor workstream):
  - `residues[]`: action per designed residue (`keep`, `rebuild_sidechain`, `rebuild_full`,
    `unmapped`) with `reasons` (e.g. `missing_atoms`, `sidechain_changed`, `stereo_changed`,
    `geometry_changed`, `n_methylation_change`, `chirality_change`, `proline_change`, `not_amino_acid`,
    `masked`, `unresolved`, `new_crosslink`) and whether its backbone stays anchored. A
    `missing_atoms` residue without geometry issues has `keep_matched: true`: every template atom it
    matches stays fixed and anchored, and only the atoms the template lacks are placed (e.g. a design
    OXT absent from the template). `n_fixed_atoms` counts the atoms kept on the template. Residues are
    compared by chemistry (element + connectivity graph, stereocentres, planarity), never by residue
    or atom name: PEP-EDIT monomer PDB names do not follow the Chemical Component Dictionary;
  - `fragments[]`: windows of ±`flank_size` residues around the rebuilt residues, merged on overlap or
    a one-residue gap, with the boundary atoms of each cut (the neighbour's link atom and its heavy
    neighbours), the anchored atoms, any synthetic cap
    fallback and the crosslinks they hold;
  - `crosslinks[]`: non-backbone inter-residue bonds checked against the template (`present`, `new`,
    `compatible`, `incompatible`, `unchecked`);
  - `mode`: `local_rebuild`, or `global_restrained` with `route_reasons` (rebuild fraction above
    `template.max_rebuild_fraction`, a whole chain unmapped, or requested). `blocking` is true when
    local rebuild would fail, i.e. a crosslink absent from the template is too long to close.
  Template jobs run the local rebuild by default (since PR 13 of the embedding refactor; before,
  it was opt-in). A job that sends `embedding_options.template.template_mode = "global_restrained"`
  runs the global restrained mode instead (whole-molecule embedding with the template backbone as
  coordMap). In the local rebuild, unchanged residues keep their template coordinates,
  each fragment of the plan is embedded with its anchors as coordMap (`template.n_fragment_conformers`
  conformers per call, size-aware per-call timeout; a call that returns no conformer, in practice
  one that ran out of time, is retried with half as many conformers, logged as a
  `fragment_conformers_reduced` notice; fully anchored sp2 centres are first moved onto the plane of their neighbours, `anchors_planarized` notice, and chirality is checked after embedding, not enforced by RDKit), superposed on the template,
  scored against the atoms already placed (clashes, stereo, and the force-field energy after a short
  local minimisation) and grafted. Hydrogens are then added and the whole molecule is minimised
  (MMFF94, UFF fallback) with flat-bottom position restraints on every template atom
  (`minimization.restraint_tolerance`, `restraint_force_constant`). The structure is then validated:
  stereo, peptide ω (against the template; a non-planar or cis tertiary amide such as X–Pro or an N-methyl residue is a warning, not an error), clashes and template fidelity. On a validation error,
  each fragment involved is grafted once more with its next-best candidate. The job uses the global
  restrained mode when the plan routes there, or after a fragment failure with
  `template.on_fragment_failure = "fallback_global"` (logged as a fallback). With `warn`, a structure
  that fails validation is returned with the failed checks. Otherwise a fragment or validation failure
  fails the job (`FragmentRebuildError`), as does a blocking plan (`RebuildPlanError`). The log gets
  one `rebuild_plan` entry, one `fragment_result` entry per fragment, and `minimization` and
  `validation` entries. `result_ref` gets `pipeline_mode`, `local_rebuild` (per-fragment summary),
  `validation` (`{passed, round, checks}`) and, when there are any, `warnings`.
  A global restrained job that fails runs the local rebuild once when the client sends
  `embedding_options.template.fallback_to_local_rebuild = true` explicitly. Neither fallback chains
  back.

### 3.3 Scaffold template upload

```
POST /api/structures/upload
POST /api/structures/parse
```

1. User uploads a PDB file or provides a PDB ID.
2. `structures.handle_template_upload()` saves the (possibly standardized) PDB text to
   `data/scaffold_files/<uuid>.pdb` and inserts a doc into the `scaffolds` collection
   with `expires_at = now + SCAFFOLD_TEMPLATES_TTL_DAYS`.
3. The template is available for conformer-from-template jobs until it expires.
4. User can soft-delete via `DELETE /api/structures/templates/<id>` — sets `deleted_at`
   and extends `expires_at` by `SCAFFOLD_DELETED_GRACE_DAYS`.
5. The hourly Celery Beat task `cleanup.delete_expired_templates` permanently removes
   expired docs **and** their PDB files from disk.

---

## 4. Data Lifecycle & Cleanup

### 4.1 Summary Table

| Data | Location | Default TTL | Cleanup mechanism | Env override |
|------|----------|-------------|-------------------|--------------|
| Conformer job docs | MongoDB `conformer_jobs` | **7 days** | Mongo TTL index on `expires_at` | `CONFORMER_JOBS_TTL_DAYS` |
| Conformer job embedding logs | MongoDB `conformer_job_logs` | Same as job docs | Mongo TTL index on `expires_at`; also deleted with the job | `CONFORMER_JOBS_TTL_DAYS` |
| Session / owner docs | MongoDB `owner_ids` | **15 days** (refreshed on touch) | Mongo TTL index on `expires_at` | `SESSION_TTL_DAYS` |
| Scaffold template docs | MongoDB `scaffolds` | **7 days** | Mongo TTL index + hourly Celery Beat task | `SCAFFOLD_TEMPLATES_TTL_DAYS` |
| Scaffold PDB files | `data/scaffold_files/` | **7 days** | Hourly Celery Beat task (deletes file when Mongo doc expires) | `SCAFFOLD_TEMPLATES_TTL_DAYS` |
| Soft-deleted template grace | MongoDB `scaffolds` | **7 days** after deletion | Same as above | `SCAFFOLD_DELETED_GRACE_DAYS` |
| Email verification tokens | MongoDB `email_verification` | **30 minutes** | Mongo TTL index on `expires_at` | Hardcoded (`DEFAULT_TOKEN_TTL_MINUTES`) |
| Celery task results | Redis | **7 days** (aligned with job TTL) | Celery `result_expires` setting | `CELERY_RESULT_EXPIRES` (seconds) |
| Sync 3D output files | `data/uploads/`, `data/export/archives/` | Indefinite (overwritten) | None — hardcoded basename causes overwrite | — |

### 4.2 Conformer Job Documents

- **Collection:** `conformer_jobs`
- **Created by:** `conformer_jobs_service.create_job()` — called from conformer endpoints.
- **TTL:** `CONFORMER_JOBS_TTL_DAYS` (env, default 7). Set as `expires_at` in the document.
- **Cleanup:** MongoDB native TTL index (`expireAfterSeconds=0` on `expires_at`).
  MongoDB's background thread checks roughly every 60 seconds and removes expired docs.
- **Contents:** Full input payload, progress, state, error/traceback, `result_ref`
  (molecule property dict), `embedding_options` (options actually used),
  `embed_log_summary` (embedding calls, failure totals, hints, outcome), and `file_paths`
  (list of filesystem paths produced by the job — currently empty for async jobs, reserved
  for future use).

### 4.2b Conformer Job Embedding Logs

- **Collection:** `conformer_job_logs`, one document per job (`_id = job_id`).
- **Written by:** the conformer Celery tasks, through `MongoEmbedLogSink`
  (`conformer_jobs_service.py`). Entries are appended with `$push`, at most every 0.25 s,
  and capped at 5000 per job (`truncated: true` beyond; totals keep counting).
- **Contents:** header (mode, RDKit capabilities, options, value sources, fingerprint),
  `entries` (one per RDKit call: seed, time, outcome, failure counts by cause, synthetic
  cause, parameter hash; plus notices and fallbacks), `summary`, `outcome`.
- **TTL:** `expires_at` set from `CONFORMER_JOBS_TTL_DAYS`, Mongo TTL index; also deleted
  explicitly when the job is deleted.
- **Read by:** `GET /api/core/molecules/conformer_jobs/<job_id>/embed_log`.

### 4.3 Session / Owner Documents

- **Collection:** `owner_ids`
- **Created by:** `owners_service.create_owner_id()` — called when a session is started or
  an owner is registered.
- **TTL:** `SESSION_TTL_DAYS` (env, default 15). Each API interaction that touches the
  session calls `get_owner_id(touch=True)`, which extends `expires_at` by the TTL.
- **Cleanup:** MongoDB native TTL index.

### 4.4 Scaffold Template Documents & PDB Files

- **Collection:** `scaffolds`
- **Created by:** `structures.handle_template_upload()`.
- **TTL:** `SCAFFOLD_TEMPLATES_TTL_DAYS` (env, default 7).
- **Cleanup — Mongo doc:** TTL index removes the document automatically.
- **Cleanup — PDB file:** The hourly Celery Beat task `cleanup.delete_expired_templates`
  queries for expired docs, deletes the associated PDB file from
  `data/scaffold_files/`, then deletes the Mongo docs.
  - The Celery Beat task is **necessary** because Mongo TTL indexes only remove
    documents — they cannot trigger side-effects like file deletion.
- **Soft delete:** When a user deletes a template, it's not immediately removed.
  `deleted_at` is set and `expires_at` is extended by `SCAFFOLD_DELETED_GRACE_DAYS`
  (default 7). This lets in-flight jobs still reference the template. The hourly
  cleanup task removes it after the grace period.

### 4.5 Email Verification Tokens

- **Collection:** `email_verification`
- **TTL:** 30 minutes (hardcoded `DEFAULT_TOKEN_TTL_MINUTES`).
- **Cleanup:** MongoDB native TTL index. Single-use tokens are also logically consumed
  on verification (marked `used`).

### 4.6 Celery Result Backend (Redis)

- **Purpose:** Stores task metadata (status, return value, traceback) for Celery tasks.
- **TTL:** `CELERY_RESULT_EXPIRES` seconds (env, default `CONFORMER_JOBS_TTL_DAYS * 86400` = 7 days).
  This is explicitly configured to align with the MongoDB job document TTL so results
  don't outlive or disappear before the job they relate to.
- **Note:** The primary source of truth for job state is the MongoDB document, not
  the Redis result. The Redis entry is mainly useful for `revoke()` / task introspection.

### 4.7 Filesystem Outputs

#### `data/uploads/` and `data/export/archives/`

These are used by the **synchronous** `generate_3d` endpoint. The output basename is
currently hardcoded to `tmp_structure`, so:

- `data/uploads/tmp_structure.pdb`
- `data/export/archives/bundle_tmp_structure.zip`

Every call overwrites the same files. There is **no periodic cleanup**, but file
accumulation is not a concern because of the fixed filename.

#### `data/scaffold_files/`

UUID-named PDB files are created per template upload. Cleaned up by the hourly
Celery Beat task (see §4.4).

#### Async conformer jobs

Async conformer tasks write **nothing to disk**. All outputs (PDB, SDF, SMILES,
properties) are generated in-memory and stored as structured data inside the
MongoDB job document's `result_ref` field.

The `file_paths` field in the job document is reserved for tracking any future
filesystem outputs that may be associated with a job. If files are ever written
per-job, their paths should be recorded here so that a cleanup task can remove
them when the job expires.

---

## 5. Configuration Reference

All TTL / lifecycle-related settings with their defaults and environment variable
overrides:

| Config key | Env var | Default | Unit | Purpose |
|---|---|---|---|---|
| `CONFORMER_JOBS_TTL_DAYS` | `CONFORMER_JOBS_TTL_DAYS` | `7` | days | Conformer job document retention in MongoDB |
| `SESSION_TTL_DAYS` | `SESSION_TTL_DAYS` | `15` | days | Session / owner_id document retention (extended on touch) |
| `SCAFFOLD_TEMPLATES_TTL_DAYS` | `SCAFFOLD_TEMPLATES_TTL_DAYS` | `7` | days | Scaffold template + PDB file retention |
| `SCAFFOLD_DELETED_GRACE_DAYS` | `SCAFFOLD_DELETED_GRACE_DAYS` | `7` | days | Grace period after user-initiated template deletion |
| `CELERY_RESULT_EXPIRES` | `CELERY_RESULT_EXPIRES` | `604800` (7d) | seconds | Redis result backend TTL for Celery task metadata |
| `CELERY_TASK_SOFT_TIME_LIMIT` | `CELERY_TASK_SOFT_TIME_LIMIT` | `1800` | seconds | Soft time limit for Celery tasks (SoftTimeLimitExceeded) |
| `CELERY_TASK_TIME_LIMIT` | `CELERY_TASK_TIME_LIMIT` | `2100` | seconds | Hard time limit (SIGKILL) |

---

## 6. Known Limitations & Future Work

1. **Synchronous `generate_3d` uses a hardcoded basename (`tmp_structure`).**
   Concurrent requests will clobber each other's output files. If the basename is
   ever made unique (the timestamped filename generation code exists but is
   overwritten), a periodic cleanup task for `data/uploads/` and
   `data/export/archives/` would be required — similar to the scaffold template
   cleanup.

2. **No per-job file cleanup for async jobs.**
   Async conformer tasks currently produce no files. The `file_paths` field has
   been added to the job document schema to support future per-job file tracking.
   Should file export be added, a cleanup task should iterate expired jobs and
   delete any paths listed in `file_paths`.

3. **MongoDB TTL index granularity.**
   MongoDB's TTL monitor runs approximately every 60 seconds. Documents may persist
   for up to ~60 s past their `expires_at`. This is acceptable for all current use
   cases.

4. **Scaffold cleanup relies on Celery Beat being running.**
   If Celery Beat is not running, expired scaffold Mongo docs will still be removed
   by the TTL index, but their **PDB files on disk will not be deleted**. Ensure
   Beat is always running alongside the worker in production.
