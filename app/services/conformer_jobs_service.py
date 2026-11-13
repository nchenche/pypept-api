from __future__ import annotations

import time
from datetime import datetime, timedelta, timezone
from typing import Any, Optional

from pypeptdb.database.utils.db_connection import get_db


CONFORMER_JOBS_COLLECTION = "conformer_jobs"


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _scope_for_owner(owner_id: str | None) -> str:
    return "owner" if owner_id else "anonymous"


def _default_expires_at(*, ttl_days: int) -> datetime:
    return _utcnow() + timedelta(days=ttl_days)


def ensure_conformer_jobs_indexes(*, db_name: str = "pepedit") -> None:
    """Ensure indexes exist for listing + TTL cleanup.

    Best-effort: failures should not break API behavior.

    TTL index is on `expires_at` with `expireAfterSeconds=0`.
    """
    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]

    try:
        coll.create_index("expires_at", expireAfterSeconds=0)
    except Exception:
        pass

    # Listing indexes
    try:
        coll.create_index([("owner_id", 1), ("created_at", -1)])
    except Exception:
        pass

    try:
        coll.create_index([("scope", 1), ("created_at", -1)])
    except Exception:
        pass

    try:
        coll.create_index([("owner_id", 1), ("state", 1), ("updated_at", -1)])
    except Exception:
        pass

    # Session-based job listing
    try:
        coll.create_index([("session_id", 1), ("created_at", -1)])
    except Exception:
        pass


def create_job(
    *,
    job_id: str,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    session_id: str | None = None,
    ttl_days: int = 7,
    inputs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if not job_id or not isinstance(job_id, str) or not job_id.strip():
        raise ValueError("job_id is required")

    ensure_conformer_jobs_indexes(db_name=db_name)

    now = _utcnow()
    doc: dict[str, Any] = {
        "_id": job_id,
        "job_id": job_id,
        "name": None,
        "description": None,
        "db_name": db_name,
        "scope": _scope_for_owner(owner_id),
        "owner_id": owner_id,
        "session_id": session_id,
        "state": "queued",
        "created_at": now,
        "updated_at": now,
        "started_at": None,
        "finished_at": None,
        "expires_at": _default_expires_at(ttl_days=ttl_days),
        "celery_task_id": None,
        "cancel_requested": False,
        "progress": None,
        "result_ref": None,
        "error": None,
        "inputs": inputs or {},
        "file_paths": [],
    }

    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]
    coll.insert_one(doc)
    return doc


def get_job(*, job_id: str, db_name: str = "pepedit") -> Optional[dict[str, Any]]:
    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]
    return coll.find_one({"_id": job_id})


def update_job(
    *,
    job_id: str,
    db_name: str = "pepedit",
    state: str | None = None,
    celery_task_id: str | None = None,
    cancel_requested: bool | None = None,
    progress: dict[str, Any] | None = None,
    result_ref: dict[str, Any] | None = None,
    error: dict[str, Any] | None = None,
    file_paths: list[str] | None = None,
    started_at: datetime | None = None,
    finished_at: datetime | None = None,
    embed_log_summary: dict[str, Any] | None = None,
    embedding_options: dict[str, Any] | None = None,
) -> None:
    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]

    updates: dict[str, Any] = {"updated_at": _utcnow()}
    if state is not None:
        updates["state"] = state
    if celery_task_id is not None:
        updates["celery_task_id"] = celery_task_id
    if cancel_requested is not None:
        updates["cancel_requested"] = bool(cancel_requested)
    if progress is not None:
        updates["progress"] = progress
    if result_ref is not None:
        updates["result_ref"] = result_ref
    if error is not None:
        updates["error"] = error
    if file_paths is not None:
        updates["file_paths"] = list(file_paths)
    if started_at is not None:
        updates["started_at"] = started_at
    if finished_at is not None:
        updates["finished_at"] = finished_at
    if embed_log_summary is not None:
        updates["embed_log_summary"] = embed_log_summary
    if embedding_options is not None:
        updates["embedding_options"] = embedding_options

    coll.update_one({"_id": job_id}, {"$set": updates})


def list_jobs(
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    session_id: str | None = None,
    scope: str | None = None,
    limit: int = 50,
    before: datetime | None = None,
) -> list[dict[str, Any]]:
    """List jobs for owner, session, or anonymous scope.

    - If session_id is provided: filters by session_id.
    - Else if owner_id is provided: filters by owner_id.
    - Else if scope is provided: filters by scope ("anonymous"|"owner").
    - Else: returns all jobs (admin-style).

    `before` enables pagination by created_at.
    """

    limit = max(1, min(int(limit), 200))

    query: dict[str, Any] = {}
    if session_id:
        query["session_id"] = session_id
    elif owner_id:
        query["owner_id"] = owner_id
    elif scope:
        query["scope"] = scope

    if before is not None:
        query["created_at"] = {"$lt": before}

    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]
    return list(coll.find(query).sort("created_at", -1).limit(limit))


def serialize_job(doc: dict[str, Any]) -> dict[str, Any]:
    def _iso(value: Any) -> Any:
        if isinstance(value, datetime):
            if value.tzinfo is None:
                # Treat naive timestamps as UTC for backward compatibility.
                return value.isoformat() + "Z"
            return value.astimezone(timezone.utc).isoformat().replace("+00:00", "Z")
        return value

    return {
        "job_id": doc.get("job_id") or doc.get("_id"),
        "name": doc.get("name"),
        "description": doc.get("description"),
        "db_name": doc.get("db_name"),
        "scope": doc.get("scope"),
        "owner_id": doc.get("owner_id"),
        "session_id": doc.get("session_id"),
        "state": doc.get("state"),
        "cancel_requested": doc.get("cancel_requested"),
        "celery_task_id": doc.get("celery_task_id"),
        "progress": doc.get("progress"),
        "result_ref": doc.get("result_ref"),
        "error": doc.get("error"),
        "embed_log_summary": doc.get("embed_log_summary"),
        "embedding_options": doc.get("embedding_options"),
        "file_paths": doc.get("file_paths", []),
        "inputs": doc.get("inputs"),
        "created_at": _iso(doc.get("created_at")),
        "updated_at": _iso(doc.get("updated_at")),
        "started_at": _iso(doc.get("started_at")),
        "finished_at": _iso(doc.get("finished_at")),
        "expires_at": _iso(doc.get("expires_at")),
    }


MAX_NAME_LENGTH = 200
MAX_DESCRIPTION_LENGTH = 2000


def update_job_metadata(
    *,
    job_id: str,
    db_name: str = "pepedit",
    name: str | None = ...,
    description: str | None = ...,
) -> Optional[dict[str, Any]]:
    """Update a job's display name and/or description.

    Args:
        job_id: The job ID.
        db_name: Database name.
        name: New name (None or empty string clears). Use ... (Ellipsis) to skip.
        description: New description (None or empty string clears). Use ... (Ellipsis) to skip.

    Returns:
        Updated job document, or None if job not found.
    """
    if not job_id:
        raise ValueError("job_id is required")

    updates: dict[str, Any] = {"updated_at": _utcnow()}

    # Handle name if provided (not Ellipsis)
    if name is not ...:
        if name is not None:
            name = name.strip()
            if not name:
                name = None
            elif len(name) > MAX_NAME_LENGTH:
                name = name[:MAX_NAME_LENGTH]
        updates["name"] = name

    # Handle description if provided (not Ellipsis)
    if description is not ...:
        if description is not None:
            description = description.strip()
            if not description:
                description = None
            elif len(description) > MAX_DESCRIPTION_LENGTH:
                description = description[:MAX_DESCRIPTION_LENGTH]
        updates["description"] = description

    if len(updates) == 1:  # only updated_at
        # Nothing to update, just return current doc
        return get_job(job_id=job_id, db_name=db_name)

    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]

    result = coll.find_one_and_update(
        {"_id": job_id},
        {"$set": updates},
        return_document=True,
    )
    return result


def delete_jobs(
    *,
    job_ids: list[str],
    db_name: str = "pepedit",
    session_id: str | None = None,
    cleanup_files: bool = True,
) -> dict[str, Any]:
    """Delete one or more conformer jobs by ID.

    When *session_id* is given, only jobs belonging to that session are
    deleted (others are silently skipped and reported as not found).

    If *cleanup_files* is True, associated file_paths on disk are removed
    best-effort before the Mongo documents are deleted.

    Returns a summary dict::

        {"deleted": ["id1", ...], "not_found": ["id2", ...], "errors": {}}
    """
    import os

    if not job_ids:
        return {"deleted": [], "not_found": [], "errors": {}}

    db = get_db(name=db_name, silent=True)
    coll = db[CONFORMER_JOBS_COLLECTION]

    # Fetch all requested docs in one round-trip.
    docs = list(coll.find({"_id": {"$in": job_ids}}))
    found_map: dict[str, dict[str, Any]] = {d["_id"]: d for d in docs}

    deleted: list[str] = []
    not_found: list[str] = []
    errors: dict[str, str] = {}

    ids_to_delete: list[str] = []

    for jid in job_ids:
        doc = found_map.get(jid)
        if doc is None:
            not_found.append(jid)
            continue

        # Enforce session ownership when session_id is provided.
        job_session_id = doc.get("session_id")
        if session_id and job_session_id and job_session_id != session_id:
            not_found.append(jid)
            continue

        # Best-effort file cleanup.
        if cleanup_files:
            for fp in doc.get("file_paths") or []:
                try:
                    if fp and os.path.isfile(fp):
                        os.remove(fp)
                except Exception:
                    pass  # non-blocking

        ids_to_delete.append(jid)

    # Bulk delete in a single Mongo operation.
    if ids_to_delete:
        try:
            result = coll.delete_many({"_id": {"$in": ids_to_delete}})
            deleted = ids_to_delete
            if result.deleted_count != len(ids_to_delete):
                # Some docs may have disappeared between find and delete.
                actually_deleted = result.deleted_count
                # We still report the ids we attempted; the difference is benign.
                pass
        except Exception as exc:
            for jid in ids_to_delete:
                errors[jid] = str(exc)
        delete_job_logs(job_ids=ids_to_delete, db_name=db_name)

    return {"deleted": deleted, "not_found": not_found, "errors": errors}


# Backwards compatibility alias
def update_job_name(
    *,
    job_id: str,
    db_name: str = "pepedit",
    name: str | None,
) -> Optional[dict[str, Any]]:
    """Update a job's display name. (Alias for update_job_metadata with name only.)"""
    return update_job_metadata(job_id=job_id, db_name=db_name, name=name)


# ---------------------------------------------------------------------------
# Embedding logs (one document per job, see app/lib/embedding/failures.py)
# ---------------------------------------------------------------------------

CONFORMER_JOB_LOGS_COLLECTION = "conformer_job_logs"


def ensure_conformer_job_logs_indexes(*, db_name: str = "pepedit") -> None:
    """TTL index on `expires_at` (best-effort)."""
    try:
        db = get_db(name=db_name, silent=True)
        db[CONFORMER_JOB_LOGS_COLLECTION].create_index("expires_at", expireAfterSeconds=0)
    except Exception:
        pass


def init_job_log(
    *,
    job_id: str,
    db_name: str = "pepedit",
    header: dict[str, Any],
    ttl_days: int = 30,
) -> None:
    ensure_conformer_job_logs_indexes(db_name=db_name)
    now = _utcnow()
    db = get_db(name=db_name, silent=True)
    db[CONFORMER_JOB_LOGS_COLLECTION].update_one(
        {"_id": job_id},
        {
            "$set": {"header": header, "updated_at": now, "expires_at": _default_expires_at(ttl_days=ttl_days)},
            "$setOnInsert": {
                "job_id": job_id, "created_at": now, "entries": [], "total_entries": 0,
                "truncated": False, "summary": None, "outcome": None,
            },
        },
        upsert=True,
    )


def append_job_log_entries(
    *,
    job_id: str,
    db_name: str = "pepedit",
    entries: list[dict[str, Any]],
    total_entries: int,
    truncated: bool,
) -> None:
    db = get_db(name=db_name, silent=True)
    update: dict[str, Any] = {
        "$set": {"updated_at": _utcnow(), "total_entries": int(total_entries), "truncated": bool(truncated)},
    }
    if entries:
        update["$push"] = {"entries": {"$each": list(entries)}}
    db[CONFORMER_JOB_LOGS_COLLECTION].update_one({"_id": job_id}, update, upsert=True)


def finish_job_log(
    *,
    job_id: str,
    db_name: str = "pepedit",
    summary: dict[str, Any],
    outcome: str,
) -> None:
    db = get_db(name=db_name, silent=True)
    db[CONFORMER_JOB_LOGS_COLLECTION].update_one(
        {"_id": job_id},
        {"$set": {"summary": summary, "outcome": outcome, "finished_at": _utcnow(), "updated_at": _utcnow()}},
        upsert=True,
    )


def get_job_log(
    *,
    job_id: str,
    db_name: str = "pepedit",
    since_seq: int | None = None,
) -> Optional[dict[str, Any]]:
    """Log document of a job; with ``since_seq``, only entries with a greater ``seq``."""
    db = get_db(name=db_name, silent=True)
    doc = db[CONFORMER_JOB_LOGS_COLLECTION].find_one({"_id": job_id})
    if not doc:
        return None
    doc = dict(doc)
    if since_seq is not None:
        doc["entries"] = [e for e in doc.get("entries") or [] if int(e.get("seq", 0)) > int(since_seq)]
    return doc


def delete_job_logs(*, job_ids: list[str], db_name: str = "pepedit") -> None:
    """Best-effort: logs also expire through their TTL index."""
    if not job_ids:
        return
    try:
        db = get_db(name=db_name, silent=True)
        db[CONFORMER_JOB_LOGS_COLLECTION].delete_many({"_id": {"$in": list(job_ids)}})
    except Exception:
        pass


def serialize_job_log(doc: dict[str, Any]) -> dict[str, Any]:
    def _iso(value: Any) -> Any:
        if isinstance(value, datetime):
            if value.tzinfo is None:
                return value.isoformat() + "Z"
            return value.astimezone(timezone.utc).isoformat().replace("+00:00", "Z")
        return value

    return {
        "job_id": doc.get("job_id") or doc.get("_id"),
        **(doc.get("header") or {}),
        "outcome": doc.get("outcome"),
        "summary": doc.get("summary"),
        "total_entries": doc.get("total_entries", 0),
        "truncated": doc.get("truncated", False),
        "entries": doc.get("entries") or [],
        "created_at": _iso(doc.get("created_at")),
        "updated_at": _iso(doc.get("updated_at")),
        "finished_at": _iso(doc.get("finished_at")),
    }


class MongoEmbedLogSink:
    """``EmbedLog`` sink writing to ``conformer_job_logs``.

    Entries are buffered and pushed at most every ``min_interval_s`` (live polling sees them
    with a short delay); ``finish`` flushes everything. Errors propagate to ``EmbedLog``, which
    counts them without interrupting embedding.
    """

    def __init__(self, *, job_id: str, db_name: str = "pepedit", ttl_days: int = 30,
                 min_interval_s: float = 0.25):
        self.job_id = job_id
        self.db_name = db_name
        self.ttl_days = ttl_days
        self.min_interval_s = min_interval_s
        self._buffer: list[dict[str, Any]] = []
        self._last_flush = 0.0
        self._total_entries = 0
        self._truncated = False

    def header(self, header: dict[str, Any]) -> None:
        init_job_log(job_id=self.job_id, db_name=self.db_name, header=header, ttl_days=self.ttl_days)

    def append(self, entry: dict[str, Any]) -> None:
        self._buffer.append(entry)
        self._total_entries = max(self._total_entries, int(entry.get("seq", 0)))
        if time.monotonic() - self._last_flush >= self.min_interval_s:
            self.flush()

    def flush(self, *, truncated: bool | None = None, total_entries: int | None = None) -> None:
        if truncated is not None:
            self._truncated = truncated
        if total_entries is not None:
            self._total_entries = total_entries
        entries, self._buffer = self._buffer, []
        self._last_flush = time.monotonic()
        append_job_log_entries(
            job_id=self.job_id, db_name=self.db_name, entries=entries,
            total_entries=self._total_entries, truncated=self._truncated,
        )

    def finish(self, summary: dict[str, Any], outcome: str) -> None:
        self.flush(truncated=bool(summary.get("truncated")), total_entries=int(summary.get("total_entries", 0)))
        finish_job_log(job_id=self.job_id, db_name=self.db_name, summary=summary, outcome=outcome)
