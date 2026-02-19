from __future__ import annotations

import hashlib
import os
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import Any, Optional

from pymongo.errors import DuplicateKeyError, PyMongoError

from pypeptdb.database.utils.db_connection import get_db


OWNER_IDS_COLLECTION = "owner_ids"


def _get_default_session_ttl_days() -> int:
    """Read session TTL from Config if available, else fall back to 15 days."""
    try:
        from app.config import Config
        return int(getattr(Config, "SESSION_TTL_DAYS", 15))
    except Exception:
        return 15


DEFAULT_SESSION_TTL_DAYS = _get_default_session_ttl_days()


@dataclass(frozen=True)
class OwnerIdRecord:
    owner_id: str
    user_id: Optional[str]
    db_name: str
    created_at: datetime


def _generate_owner_id() -> str:
    random_bytes = os.urandom(24)
    return hashlib.sha256(random_bytes).hexdigest()


def generate_owner_id() -> str:
    """Generate a random owner_id.

    This is intentionally separated from `create_owner_id()` so callers can
    decide whether IDs are client-supplied or server-generated.
    """
    return _generate_owner_id()


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _default_expires_at(*, ttl_days: int = DEFAULT_SESSION_TTL_DAYS) -> datetime:
    return _utcnow() + timedelta(days=ttl_days)


def ensure_owner_ids_indexes(*, db_name: str = "pepedit") -> None:
    """Ensure helpful indexes exist.

    `_id` is already unique by default.
    TTL index on `expires_at` will auto-delete expired sessions.
    """
    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    # TTL index for automatic session cleanup
    try:
        coll.create_index("expires_at", expireAfterSeconds=0)
    except Exception:
        pass

    # Helpful for finding/deleting all owner_ids for a user.
    try:
        coll.create_index("user_id")
    except Exception:
        pass

    # Email lookup index
    try:
        coll.create_index("email", sparse=True)
    except Exception:
        # Index creation failures shouldn't break API behavior.
        pass


def create_owner_id(
    *,
    owner_id: str,
    db_name: str = "pepedit",
    user_id: str | None = None,
    metadata: dict[str, Any] | None = None,
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> OwnerIdRecord:
    """Create and persist a specific owner_id (session).

    Stores a document in the DB collection `owner_ids`:
      { _id: <owner_id>, user_id, created_at, last_seen_at, expires_at, email, ...metadata }

    Sessions have a TTL (default 15 days) and auto-expire via Mongo TTL index.
    Uniqueness is guaranteed by MongoDB's unique `_id` index.
    """
    if not owner_id or not isinstance(owner_id, str) or not owner_id.strip():
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    ensure_owner_ids_indexes(db_name=db_name)

    now = _utcnow()
    payload: dict[str, Any] = {
        "user_id": user_id,
        "name": None,
        "description": None,
        "created_at": now,
        "last_seen_at": now,
        "expires_at": _default_expires_at(ttl_days=ttl_days),
        "email": None,
        "email_verified": False,
        "email_verified_at": None,
    }
    if metadata:
        payload.update(metadata)

    try:
        coll.insert_one({"_id": owner_id.strip(), **payload})
        return OwnerIdRecord(
            owner_id=owner_id.strip(),
            user_id=user_id,
            db_name=db_name,
            created_at=payload["created_at"],
        )
    except DuplicateKeyError as e:
        raise e
    except PyMongoError as e:
        raise e


def delete_owner_id(*, owner_id: str, db_name: str = "pepedit") -> int:
    """Delete an owner_id record. Returns deleted count (0 or 1)."""
    if not owner_id:
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    result = coll.delete_one({"_id": owner_id})
    return int(result.deleted_count)


def owner_id_exists(*, owner_id: str, db_name: str = "pepedit") -> bool:
    """Check whether an owner_id exists."""
    if not owner_id:
        raise ValueError("owner_id is required")
    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]
    return coll.find_one({"_id": owner_id}, {"_id": 1}) is not None


def get_owner_id(
    *,
    owner_id: str,
    db_name: str = "pepedit",
    touch: bool = False,
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> Optional[dict[str, Any]]:
    """Retrieve owner/session document by ID.

    If `touch=True`, also updates `last_seen_at` and extends `expires_at`.
    Returns None if not found.
    """
    if not owner_id:
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    if touch:
        now = _utcnow()
        result = coll.find_one_and_update(
            {"_id": owner_id},
            {
                "$set": {
                    "last_seen_at": now,
                    "expires_at": _default_expires_at(ttl_days=ttl_days),
                }
            },
            return_document=True,
        )
        return result

    return coll.find_one({"_id": owner_id})


def update_owner_id(
    *,
    owner_id: str,
    db_name: str = "pepedit",
    email: str | None = None,
    metadata: dict[str, Any] | None = None,
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> Optional[dict[str, Any]]:
    """Update owner/session metadata (e.g., attach email).

    Also touches last_seen_at and extends expires_at.
    Returns updated document or None if not found.
    """
    if not owner_id:
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    now = _utcnow()
    updates: dict[str, Any] = {
        "last_seen_at": now,
        "expires_at": _default_expires_at(ttl_days=ttl_days),
    }
    # Note: Direct email updates are no longer allowed here.
    # Email changes must go through the verification flow.
    # The 'email' parameter is kept for backwards compatibility but ignored.
    if metadata:
        for k, v in metadata.items():
            if k not in ("_id", "created_at", "email", "email_verified", "email_verified_at"):
                updates[k] = v

    result = coll.find_one_and_update(
        {"_id": owner_id},
        {"$set": updates},
        return_document=True,
    )
    return result


def find_owner_ids_by_email(
    *,
    email: str,
    db_name: str = "pepedit",
    limit: int = 10,
    verified_only: bool = True,
) -> list[dict[str, Any]]:
    """Find sessions associated with an email address.

    Args:
        email: Email address to search for.
        db_name: Database name.
        limit: Maximum number of results.
        verified_only: If True (default), only return sessions where
                       email_verified is True. This prevents recovery
                       of sessions with unverified emails.

    Returns list of session documents, newest first.
    """
    if not email or not isinstance(email, str):
        raise ValueError("email is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    query: dict[str, Any] = {"email": email.strip().lower()}
    if verified_only:
        query["email_verified"] = True

    cursor = coll.find(
        query,
        {"_id": 1, "user_id": 1, "email": 1, "email_verified": 1, "created_at": 1, "last_seen_at": 1, "expires_at": 1},
    ).sort("created_at", -1).limit(limit)

    return [
        {
            "owner_id": doc.get("_id"),
            "user_id": doc.get("user_id"),
            "email": doc.get("email"),
            "email_verified": doc.get("email_verified", False),
            "created_at": doc.get("created_at"),
            "last_seen_at": doc.get("last_seen_at"),
            "expires_at": doc.get("expires_at"),
        }
        for doc in cursor
    ]


MAX_SESSION_NAME_LENGTH = 200
MAX_SESSION_DESCRIPTION_LENGTH = 2000


def update_session_metadata(
    *,
    session_id: str,
    db_name: str = "pepedit",
    name: str | None = ...,
    description: str | None = ...,
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> Optional[dict[str, Any]]:
    """Update a session's display name and/or description.

    Also touches last_seen_at and extends expires_at.

    Args:
        session_id: The session (owner) ID.
        db_name: Database name.
        name: New name (None or empty string clears). Use ... (Ellipsis) to skip.
        description: New description (None or empty string clears). Use ... (Ellipsis) to skip.
        ttl_days: TTL extension in days.

    Returns:
        Updated session document, or None if session not found.
    """
    if not session_id:
        raise ValueError("session_id is required")

    now = _utcnow()
    updates: dict[str, Any] = {
        "last_seen_at": now,
        "expires_at": _default_expires_at(ttl_days=ttl_days),
    }

    # Handle name if provided (not Ellipsis)
    if name is not ...:
        if name is not None:
            name = name.strip()
            if not name:
                name = None
            elif len(name) > MAX_SESSION_NAME_LENGTH:
                name = name[:MAX_SESSION_NAME_LENGTH]
        updates["name"] = name

    # Handle description if provided (not Ellipsis)
    if description is not ...:
        if description is not None:
            description = description.strip()
            if not description:
                description = None
            elif len(description) > MAX_SESSION_DESCRIPTION_LENGTH:
                description = description[:MAX_SESSION_DESCRIPTION_LENGTH]
        updates["description"] = description

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    result = coll.find_one_and_update(
        {"_id": session_id},
        {"$set": updates},
        return_document=True,
    )
    return result


# Backwards compatibility alias
def update_session_name(
    *,
    session_id: str,
    db_name: str = "pepedit",
    name: str | None,
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> Optional[dict[str, Any]]:
    """Update a session's display name. (Alias for update_session_metadata with name only.)"""
    return update_session_metadata(session_id=session_id, db_name=db_name, name=name, ttl_days=ttl_days)


def list_owner_ids(
    *,
    db_name: str = "pepedit",
    user_id: str | None = None,
    limit: int | None = 100,
    offset: int = 0,
    newest_first: bool = True,
) -> list[dict[str, Any]]:
    """List owner ids.

    Returns documents in a stable public shape:
      { owner_id, user_id, created_at }
    """
    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    q: dict[str, Any] = {}
    if user_id:
        q["user_id"] = user_id

    cursor = coll.find(q, {"_id": 1, "user_id": 1, "created_at": 1})
    cursor = cursor.sort("created_at", -1 if newest_first else 1)
    if offset:
        cursor = cursor.skip(int(offset))
    if limit:
        cursor = cursor.limit(int(limit))

    out: list[dict[str, Any]] = []
    for doc in cursor:
        out.append(
            {
                "owner_id": doc.get("_id"),
                "user_id": doc.get("user_id"),
                "created_at": doc.get("created_at"),
            }
        )
    return out


def delete_owner_ids(
    *,
    owner_ids: list[str],
    db_name: str = "pepedit",
) -> int:
    """Delete multiple owner ids. Returns number deleted."""
    ids = [x for x in (owner_ids or []) if isinstance(x, str) and x.strip()]
    if not ids:
        raise ValueError("owner_ids must contain at least one id")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]
    result = coll.delete_many({"_id": {"$in": ids}})
    return int(result.deleted_count)


# ---------------------------------------------------------------------------
# Email verification support
# ---------------------------------------------------------------------------


def set_verified_email(
    *,
    owner_id: str,
    email: str,
    db_name: str = "pepedit",
    ttl_days: int = DEFAULT_SESSION_TTL_DAYS,
) -> Optional[dict[str, Any]]:
    """Set a verified email on a session.

    This should ONLY be called after successful email verification.
    It atomically sets email, email_verified=True, and email_verified_at.

    Returns the updated document or None if session not found.
    """
    if not owner_id:
        raise ValueError("owner_id is required")
    if not email:
        raise ValueError("email is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    now = _utcnow()
    result = coll.find_one_and_update(
        {"_id": owner_id},
        {
            "$set": {
                "email": email.strip().lower(),
                "email_verified": True,
                "email_verified_at": now,
                "last_seen_at": now,
                "expires_at": _default_expires_at(ttl_days=ttl_days),
            }
        },
        return_document=True,
    )
    return result


def get_session_email_status(
    *,
    owner_id: str,
    db_name: str = "pepedit",
) -> Optional[dict[str, Any]]:
    """Get email-related fields for a session.

    Returns dict with email, email_verified, email_verified_at or None if not found.
    """
    if not owner_id:
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    doc = coll.find_one(
        {"_id": owner_id},
        {"email": 1, "email_verified": 1, "email_verified_at": 1},
    )
    if not doc:
        return None

    return {
        "email": doc.get("email"),
        "email_verified": doc.get("email_verified", False),
        "email_verified_at": doc.get("email_verified_at"),
    }
