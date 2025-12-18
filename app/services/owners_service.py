from __future__ import annotations

import hashlib
import os
from dataclasses import dataclass
from datetime import datetime
from typing import Any, Optional

from pymongo.errors import DuplicateKeyError, PyMongoError

from pypeptdb.database.utils.db_connection import get_db


OWNER_IDS_COLLECTION = "owner_ids"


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


def ensure_owner_ids_indexes(*, db_name: str = "pepedit") -> None:
    """Ensure helpful indexes exist.

    `_id` is already unique by default.
    """
    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    # Helpful for finding/deleting all owner_ids for a user.
    try:
        coll.create_index("user_id")
    except Exception:
        # Index creation failures shouldn't break API behavior.
        return


def create_owner_id(
    *,
    owner_id: str,
    db_name: str = "pepedit",
    user_id: str | None = None,
    metadata: dict[str, Any] | None = None,
) -> OwnerIdRecord:
    """Create and persist a specific owner_id.

    Stores a document in the DB collection `owner_ids`:
      { _id: <owner_id>, user_id: <user_id>, created_at: <UTC datetime>, ...metadata }

    Uniqueness is guaranteed by MongoDB's unique `_id` index.
    """
    if not owner_id or not isinstance(owner_id, str) or not owner_id.strip():
        raise ValueError("owner_id is required")

    db = get_db(name=db_name)
    coll = db[OWNER_IDS_COLLECTION]

    ensure_owner_ids_indexes(db_name=db_name)

    payload: dict[str, Any] = {
        "user_id": user_id,
        "created_at": datetime.utcnow(),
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
