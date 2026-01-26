"""Email verification service for secure email-linking to sessions.

This module implements a "magic link" verification flow to prevent session
takeover by users who merely have access to a shared session_id.

Verification kinds:
  - "attach": Attach an email to a session that has no email set.
  - "change_current": First step of email change (verify current email).
  - "change_new": Second step of email change (verify new email).

Security model:
  - session_id is a shareable bearer token (collaboration).
  - Email is the "ownership/recovery" control plane and requires verification.
  - Tokens are cryptographically random (32 bytes), stored as sha256 hashes.
  - Tokens are single-use with configurable TTL (default 30 minutes).
"""

from __future__ import annotations

import hashlib
import os
import secrets
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from enum import Enum
from typing import Any, Literal, Optional

from pymongo import ASCENDING
from pymongo.errors import PyMongoError

from pypeptdb.database.utils.db_connection import get_db


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

EMAIL_VERIFICATION_COLLECTION = "email_verification_requests"

# Token settings
TOKEN_BYTES = 32  # 256 bits of entropy
DEFAULT_TOKEN_TTL_MINUTES = 30

# Rate limiting: max requests per hour
RATE_LIMIT_PER_SESSION_PER_HOUR = 5
RATE_LIMIT_PER_EMAIL_PER_HOUR = 5


class VerificationKind(str, Enum):
    ATTACH = "attach"
    CHANGE_CURRENT = "change_current"
    CHANGE_NEW = "change_new"


@dataclass
class VerificationRequest:
    """Represents an email verification request."""
    id: str
    session_id: str
    kind: VerificationKind
    target_email: str
    expires_at: datetime
    created_at: datetime
    used_at: Optional[datetime] = None
    metadata: Optional[dict[str, Any]] = None


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _hash_token(token: str) -> str:
    """Hash a token using SHA-256."""
    return hashlib.sha256(token.encode("utf-8")).hexdigest()


def _generate_token() -> tuple[str, str]:
    """Generate a cryptographically secure token and its hash.

    Returns:
        Tuple of (plaintext_token, token_hash)
    """
    token = secrets.token_urlsafe(TOKEN_BYTES)
    token_hash = _hash_token(token)
    return token, token_hash


def _generate_request_id() -> str:
    """Generate a unique request ID."""
    return hashlib.sha256(os.urandom(16)).hexdigest()[:24]


# ---------------------------------------------------------------------------
# Index setup
# ---------------------------------------------------------------------------

def ensure_verification_indexes(*, db_name: str = "pepedit") -> None:
    """Ensure indexes exist for email verification collection."""
    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    # TTL index for automatic cleanup of expired requests
    try:
        coll.create_index("expires_at", expireAfterSeconds=0)
    except Exception:
        pass

    # Lookup by token hash (unique)
    try:
        coll.create_index("token_hash", unique=True)
    except Exception:
        pass

    # Rate limiting indexes
    try:
        coll.create_index([("session_id", ASCENDING), ("created_at", ASCENDING)])
    except Exception:
        pass

    try:
        coll.create_index([("target_email", ASCENDING), ("created_at", ASCENDING)])
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Rate limiting
# ---------------------------------------------------------------------------

def _count_recent_requests(
    *,
    db_name: str,
    session_id: str | None = None,
    target_email: str | None = None,
    window_minutes: int = 60,
) -> int:
    """Count recent verification requests for rate limiting."""
    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    cutoff = _utcnow() - timedelta(minutes=window_minutes)
    query: dict[str, Any] = {"created_at": {"$gte": cutoff}}

    if session_id:
        query["session_id"] = session_id
    if target_email:
        query["target_email"] = target_email.strip().lower()

    return coll.count_documents(query)


def check_rate_limit(
    *,
    db_name: str = "pepedit",
    session_id: str,
    target_email: str,
) -> tuple[bool, str | None]:
    """Check if a verification request is within rate limits.

    Returns:
        Tuple of (allowed: bool, error_message: str | None)
    """
    # Check per-session limit
    session_count = _count_recent_requests(
        db_name=db_name,
        session_id=session_id,
    )
    if session_count >= RATE_LIMIT_PER_SESSION_PER_HOUR:
        return False, "Too many verification requests for this session. Please try again later."

    # Check per-email limit
    email_count = _count_recent_requests(
        db_name=db_name,
        target_email=target_email,
    )
    if email_count >= RATE_LIMIT_PER_EMAIL_PER_HOUR:
        return False, "Too many verification requests for this email. Please try again later."

    return True, None


# ---------------------------------------------------------------------------
# CRUD operations
# ---------------------------------------------------------------------------

def create_verification_request(
    *,
    session_id: str,
    kind: VerificationKind | str,
    target_email: str,
    db_name: str = "pepedit",
    ttl_minutes: int = DEFAULT_TOKEN_TTL_MINUTES,
    metadata: dict[str, Any] | None = None,
) -> tuple[VerificationRequest, str]:
    """Create a new email verification request.

    Args:
        session_id: The session to verify email for.
        kind: Type of verification (attach, change_current, change_new).
        target_email: The email address to send verification to.
        db_name: Database name.
        ttl_minutes: Token time-to-live in minutes.
        metadata: Optional metadata (e.g., new_email for change flow).

    Returns:
        Tuple of (VerificationRequest, plaintext_token)

    Note: The plaintext token is returned ONLY here and should be sent
    via email. It is NOT stored in the database.
    """
    if not session_id or not target_email:
        raise ValueError("session_id and target_email are required")

    if isinstance(kind, str):
        kind = VerificationKind(kind)

    target_email = target_email.strip().lower()

    ensure_verification_indexes(db_name=db_name)

    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    # Generate token
    plaintext_token, token_hash = _generate_token()

    now = _utcnow()
    expires_at = now + timedelta(minutes=ttl_minutes)

    request_id = _generate_request_id()
    doc = {
        "_id": request_id,
        "session_id": session_id,
        "kind": kind.value,
        "target_email": target_email,
        "token_hash": token_hash,
        "expires_at": expires_at,
        "created_at": now,
        "used_at": None,
        "metadata": metadata or {},
    }

    coll.insert_one(doc)

    request = VerificationRequest(
        id=request_id,
        session_id=session_id,
        kind=kind,
        target_email=target_email,
        expires_at=expires_at,
        created_at=now,
        used_at=None,
        metadata=metadata,
    )

    return request, plaintext_token


def get_verification_request_by_token(
    *,
    token: str,
    db_name: str = "pepedit",
) -> Optional[dict[str, Any]]:
    """Look up a verification request by its plaintext token.

    Returns the raw document or None if not found.
    """
    if not token:
        return None

    token_hash = _hash_token(token)

    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    return coll.find_one({"token_hash": token_hash})


def validate_and_use_token(
    *,
    token: str,
    db_name: str = "pepedit",
    expected_kind: VerificationKind | str | None = None,
) -> tuple[dict[str, Any] | None, str | None]:
    """Validate a verification token and mark it as used.

    This is atomic: the token is marked used in the same operation
    that validates it, preventing race conditions.

    Args:
        token: The plaintext verification token.
        db_name: Database name.
        expected_kind: If provided, also verify the request kind matches.

    Returns:
        Tuple of (request_doc, error_message)
        - On success: (request_doc, None)
        - On failure: (None, error_message)
    """
    if not token:
        return None, "Token is required"

    token_hash = _hash_token(token)

    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    now = _utcnow()

    # Build query
    query: dict[str, Any] = {
        "token_hash": token_hash,
        "used_at": None,  # Not already used
        "expires_at": {"$gt": now},  # Not expired
    }

    if expected_kind:
        if isinstance(expected_kind, str):
            expected_kind = VerificationKind(expected_kind)
        query["kind"] = expected_kind.value

    # Atomically mark as used
    result = coll.find_one_and_update(
        query,
        {"$set": {"used_at": now}},
        return_document=True,
    )

    if not result:
        # Check why it failed
        doc = coll.find_one({"token_hash": token_hash})
        if not doc:
            return None, "Invalid or expired verification link"
        if doc.get("used_at"):
            return None, "This verification link has already been used"
        if doc.get("expires_at") and doc["expires_at"] <= now:
            return None, "This verification link has expired"
        if expected_kind and doc.get("kind") != expected_kind.value:
            return None, "Invalid verification link type"
        return None, "Invalid or expired verification link"

    return result, None


def get_pending_request_for_session(
    *,
    session_id: str,
    kind: VerificationKind | str | None = None,
    db_name: str = "pepedit",
) -> Optional[dict[str, Any]]:
    """Get any pending (unused, unexpired) verification request for a session.

    Useful for checking if there's already a pending request before creating a new one.
    """
    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    now = _utcnow()
    query: dict[str, Any] = {
        "session_id": session_id,
        "used_at": None,
        "expires_at": {"$gt": now},
    }

    if kind:
        if isinstance(kind, str):
            kind = VerificationKind(kind)
        query["kind"] = kind.value

    return coll.find_one(query, sort=[("created_at", -1)])


def cancel_pending_requests(
    *,
    session_id: str,
    kind: VerificationKind | str | None = None,
    db_name: str = "pepedit",
) -> int:
    """Cancel (delete) pending verification requests for a session.

    Returns the number of requests deleted.
    """
    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    now = _utcnow()
    query: dict[str, Any] = {
        "session_id": session_id,
        "used_at": None,
        "expires_at": {"$gt": now},
    }

    if kind:
        if isinstance(kind, str):
            kind = VerificationKind(kind)
        query["kind"] = kind.value

    result = coll.delete_many(query)
    return result.deleted_count


def cleanup_expired_requests(*, db_name: str = "pepedit") -> int:
    """Manually clean up expired requests.

    Note: With the TTL index, MongoDB will do this automatically,
    but this can be called for immediate cleanup if needed.
    """
    db = get_db(name=db_name)
    coll = db[EMAIL_VERIFICATION_COLLECTION]

    now = _utcnow()
    result = coll.delete_many({"expires_at": {"$lte": now}})
    return result.deleted_count
