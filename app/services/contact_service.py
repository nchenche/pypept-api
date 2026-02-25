"""Contact-form service: validation, rate-limiting, persistence, and emailing."""

from __future__ import annotations

import datetime
import re
from dataclasses import asdict, dataclass
from typing import Any, Optional

from flask import current_app
from flask_mail import Message
from pymongo.errors import PyMongoError

from app import mail
from pypeptdb.database.utils.db_connection import get_db
from pypeptdb.log import get_logger

logger = get_logger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CONTACT_COLLECTION = "contact_messages"
VALID_CATEGORIES = {"suggestion", "bug", "other"}
MAX_MESSAGE_LENGTH = 5000
_EMAIL_RE = re.compile(r"^[^\s@]+@[^\s@]+\.[^\s@]+$")

# Rate-limit defaults (overridable via app config)
DEFAULT_RATE_SESSION_PER_HOUR = 3
DEFAULT_RATE_IP_PER_HOUR = 5


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class ContactPayload:
    category: str
    message: str
    email: str
    session_id: Optional[str] = None
    user_agent: Optional[str] = None


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def validate_contact_payload(data: dict[str, Any]) -> tuple[ContactPayload | None, list[dict]]:
    """Validate incoming JSON and return (payload, errors).

    Returns ``(ContactPayload, [])`` on success, or ``(None, [errors])`` on
    failure.  Each error is ``{"field": ..., "message": ...}``.
    """
    errors: list[dict[str, str]] = []

    # --- category ---
    category = data.get("category")
    if not category or category not in VALID_CATEGORIES:
        errors.append({
            "field": "category",
            "message": f"Must be one of: {', '.join(sorted(VALID_CATEGORIES))}",
        })

    # --- message ---
    message = data.get("message")
    if not message or not isinstance(message, str) or not message.strip():
        errors.append({"field": "message", "message": "Non-empty message is required"})
    elif len(message) > MAX_MESSAGE_LENGTH:
        errors.append({
            "field": "message",
            "message": f"Message must be at most {MAX_MESSAGE_LENGTH} characters",
        })

    # --- email ---
    email = data.get("email")
    if not email or not isinstance(email, str) or not _EMAIL_RE.match(email.strip()):
        errors.append({"field": "email", "message": "A valid email address is required"})

    # --- optional strings ---
    session_id = data.get("session_id")
    if session_id is not None and not isinstance(session_id, str):
        errors.append({"field": "session_id", "message": "Must be a string"})

    user_agent = data.get("user_agent")
    if user_agent is not None and not isinstance(user_agent, str):
        errors.append({"field": "user_agent", "message": "Must be a string"})

    if errors:
        return None, errors

    return ContactPayload(
        category=category,  # type: ignore[arg-type]
        message=message.strip(),  # type: ignore[union-attr]
        email=email.strip(),  # type: ignore[union-attr]
        session_id=session_id if isinstance(session_id, str) else None,
        user_agent=user_agent if isinstance(user_agent, str) else None,
    ), []


# ---------------------------------------------------------------------------
# Rate limiting  (uses the same contact_messages collection)
# ---------------------------------------------------------------------------

def _utcnow() -> datetime.datetime:
    return datetime.datetime.now(datetime.timezone.utc)


def is_rate_limited(
    *,
    session_id: str | None,
    ip_address: str | None,
    db_name: str = "pepedit",
) -> bool:
    """Return *True* if the caller has exceeded the contact-form rate limit."""
    max_per_session = current_app.config.get(
        "CONTACT_RATE_SESSION_PER_HOUR", DEFAULT_RATE_SESSION_PER_HOUR
    )
    max_per_ip = current_app.config.get(
        "CONTACT_RATE_IP_PER_HOUR", DEFAULT_RATE_IP_PER_HOUR
    )

    cutoff = _utcnow() - datetime.timedelta(hours=1)

    try:
        db = get_db(name=db_name)
        coll = db[CONTACT_COLLECTION]

        if session_id:
            count = coll.count_documents(
                {"session_id": session_id, "created_at": {"$gte": cutoff}}
            )
            if count >= max_per_session:
                logger.info("Contact rate-limit hit for session_id=%s (%d)", session_id, count)
                return True

        if ip_address:
            count = coll.count_documents(
                {"ip_address": ip_address, "created_at": {"$gte": cutoff}}
            )
            if count >= max_per_ip:
                logger.info("Contact rate-limit hit for ip=%s (%d)", ip_address, count)
                return True
    except PyMongoError:
        # If Mongo is unreachable we still allow the request (best-effort).
        logger.exception("Rate-limit check failed; allowing request")

    return False


# ---------------------------------------------------------------------------
# Persistence
# ---------------------------------------------------------------------------

def store_contact_message(
    payload: ContactPayload,
    ip_address: str | None,
    *,
    db_name: str = "pepedit",
) -> str | None:
    """Insert a contact message document.  Returns the inserted ``_id`` as a
    string, or *None* on failure.
    """
    now = _utcnow()
    doc = {
        "category": payload.category,
        "message": payload.message,
        "email": payload.email,
        "session_id": payload.session_id,
        "user_agent": payload.user_agent,
        "ip_address": ip_address,
        "created_at": now,
    }
    try:
        db = get_db(name=db_name)
        result = db[CONTACT_COLLECTION].insert_one(doc)
        return str(result.inserted_id)
    except PyMongoError:
        logger.exception("Failed to store contact message")
        return None


# ---------------------------------------------------------------------------
# Email sending
# ---------------------------------------------------------------------------

def _build_contact_email(
    payload: ContactPayload,
    ip_address: str | None,
) -> Message:
    """Build the Flask-Mail ``Message`` for the contact form."""
    recipients = current_app.config.get("CONTACT_RECIPIENT_EMAIL") or current_app.config.get(
        "MAIL_CONTACT_RECIPIENTS",
        ["nicolas.chevrollier@u-paris.fr"],
    )
    if isinstance(recipients, str):
        recipients = [r.strip() for r in recipients.split(",") if r.strip()]

    subject = f"[PEP-EDIT Contact] [{payload.category.upper()}] New message"

    now = _utcnow()
    lines = [
        f"Category : {payload.category}",
        f"Email    : {payload.email}",
        f"Timestamp: {now.isoformat()}Z",
    ]
    if payload.session_id:
        lines.append(f"Session  : {payload.session_id}")
    if payload.user_agent:
        lines.append(f"UA       : {payload.user_agent}")
    if ip_address:
        lines.append(f"IP       : {ip_address}")

    lines.append("")
    lines.append("--- Message ---")
    lines.append(payload.message)

    msg = Message(
        subject=subject,
        recipients=list(recipients),
        body="\n".join(lines),
        reply_to=payload.email,
    )
    return msg


def send_contact_email(
    payload: ContactPayload,
    ip_address: str | None,
) -> None:
    """Send the contact-form email.  Raises on failure."""
    msg = _build_contact_email(payload, ip_address)
    mail.send(msg)
