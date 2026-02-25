"""POST /api/contact — public contact / feedback form endpoint."""

import datetime

from flask import Blueprint, current_app, jsonify, request

from app.services.contact_service import (
    is_rate_limited,
    send_contact_email,
    store_contact_message,
    validate_contact_payload,
)
from pypeptdb.log import get_logger

logger = get_logger(__name__)

bp = Blueprint("contact", __name__)


@bp.route("/contact", methods=["POST"])
def contact():
    """Accept a contact-form submission, persist it, and email the team.

    Request body (JSON):
        category    – "suggestion" | "bug" | "other"  (required)
        message     – string, max 5 000 chars          (required)
        email       – valid email                       (required)
        session_id  – string                            (optional)
        user_agent  – string                            (optional)
    """
    data = request.get_json(silent=True)
    if not data or not isinstance(data, dict):
        return jsonify({"ok": False, "message": "Request body must be JSON"}), 422

    # --- validation ---
    payload, errors = validate_contact_payload(data)
    if errors:
        return jsonify({"ok": False, "message": "Validation error", "errors": errors}), 422

    assert payload is not None  # for type-checker

    ip_address = request.headers.get("X-Forwarded-For", request.remote_addr)
    if ip_address and "," in ip_address:
        ip_address = ip_address.split(",")[0].strip()

    # --- rate limiting ---
    if is_rate_limited(session_id=payload.session_id, ip_address=ip_address):
        return jsonify({"ok": False, "message": "Too many messages. Please try again later."}), 429

    # --- persist (best-effort) ---
    doc_id = store_contact_message(payload, ip_address)

    # --- send email ---
    try:
        send_contact_email(payload, ip_address)
    except Exception:
        logger.exception("Failed to send contact email")
        return jsonify({"ok": False, "message": "Failed to send message. Please try again later."}), 500

    return jsonify({"ok": True, "message": "Your message has been sent. Thank you!"}), 200
