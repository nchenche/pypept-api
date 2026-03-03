from __future__ import annotations

import re

from flask import Blueprint, current_app, jsonify, request
from flask_mail import Message
from pymongo.errors import DuplicateKeyError, PyMongoError

from app import mail
from app.services import owners_service
from app.services import email_verification_service
from app.services import analytics_service
from app.services.email_verification_service import VerificationKind
from app.services.utils import get_client_ip


bp = Blueprint("owners", __name__)


_EMAIL_RE = re.compile(r"^[^\s@]+@[^\s@]+\.[^\s@]+$")


def _coerce_int(value, default: int | None = None) -> int | None:
    if value is None:
        return default
    try:
        return int(value)
    except Exception:
        return default


def _parse_owner_ids_from_request() -> list[str]:
    """Read owner ids from JSON body or query params.

    Supports:
      - JSON: {"owner_ids": ["...", "..."]}
      - JSON: {"owner_id": "..."}
      - Query: ?owner_id=a&owner_id=b
      - Query: ?owner_ids=a,b
    """
    payload = request.get_json(silent=True) or {}

    ids: list[str] = []
    if isinstance(payload.get("owner_ids"), list):
        ids.extend([x for x in payload.get("owner_ids") if isinstance(x, str)])
    if isinstance(payload.get("owner_id"), str):
        ids.append(payload.get("owner_id"))

    ids.extend(request.args.getlist("owner_id"))
    csv = request.args.get("owner_ids")
    if isinstance(csv, str) and csv.strip():
        ids.extend([x.strip() for x in csv.split(",") if x.strip()])

    # de-dupe while preserving order
    seen: set[str] = set()
    out: list[str] = []
    for x in ids:
        if not x or not isinstance(x, str):
            continue
        if x in seen:
            continue
        seen.add(x)
        out.append(x)
    return out


@bp.route("/owners", methods=["GET"])
def list_owner_ids_route():
    """List existing owner ids.

    Query/body:
      - db_name: str (default: pepedit)
      - user_id: str (optional)
      - limit: int (default: 100)
      - offset: int (default: 0)
      - newest_first: bool-ish (default: true)

    HTTPIE example:
      http GET :5000/api/db/owners db_name==pepedit
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        user_id = payload.get("user_id") or request.args.get("user_id")

        limit = _coerce_int(payload.get("limit") or request.args.get("limit"), 100)
        offset = _coerce_int(payload.get("offset") or request.args.get("offset"), 0) or 0
        newest_first_raw = payload.get("newest_first")
        if newest_first_raw is None:
            newest_first_raw = request.args.get("newest_first", "true")
        newest_first = str(newest_first_raw).strip().lower() not in {"0", "false", "f", "no", "n", "off"}

        items = owners_service.list_owner_ids(
            db_name=db_name,
            user_id=user_id,
            limit=limit,
            offset=offset,
            newest_first=newest_first,
        )

        # Serialize datetime
        for it in items:
            if it.get("created_at") is not None:
                it["created_at"] = it["created_at"].isoformat() + "Z"

        return jsonify({"status": "success", "data": items, "meta": {"count": len(items)}}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


@bp.route("/owners", methods=["POST"])
def create_owner_id_route():
    """Create and persist an owner_id.

        JSON body (optional):
      - db_name: str (default: pepedit)
      - user_id: str (optional)
      - metadata: dict (optional)
            - owner_id: str (optional)
            - auto_generate: bool-ish (optional; default: false)

    Returns: { owner_id, db_name, user_id, created_at }

    HTTPIE examples:
      http POST :5000/api/db/owners owner_id=my_owner_id
      http POST :5000/api/db/owners auto_generate==true
      http POST :5000/api/db/owners db_name=pepedit user_id=user_abc owner_id=my_owner_id
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        user_id = payload.get("user_id") or request.args.get("user_id")
        metadata = payload.get("metadata") if isinstance(payload.get("metadata"), dict) else None

        owner_id = payload.get("owner_id") or request.args.get("owner_id")
        auto_generate_raw = payload.get("auto_generate")
        if auto_generate_raw is None:
            auto_generate_raw = request.args.get("auto_generate", "false")
        auto_generate = str(auto_generate_raw).strip().lower() in {"1", "true", "t", "yes", "y", "on"}

        if not owner_id:
            if not auto_generate:
                return (
                    jsonify(
                        {
                            "status": "error",
                            "message": "Provide owner_id or set auto_generate=true",
                        }
                    ),
                    400,
                )
            owner_id = owners_service.generate_owner_id()

        record = owners_service.create_owner_id(owner_id=owner_id, db_name=db_name, user_id=user_id, metadata=metadata)

        # Track session creation
        try:
            analytics_service.record_event(
                event_type="session_created",
                ip=get_client_ip(),
                session_id=record.owner_id,
                db_name=db_name,
            )
        except Exception:
            pass  # analytics must never break the app

        return (
            jsonify(
                {
                    "status": "success",
                    "data": {
                        "owner_id": record.owner_id,
                        "db_name": record.db_name,
                        "user_id": record.user_id,
                        "created_at": record.created_at.isoformat() + "Z",
                    },
                }
            ),
            201,
        )

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except DuplicateKeyError:
        return jsonify({"status": "error", "message": "owner_id already exists"}), 409
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


@bp.route("/owners/<owner_id>", methods=["DELETE"])
def delete_owner_id_route(owner_id: str):
    """Delete an owner_id record.

    Query/body:
      - db_name: str (default: pepedit)

    Returns: { deleted: 0|1 }

    HTTPIE examples:
      http DELETE :5000/api/db/owners/<owner_id>
      http DELETE :5000/api/db/owners/<owner_id> db_name==pepedit
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        deleted = owners_service.delete_owner_id(owner_id=owner_id, db_name=db_name)
        return jsonify({"status": "success", "data": {"deleted": deleted}}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


@bp.route("/owners", methods=["DELETE"])
def delete_owner_ids_route():
    """Delete one or multiple owner ids.

    Supports:
      - DELETE /owners/<owner_id>
      - DELETE /owners?owner_id=a&owner_id=b
      - DELETE /owners with JSON {"owner_ids": ["a","b"]}
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        owner_ids = _parse_owner_ids_from_request()
        if not owner_ids:
            return jsonify({"status": "error", "message": "Provide owner_id(s) to delete"}), 400

        deleted = owners_service.delete_owner_ids(owner_ids=owner_ids, db_name=db_name)
        return jsonify({"status": "success", "data": {"deleted": deleted, "requested": len(owner_ids)}}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


@bp.route("/owners/<owner_id>/exists", methods=["GET"])
def owner_id_exists_route(owner_id: str):
    """Check if an owner id exists.

    Query/body:
      - db_name: str (default: pepedit)
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        exists = owners_service.owner_id_exists(owner_id=owner_id, db_name=db_name)
        return jsonify({"status": "success", "data": {"owner_id": owner_id, "exists": exists}}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


# ---------------------------------------------------------------------------
# Session endpoints (session_id == owner_id, shareable by link)
# ---------------------------------------------------------------------------


def _serialize_session(doc: dict) -> dict:
    """Serialize session doc to API response shape."""
    def _iso(value):
        if value is None:
            return None
        return value.isoformat() + "Z" if hasattr(value, "isoformat") else str(value)

    return {
        "session_id": doc.get("_id") or doc.get("owner_id"),
        "name": doc.get("name"),
        "description": doc.get("description"),
        "user_id": doc.get("user_id"),
        "email": doc.get("email"),
        "email_verified": doc.get("email_verified", False),
        "email_verified_at": _iso(doc.get("email_verified_at")),
        "created_at": _iso(doc.get("created_at")),
        "last_seen_at": _iso(doc.get("last_seen_at")),
        "expires_at": _iso(doc.get("expires_at")),
    }


@bp.route("/sessions/<session_id>", methods=["GET"])
def get_session_route(session_id: str):
    """Get session details by session_id.

    Also touches the session (updates last_seen_at, extends expires_at).

    Query:
      - db_name: str (default: pepedit)
      - touch: bool (default: true) - whether to extend session TTL

    Returns: session object or 404
    """
    try:
        db_name = request.args.get("db_name") or "pepedit"
        touch_raw = request.args.get("touch", "true")
        touch = str(touch_raw).strip().lower() not in {"0", "false", "f", "no", "n", "off"}

        doc = owners_service.get_owner_id(
            owner_id=session_id,
            db_name=db_name,
            touch=touch,
        )
        if not doc:
            return jsonify({"status": "error", "message": "Session not found"}), 404

        return jsonify({"status": "success", "data": _serialize_session(doc)}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


@bp.route("/sessions/<session_id>", methods=["PATCH"])
def update_session_route(session_id: str):
    """Update session metadata.

    Note: Direct email updates are no longer allowed. Use the email
    verification endpoints instead:
      - POST /sessions/<session_id>/email/attach/request (if no email set)
      - POST /sessions/<session_id>/email/change/request (if email already set)

        Query/body:
            - db_name: str (default: pepedit)

        JSON body:
            - name: str | null (optional)
            - description: str | null (optional)

    Returns: updated session object or error if trying to change email
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        email = payload.get("email")
        has_name = "name" in payload
        has_description = "description" in payload

        # Block direct email changes
        if email is not None and email != "":
            # Get current session to check email status
            doc = owners_service.get_owner_id(owner_id=session_id, db_name=db_name, touch=False)
            if not doc:
                return jsonify({"status": "error", "message": "Session not found"}), 404

            current_email = doc.get("email")
            if current_email:
                # Email already set - must use change flow
                return jsonify({
                    "status": "error",
                    "message": "Email already set. Use POST /sessions/<session_id>/email/change/request to change it.",
                    "code": "EMAIL_ALREADY_SET",
                }), 409
            else:
                # No email set - must use attach flow
                return jsonify({
                    "status": "error",
                    "message": "Direct email update not allowed. Use POST /sessions/<session_id>/email/attach/request to attach an email via verification.",
                    "code": "EMAIL_VERIFICATION_REQUIRED",
                }), 202  # 202 to indicate action needed

        name = payload.get("name", ...)
        description = payload.get("description", ...)

        if has_name and name is not None and not isinstance(name, str):
            return jsonify({"status": "error", "message": "'name' must be a string or null"}), 400
        if has_description and description is not None and not isinstance(description, str):
            return jsonify({"status": "error", "message": "'description' must be a string or null"}), 400

        # Update metadata (touch + set name/description if provided)
        if has_name or has_description:
            doc = owners_service.update_session_metadata(
                session_id=session_id,
                db_name=db_name,
                name=name if has_name else ...,
                description=description if has_description else ...,
            )
        else:
            # No metadata changes requested: just touch TTL.
            doc = owners_service.update_owner_id(
                owner_id=session_id,
                db_name=db_name,
            )
        if not doc:
            return jsonify({"status": "error", "message": "Session not found"}), 404

        return jsonify({"status": "success", "data": _serialize_session(doc)}), 200

    except ValueError as e:
        return jsonify({"status": "error", "message": str(e)}), 400
    except PyMongoError as e:
        return jsonify({"status": "error", "message": f"Database error: {e}"}), 500
    except Exception as e:
        return jsonify({"status": "error", "message": f"Unexpected error: {e}"}), 500


# ---------------------------------------------------------------------------
# Email verification endpoints (magic link flow)
# ---------------------------------------------------------------------------


def _send_verification_email(
    *,
    email: str,
    token: str,
    kind: VerificationKind,
    session_id: str,
) -> None:
    """Send a verification email with magic link."""
    base_url = current_app.config.get(
        "API_BASE_URL",
        current_app.config.get("FRONTEND_URL", "https://pep-edit.rpbs.univ-paris-diderot.fr/api/db")
    )
    # Ensure we use the API URL for verification
    if "/api/" not in base_url:
        base_url = base_url.rstrip("/") + "/api/db"

    verify_url = f"{base_url}/sessions/email/verify?token={token}"

    if kind == VerificationKind.ATTACH:
        subject = "[PEP-EDIT] Verify your email address"
        body = f"""Hello,

You requested to attach this email address to your PEP-EDIT session.

Click the link below to verify your email:
{verify_url}

This link will expire in 30 minutes and can only be used once.

If you did not request this, you can safely ignore this email.

Best regards,
The RPBS platform Team, from PEP-EDIT application
"""
    elif kind == VerificationKind.CHANGE_CURRENT:
        subject = "[PEP-EDIT] Approve email change"
        body = f"""Hello,

Someone has requested to change the email address associated with your PEP-EDIT session.

If this was you, click the link below to approve this change:
{verify_url}

After clicking, you will receive another email at your new address to complete the change.

This link will expire in 30 minutes and can only be used once.

If you did not request this, DO NOT click the link. Your email will remain unchanged.

Best regards,
The RPBS platform Team, from PEP-EDIT application
"""
    elif kind == VerificationKind.CHANGE_NEW:
        subject = "[PEP-EDIT] Complete email change"
        body = f"""Hello,

You're almost done changing your email address for your PEP-EDIT session.

Click the link below to complete the change and verify this new email:
{verify_url}

This link will expire in 30 minutes and can only be used once.

If you did not request this, you can safely ignore this email.

Best regards,
The RPBS platform Team, from PEP-EDIT application
"""
    else:
        raise ValueError(f"Unknown verification kind: {kind}")

    msg = Message(subject=subject, recipients=[email], body=body)
    mail.send(msg)


@bp.route("/sessions/<session_id>/email/attach/request", methods=["POST"])
def request_email_attach(session_id: str):
    """Request to attach an email to a session (when no email is set).

    JSON body:
      - email: str (required) - email address to attach
      - db_name: str (default: pepedit)

    Returns:
      - 202: Verification email sent
      - 409: Email already set on session
      - 429: Rate limit exceeded
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        email = payload.get("email")

        if not email or not isinstance(email, str) or not _EMAIL_RE.match(email.strip()):
            return jsonify({"status": "error", "message": "Valid email is required"}), 400

        email = email.strip().lower()

        # Check session exists and has no email
        doc = owners_service.get_owner_id(owner_id=session_id, db_name=db_name, touch=False)
        if not doc:
            # Return 202 anyway to prevent session enumeration
            return jsonify({
                "status": "success",
                "message": "If the session exists, a verification email has been sent.",
                "code": "VERIFICATION_PENDING",
            }), 202

        if doc.get("email"):
            return jsonify({
                "status": "error",
                "message": "Email already set. Use /email/change/request to change it.",
                "code": "EMAIL_ALREADY_SET",
            }), 409

        # Check rate limits
        allowed, rate_error = email_verification_service.check_rate_limit(
            db_name=db_name,
            session_id=session_id,
            target_email=email,
        )
        if not allowed:
            return jsonify({
                "status": "error",
                "message": rate_error,
                "code": "RATE_LIMIT_EXCEEDED",
            }), 429

        # Create verification request
        _request, token = email_verification_service.create_verification_request(
            session_id=session_id,
            kind=VerificationKind.ATTACH,
            target_email=email,
            db_name=db_name,
        )

        # Send verification email
        _send_verification_email(
            email=email,
            token=token,
            kind=VerificationKind.ATTACH,
            session_id=session_id,
        )

        return jsonify({
            "status": "success",
            "message": "Verification email sent. Please check your inbox.",
            "code": "VERIFICATION_PENDING",
        }), 202

    except Exception as e:
        current_app.logger.exception("Failed to process attach email request")
        return jsonify({
            "status": "error",
            "message": "Failed to process request",
        }), 500


@bp.route("/sessions/<session_id>/email/change/request", methods=["POST"])
def request_email_change(session_id: str):
    """Request to change the email associated with a session.

    Requires the session to have a verified email. Sends verification
    to the CURRENT email first. After that's verified, a second
    verification is sent to the new email.

    JSON body:
      - new_email: str (required) - new email address
      - db_name: str (default: pepedit)

    Returns:
      - 202: Verification email sent to current email
      - 400: No email or email not verified
      - 429: Rate limit exceeded
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        new_email = payload.get("new_email")

        if not new_email or not isinstance(new_email, str) or not _EMAIL_RE.match(new_email.strip()):
            return jsonify({"status": "error", "message": "Valid new_email is required"}), 400

        new_email = new_email.strip().lower()

        # Check session exists and has verified email
        doc = owners_service.get_owner_id(owner_id=session_id, db_name=db_name, touch=False)
        if not doc:
            # Return 202 anyway to prevent session enumeration
            return jsonify({
                "status": "success",
                "message": "If eligible, a verification email has been sent.",
                "code": "VERIFICATION_PENDING",
            }), 202

        current_email = doc.get("email")
        email_verified = doc.get("email_verified", False)

        if not current_email:
            return jsonify({
                "status": "error",
                "message": "No email set. Use /email/attach/request first.",
                "code": "NO_EMAIL_SET",
            }), 400

        if not email_verified:
            return jsonify({
                "status": "error",
                "message": "Current email not verified. Cannot change unverified email.",
                "code": "EMAIL_NOT_VERIFIED",
            }), 400

        if new_email == current_email:
            return jsonify({
                "status": "error",
                "message": "New email is the same as current email.",
                "code": "SAME_EMAIL",
            }), 400

        # Check rate limits
        allowed, rate_error = email_verification_service.check_rate_limit(
            db_name=db_name,
            session_id=session_id,
            target_email=current_email,
        )
        if not allowed:
            return jsonify({
                "status": "error",
                "message": rate_error,
                "code": "RATE_LIMIT_EXCEEDED",
            }), 429

        # Create verification request for current email
        # Store new_email in metadata for the second step
        _request, token = email_verification_service.create_verification_request(
            session_id=session_id,
            kind=VerificationKind.CHANGE_CURRENT,
            target_email=current_email,
            db_name=db_name,
            metadata={"new_email": new_email},
        )

        # Send verification to CURRENT email
        _send_verification_email(
            email=current_email,
            token=token,
            kind=VerificationKind.CHANGE_CURRENT,
            session_id=session_id,
        )

        return jsonify({
            "status": "success",
            "message": "Verification email sent to your current email address. Please check your inbox to approve the change.",
            "code": "VERIFICATION_PENDING",
        }), 202

    except Exception as e:
        current_app.logger.exception("Failed to process change email request")
        return jsonify({
            "status": "error",
            "message": "Failed to process request",
        }), 500


@bp.route("/sessions/email/verify", methods=["GET"])
def verify_email_token():
    """Verify an email verification token (magic link).

    Query params:
      - token: str (required) - verification token from email
      - db_name: str (default: pepedit)

    Behavior depends on verification kind:
      - attach: Sets email on session, marks verified
      - change_current: Approves change, sends verification to new email
      - change_new: Completes email change

    Returns HTML page or JSON depending on Accept header.
    """
    try:
        token = request.args.get("token")
        db_name = request.args.get("db_name") or "pepedit"

        if not token:
            return _verification_response(
                success=False,
                message="Verification token is required",
            )

        # Validate and use the token (atomic operation)
        doc, error = email_verification_service.validate_and_use_token(
            token=token,
            db_name=db_name,
        )

        if error:
            return _verification_response(success=False, message=error)

        kind = VerificationKind(doc["kind"])
        session_id = doc["session_id"]
        target_email = doc["target_email"]
        metadata = doc.get("metadata") or {}

        if kind == VerificationKind.ATTACH:
            # Attach email to session
            updated = owners_service.set_verified_email(
                owner_id=session_id,
                email=target_email,
                db_name=db_name,
            )
            if not updated:
                return _verification_response(
                    success=False,
                    message="Session no longer exists",
                )

            return _verification_response(
                success=True,
                message="Email verified successfully! Your email is now linked to your session.",
                session_id=session_id,
            )

        elif kind == VerificationKind.CHANGE_CURRENT:
            # First step of change complete - now send to new email
            new_email = metadata.get("new_email")
            if not new_email:
                return _verification_response(
                    success=False,
                    message="Invalid verification request (missing new email)",
                )

            # Create second verification for new email
            _request, new_token = email_verification_service.create_verification_request(
                session_id=session_id,
                kind=VerificationKind.CHANGE_NEW,
                target_email=new_email,
                db_name=db_name,
            )

            # Send verification to new email
            _send_verification_email(
                email=new_email,
                token=new_token,
                kind=VerificationKind.CHANGE_NEW,
                session_id=session_id,
            )

            return _verification_response(
                success=True,
                message=f"Change approved! A verification email has been sent to {new_email}. Please check that inbox to complete the change.",
                pending_step=True,
            )

        elif kind == VerificationKind.CHANGE_NEW:
            # Complete the email change
            updated = owners_service.set_verified_email(
                owner_id=session_id,
                email=target_email,
                db_name=db_name,
            )
            if not updated:
                return _verification_response(
                    success=False,
                    message="Session no longer exists",
                )

            return _verification_response(
                success=True,
                message="Email changed successfully! Your new email is now linked to your session.",
                session_id=session_id,
            )

        else:
            return _verification_response(
                success=False,
                message="Unknown verification type",
            )

    except Exception as e:
        current_app.logger.exception("Email verification failed")
        return _verification_response(
            success=False,
            message="Verification failed due to an internal error",
        )


def _verification_response(
    *,
    success: bool,
    message: str,
    session_id: str | None = None,
    pending_step: bool = False,
) -> tuple:
    """Return verification response as HTML or JSON based on Accept header."""
    # Check if client wants JSON
    accept = request.headers.get("Accept", "")
    wants_json = "application/json" in accept

    frontend_url = current_app.config.get(
        "FRONTEND_URL",
        "https://pep-edit.rpbs.univ-paris-diderot.fr"
    )

    if wants_json:
        data = {
            "status": "success" if success else "error",
            "message": message,
        }
        if session_id:
            data["session_id"] = session_id
        if pending_step:
            data["pending_step"] = True
        return jsonify(data), 200 if success else 400

    # Return HTML page
    status_class = "success" if success else "error"
    status_icon = "✓" if success else "✗"
    redirect_link = ""
    if success and session_id:
        redirect_link = f'<p><a href="{frontend_url}?session_id={session_id}">Go to PEP-EDIT</a></p>'

    html = f"""<!DOCTYPE html>
<html>
<head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Email Verification - PEP-EDIT</title>
    <style>
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            display: flex;
            justify-content: center;
            align-items: center;
            min-height: 100vh;
            margin: 0;
            background: #f5f5f5;
        }}
        .container {{
            background: white;
            padding: 2rem;
            border-radius: 8px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.1);
            text-align: center;
            max-width: 400px;
        }}
        .icon {{
            font-size: 3rem;
            margin-bottom: 1rem;
        }}
        .success .icon {{ color: #22c55e; }}
        .error .icon {{ color: #ef4444; }}
        h1 {{
            margin: 0 0 1rem;
            font-size: 1.5rem;
        }}
        p {{
            color: #666;
            line-height: 1.6;
        }}
        a {{
            color: #3b82f6;
            text-decoration: none;
        }}
        a:hover {{
            text-decoration: underline;
        }}
    </style>
</head>
<body>
    <div class="container {status_class}">
        <div class="icon">{status_icon}</div>
        <h1>{'Verification Successful' if success else 'Verification Failed'}</h1>
        <p>{message}</p>
        {redirect_link}
    </div>
</body>
</html>"""

    return html, 200 if success else 400, {"Content-Type": "text/html"}


@bp.route("/sessions/<session_id>/email/attach/resend", methods=["POST"])
def resend_email_attach(session_id: str):
    """Resend the attach verification email.

    JSON body:
      - db_name: str (default: pepedit)

    Returns:
      - 202: Verification email resent
      - 404: No pending attach request
      - 429: Rate limit exceeded
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        # Find pending attach request
        pending = email_verification_service.get_pending_request_for_session(
            session_id=session_id,
            kind=VerificationKind.ATTACH,
            db_name=db_name,
        )

        if not pending:
            return jsonify({
                "status": "error",
                "message": "No pending attach request found. Use /email/attach/request to start.",
                "code": "NO_PENDING_REQUEST",
            }), 404

        target_email = pending["target_email"]

        # Check rate limits
        allowed, rate_error = email_verification_service.check_rate_limit(
            db_name=db_name,
            session_id=session_id,
            target_email=target_email,
        )
        if not allowed:
            return jsonify({
                "status": "error",
                "message": rate_error,
                "code": "RATE_LIMIT_EXCEEDED",
            }), 429

        # Cancel old request and create new one
        email_verification_service.cancel_pending_requests(
            session_id=session_id,
            kind=VerificationKind.ATTACH,
            db_name=db_name,
        )

        _request, token = email_verification_service.create_verification_request(
            session_id=session_id,
            kind=VerificationKind.ATTACH,
            target_email=target_email,
            db_name=db_name,
        )

        _send_verification_email(
            email=target_email,
            token=token,
            kind=VerificationKind.ATTACH,
            session_id=session_id,
        )

        return jsonify({
            "status": "success",
            "message": "Verification email resent. Please check your inbox.",
            "code": "VERIFICATION_PENDING",
        }), 202

    except Exception as e:
        current_app.logger.exception("Failed to resend attach email")
        return jsonify({
            "status": "error",
            "message": "Failed to process request",
        }), 500


@bp.route("/sessions/<session_id>/email/change/resend", methods=["POST"])
def resend_email_change(session_id: str):
    """Resend the change verification email (for the pending step).

    JSON body:
      - db_name: str (default: pepedit)

    Returns:
      - 202: Verification email resent
      - 404: No pending change request
      - 429: Rate limit exceeded
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        # Find pending change request (either step)
        pending = email_verification_service.get_pending_request_for_session(
            session_id=session_id,
            kind=VerificationKind.CHANGE_CURRENT,
            db_name=db_name,
        )
        if not pending:
            pending = email_verification_service.get_pending_request_for_session(
                session_id=session_id,
                kind=VerificationKind.CHANGE_NEW,
                db_name=db_name,
            )

        if not pending:
            return jsonify({
                "status": "error",
                "message": "No pending change request found. Use /email/change/request to start.",
                "code": "NO_PENDING_REQUEST",
            }), 404

        kind = VerificationKind(pending["kind"])
        target_email = pending["target_email"]
        metadata = pending.get("metadata") or {}

        # Check rate limits
        allowed, rate_error = email_verification_service.check_rate_limit(
            db_name=db_name,
            session_id=session_id,
            target_email=target_email,
        )
        if not allowed:
            return jsonify({
                "status": "error",
                "message": rate_error,
                "code": "RATE_LIMIT_EXCEEDED",
            }), 429

        # Cancel old request and create new one
        email_verification_service.cancel_pending_requests(
            session_id=session_id,
            kind=kind,
            db_name=db_name,
        )

        _request, token = email_verification_service.create_verification_request(
            session_id=session_id,
            kind=kind,
            target_email=target_email,
            db_name=db_name,
            metadata=metadata,
        )

        _send_verification_email(
            email=target_email,
            token=token,
            kind=kind,
            session_id=session_id,
        )

        return jsonify({
            "status": "success",
            "message": "Verification email resent. Please check your inbox.",
            "code": "VERIFICATION_PENDING",
        }), 202

    except Exception as e:
        current_app.logger.exception("Failed to resend change email")
        return jsonify({
            "status": "error",
            "message": "Failed to process request",
        }), 500


@bp.route("/sessions/<session_id>/email/pending/cancel", methods=["POST"])
def cancel_pending_email_verification(session_id: str):
    """Cancel any pending email verification requests for a session.

    JSON body:
      - db_name: str (default: pepedit)

    Returns:
      - 200: Pending requests cancelled (or none existed)
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"

        count = email_verification_service.cancel_pending_requests(
            session_id=session_id,
            db_name=db_name,
        )

        return jsonify({
            "status": "success",
            "message": f"Cancelled {count} pending verification request(s).",
            "data": {"cancelled": count},
        }), 200

    except Exception as e:
        current_app.logger.exception("Failed to cancel pending requests")
        return jsonify({
            "status": "error",
            "message": "Failed to process request",
        }), 500


@bp.route("/sessions/<session_id>/email/status", methods=["GET"])
def get_email_verification_status(session_id: str):
    """Get email verification status for a session.

    Query params:
      - db_name: str (default: pepedit)

    Returns email status and any pending verification info.
    """
    try:
        db_name = request.args.get("db_name") or "pepedit"

        status = owners_service.get_session_email_status(
            owner_id=session_id,
            db_name=db_name,
        )

        if not status:
            return jsonify({"status": "error", "message": "Session not found"}), 404

        # Check for pending requests
        pending = email_verification_service.get_pending_request_for_session(
            session_id=session_id,
            db_name=db_name,
        )

        def _iso(v):
            if v is None:
                return None
            return v.isoformat() + "Z" if hasattr(v, "isoformat") else str(v)

        data = {
            "email": status.get("email"),
            "email_verified": status.get("email_verified", False),
            "email_verified_at": _iso(status.get("email_verified_at")),
            "has_pending_verification": pending is not None,
        }

        if pending:
            data["pending_verification"] = {
                "kind": pending.get("kind"),
                "target_email": pending.get("target_email"),
                "expires_at": _iso(pending.get("expires_at")),
            }

        return jsonify({"status": "success", "data": data}), 200

    except Exception as e:
        current_app.logger.exception("Failed to get email status")
        return jsonify({
            "status": "error",
            "message": "Failed to get email status",
        }), 500


@bp.route("/sessions/recover", methods=["POST"])
def recover_session_by_email_route():
    """Send session ID(s) to the provided email address.

    Two modes:
      1. Recovery (no session_id): sends all sessions associated with the email
      2. Sharing (with session_id): sends only that specific session to the email

    JSON body:
      - email: str (required) - recipient email address
      - session_id: str (optional) - if provided, share this specific session
      - db_name: str (default: pepedit)

    Returns: success/error status (does not reveal if email exists in recovery mode)
    """
    try:
        payload = request.get_json(silent=True) or {}
        db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
        email = payload.get("email")
        session_id = payload.get("session_id")

        if not email or not isinstance(email, str) or not _EMAIL_RE.match(email.strip()):
            return jsonify({"status": "error", "message": "Valid email is required"}), 400

        email = email.strip().lower()

        # Mode 1: Share a specific session
        if session_id:
            doc = owners_service.get_owner_id(owner_id=session_id, db_name=db_name, touch=False)
            if not doc:
                return jsonify({"status": "error", "message": "Session not found"}), 404

            # Build share email
            def _iso(v):
                return v.isoformat() + "Z" if hasattr(v, "isoformat") else str(v) if v else "N/A"

            body = f"""Hello,

Someone has shared a PEP-EDIT session with you.

Session details:
  - Session ID: {session_id}
  - Created: {_iso(doc.get('created_at'))}
  - Expires: {_iso(doc.get('expires_at'))}

To access this session, use the session ID in the application or visit:
{current_app.config.get('FRONTEND_URL', 'https://pep-edit.rpbs.univ-paris-diderot.fr')}?session_id={session_id}

Best regards,
The RPBS platform Team, from PEP-EDIT application
"""
            msg = Message(
                subject="[PEP-EDIT] Session Shared With You",
                recipients=[email],
                body=body,
            )
            mail.send(msg)

            return jsonify({
                "status": "success",
                "data": {"message": "Session has been shared via email."},
            }), 200

        # Mode 2: Recovery - find all sessions for this email
        sessions = owners_service.find_owner_ids_by_email(
            email=email,
            db_name=db_name,
            limit=10,
        )

        # Track session recovery attempt
        try:
            analytics_service.record_event(
                event_type="session_recovered",
                ip=get_client_ip(),
                metadata={"mode": "recovery", "found": bool(sessions)},
                db_name=db_name,
            )
        except Exception:
            pass  # analytics must never break the app

        # Always return success to not leak whether email exists
        if not sessions:
            return jsonify({
                "status": "success",
                "data": {"message": "If sessions exist for this email, they have been sent."},
            }), 200

        # Build and send recovery email
        session_list_text = "\n".join([
            f"  - Session ID: {s['owner_id']}\n"
            f"    Created: {s.get('created_at')}\n"
            f"    Last seen: {s.get('last_seen_at')}\n"
            f"    Expires: {s.get('expires_at')}"
            for s in sessions
        ])

        body = f"""Hello,

You requested to recover your Pepedit session ID(s).

Your sessions associated with this email address:

{session_list_text}

To restore a session, use the session ID in the application or visit:
{current_app.config.get('FRONTEND_URL', 'https://pep-edit.rpbs.univ-paris-diderot.fr')}?session_id=<SESSION_ID>

If you did not request this, you can safely ignore this email.

Best regards,
The RPBS platform Team, from PEP-EDIT application
"""

        msg = Message(
            subject="[PEP-EDIT] Session Recovery",
            recipients=[email],
            body=body,
        )
        mail.send(msg)

        return jsonify({
            "status": "success",
            "data": {"message": "If sessions exist for this email, they have been sent."},
        }), 200

    except Exception as e:
        # Log but don't expose internal errors
        current_app.logger.exception("Failed to send recovery email")
        return jsonify({
            "status": "error",
            "message": "Failed to process recovery request",
        }), 500


@bp.route("/sessions/<session_id>/conformer_jobs", methods=["GET"])
def list_session_conformer_jobs(session_id: str):
    """List conformer jobs for a session.

    Query params:
      - db_name: str (default: pepedit)
      - limit: int (default: 50, max: 200)
      - before: ISO datetime for pagination
    """
    from datetime import datetime
    from app.services.conformer_jobs_service import list_jobs, serialize_job

    db_name = request.args.get("db_name") or "pepedit"
    limit = request.args.get("limit", default=50, type=int)
    before_raw = request.args.get("before")

    before_dt = None
    if before_raw:
        try:
            before_dt = datetime.fromisoformat(before_raw.replace("Z", "+00:00"))
        except Exception:
            return jsonify({"status": "error", "message": "Invalid 'before' (expected ISO datetime)"}), 400

    # Touch the session to extend TTL
    try:
        owners_service.get_owner_id(owner_id=session_id, db_name=db_name, touch=True)
    except Exception:
        pass

    try:
        docs = list_jobs(
            db_name=db_name,
            session_id=session_id,
            limit=limit,
            before=before_dt,
        )
    except Exception as exc:
        current_app.logger.exception("Failed to list jobs for session")
        return jsonify({"status": "error", "message": f"Failed to list jobs: {exc}"}), 500

    items = [serialize_job(d) for d in docs]
    next_before = items[-1]["created_at"] if items else None

    return jsonify({
        "status": "success",
        "data": {"items": items, "next": {"before": next_before}},
    }), 200


