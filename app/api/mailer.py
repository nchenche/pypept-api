import datetime
import re
from flask import Blueprint, current_app, jsonify, request
from flask_mail import Message

from app import mail


bp = Blueprint("mailer", __name__)


_EMAIL_RE = re.compile(r"^[^\s@]+@[^\s@]+\.[^\s@]+$")


def _as_bool(v: str | None, default: bool = False) -> bool:
    if v is None:
        return default
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower()
    return s in {"1", "true", "t", "yes", "y", "on"}


def _read_sdf_payload() -> tuple[str | None, str | None]:
    """Return (filename, sdf_text) from request.

    Supports:
    - multipart/form-data file upload
    - JSON/form field sdf_content
    - raw body
    """
    # multipart
    if request.files:
        file_obj = (
            request.files.get("sdf_file")
            or request.files.get("file")
            or request.files.get("sdf")
            or request.files.get("sdf_content")
            or next(iter(request.files.values()), None)
        )
        if file_obj is not None:
            raw = file_obj.read()
            text = raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
            return getattr(file_obj, "filename", None), text

    payload = request.get_json(silent=True) if request.is_json else None
    payload = payload if isinstance(payload, dict) else {}

    form = request.form if request.form else {}

    sdf_text = (
        payload.get("sdf_content")
        or payload.get("sdf")
        or payload.get("sdf_data")
        or form.get("sdf_content")
        or request.get_data(as_text=True)
        or ""
    )
    return None, sdf_text if isinstance(sdf_text, str) else str(sdf_text)


@bp.route("/monomers/submit", methods=["POST"])
def submit_public_monomer_request():
    """Send a monomer SDF submission email to pepedit maintainers.

    Intended for client-side usage when users want to request adding a monomer
    to the public library.

    Accepts JSON or multipart/form-data.

    Fields:
      - from_email (required)
      - from_name (optional)
      - message (optional)
      - subject (optional)
      - owner_id/user_id (optional)
      - attach_sdf (optional, default true)
      - sdf_content (optional unless attaching)

    Multipart:
      - sdf_file/file/sdf (file upload)

    Returns:
      {status, data:{sent_to, subject, has_sdf}, meta}
    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}
        form = request.form if request.form else {}
        args = request.args

        from_email = payload.get("from_email") or form.get("from_email") or args.get("from_email")
        from_name = payload.get("from_name") or form.get("from_name") or args.get("from_name")
        user_message = payload.get("message") or form.get("message") or args.get("message")
        subject = payload.get("subject") or form.get("subject") or args.get("subject")
        owner_id = payload.get("owner_id") or form.get("owner_id") or args.get("owner_id")
        user_id = payload.get("user_id") or form.get("user_id") or args.get("user_id")

        if not from_email or not isinstance(from_email, str) or not _EMAIL_RE.match(from_email.strip()):
            return jsonify({
                "status": "error",
                "message": "from_email is required and must be a valid email",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        attach_sdf = _as_bool(payload.get("attach_sdf") or form.get("attach_sdf") or args.get("attach_sdf"), default=True)

        filename, sdf_text = _read_sdf_payload()
        sdf_text = sdf_text or ""
        if attach_sdf and not sdf_text.strip():
            return jsonify({
                "status": "error",
                "message": "SDF payload is required (provide sdf_content or upload a file)",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        # Size guard (SDF submissions should be small); fall back to app MAX_CONTENT_LENGTH otherwise.
        max_sdf_bytes = int(current_app.config.get("MAIL_MAX_SDF_BYTES", 2 * 1024 * 1024))
        if sdf_text and len(sdf_text.encode("utf-8", errors="ignore")) > max_sdf_bytes:
            return jsonify({
                "status": "error",
                "message": f"SDF payload too large (max {max_sdf_bytes} bytes)",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 413},
            }), 413

        recipients = current_app.config.get(
            "MAIL_MONOMER_SUBMISSION_RECIPIENTS",
            current_app.config.get("MAIL_CONTACT_RECIPIENTS", ["nicolas.chevrollier@u-paris.fr"]),
        )
        if isinstance(recipients, str):
            recipients = [x.strip() for x in recipients.split(",") if x.strip()]
        if not isinstance(recipients, (list, tuple)) or not recipients:
            return jsonify({
                "status": "error",
                "message": "Server mail recipients are not configured",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
            }), 500

        subject = subject or "[pepedit] Public monomer submission request"

        header_lines = [
            "Public monomer submission request",
            f"Timestamp: {datetime.datetime.now().isoformat()}Z",
            f"From: {from_name + ' ' if from_name else ''}<{from_email}>",
        ]
        if owner_id:
            header_lines.append(f"Owner ID: {owner_id}")
        if user_id:
            header_lines.append(f"User ID: {user_id}")
        header_lines.append("")

        body_parts = ["\n".join(header_lines)]
        if user_message:
            body_parts.append("Message:\n" + str(user_message))
        else:
            body_parts.append("Message:\n(none)")

        if not attach_sdf and sdf_text.strip():
            body_parts.append("\nSDF (inline):\n" + sdf_text)

        body = "\n\n".join(body_parts)

        msg = Message(
            subject=subject,
            recipients=list(recipients),
            body=body,
            reply_to=from_email.strip(),
        )

        if attach_sdf and sdf_text.strip():
            attach_name = filename or "monomer_submission.sdf"
            if not attach_name.lower().endswith(".sdf"):
                attach_name = attach_name + ".sdf"
            msg.attach(attach_name, "chemical/x-mdl-sdfile", sdf_text)

        mail.send(msg)

        return jsonify({
            "status": "success",
            "data": {
                "sent_to": list(recipients),
                "subject": subject,
                "has_sdf": bool(sdf_text.strip()),
                "attached": bool(attach_sdf and sdf_text.strip()),
            },
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Failed to send email: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
