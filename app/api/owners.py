from __future__ import annotations

from flask import Blueprint, jsonify, request
from pymongo.errors import DuplicateKeyError, PyMongoError

from app.services import owners_service


bp = Blueprint("owners", __name__)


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
