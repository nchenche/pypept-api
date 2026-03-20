import datetime
import json as _json
from flask import Blueprint, request, jsonify, current_app
from pymongo.errors import PyMongoError

from app.lib.monomers import extract_query_parameters
from app.services import monomers_service

from app.services.monomers_crud import ingest_sdf_to_collection, update_monomers, delete_monomers
from app.services import analytics_service
from app.services.utils import get_client_ip
from pypeptdb.database.utils.db_connection import get_db


from pypeptdb.log import get_logger
logger = get_logger(__name__)


bp = Blueprint('monomers', __name__)


def _require_public_admin() -> tuple[dict, int] | None:
    """Enforce admin token for public-monomer write operations.

    Backwards compatible: if PUBLIC_ADMIN_TOKEN is not set, no auth is enforced.
    """
    expected = current_app.config.get("PUBLIC_ADMIN_TOKEN")
    if not expected:
        return None

    provided = request.headers.get("X-Admin-Token")
    if not provided or provided != expected:
        return {
            "status": "error",
            "message": "Forbidden: missing or invalid X-Admin-Token",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 403},
        }, 403
    return None


def _coerce_bool(value, default: bool | None = None) -> bool | None:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    if isinstance(value, str):
        v = value.strip().lower()
        if v in {"1", "true", "t", "yes", "y", "on"}:
            return True
        if v in {"0", "false", "f", "no", "n", "off"}:
            return False
    return default


def _parse_symbols_param(symbols) -> list[str]:
    """Normalise the *symbols* parameter however it was received.

    Handles:
    - A Python list (from JSON body or ``args.getlist``).
    - A JSON-encoded array string, e.g. ``'["A","B"]'`` (common when the
      frontend URL-encodes a JSON array into a query parameter).
    - A plain comma-separated string, e.g. ``'A,B,C'``.
    - A list whose single element is itself a JSON array string or CSV.
    """
    if symbols is None:
        return []

    # If it's already a list/tuple, normalise each element
    if isinstance(symbols, (list, tuple)):
        out: list[str] = []
        for item in symbols:
            out.extend(_parse_symbols_param(item))
        return out

    if not isinstance(symbols, str):
        return []

    s = symbols.strip()
    if not s:
        return []

    # Try JSON array first (handles '["A","B"]')
    if s.startswith("["):
        try:
            parsed = _json.loads(s)
            if isinstance(parsed, list):
                return [str(x).strip() for x in parsed if str(x).strip()]
        except (ValueError, TypeError):
            pass

    # Fallback: plain comma-separated
    return [part.strip() for part in s.split(",") if part.strip()]


@bp.route('/status', methods=['GET'])
def get_monomers_status():
    """Get the status of the monomers database.
    
    Examples:
        GET /api/db/status
    """
    try:
        response = {
            "status": "success",
            "data": "Monomers API is operational.",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z"
            }
        }
        return jsonify(response), 200
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"An unexpected error occurred: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500


@bp.route('/monomers/admin/check', methods=['GET'])
def check_admin_token():
        """Validate the optional public-admin token.

        This is intended for admin UIs to confirm that the `X-Admin-Token` header
        is correct.

        Behavior:
            - If `PUBLIC_ADMIN_TOKEN` is not set, returns 200 with enabled=false.
            - If set, requires `X-Admin-Token` and returns 200 only when valid.

        HTTPIE:
            http GET :5000/api/db/monomers/admin/check X-Admin-Token:YOUR_TOKEN
        """
        expected = current_app.config.get("PUBLIC_ADMIN_TOKEN")
        denied = _require_public_admin()
        if denied:
                return jsonify(denied[0]), denied[1]

        return jsonify({
                "status": "success",
                "data": {
                        "enabled": bool(expected),
                        "authorized": True,
                },
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

@bp.route('/monomers', methods=['GET'])
def get_monomers():
    """Fetch a list of monomers based on query parameters.

    Returns:
        JSON response containing the list of monomers and metadata.

    HTTPIE Examples:
        http GET :5000/api/db/monomers
        http GET :5000/api/db/monomers?filter=m_subtype:cap&limit=10&offset=5&sort_by=MolLogP&order=desc
        http GET :5000/api/db/monomers?ifields=m_name,symbol&efields=image_data

    # search for '_ol' in m_name
        http GET :5000/api/db/monomers?filter=m_name:_ol

    """
    try:
        # Extract query parameters (logic omitted for brevity)
        filters, projection, limit, offset, sort_by, sort_order, text_search = extract_query_parameters(request.args)

        db_name = request.args.get("db_name")
        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        include_images = _coerce_bool(request.args.get("include_images"), default=False) or False
        
        # return jsonify(filters), 200
        
        # Fetch data
        monomers = monomers_service.list_monomers(
            filters,
            projection,
            sort_by,
            sort_order,
            limit,
            offset,
            owner_id=owner_id,
            include_images=include_images,
            db_name=db_name,
        )

        # Build response
        response = {
            "status": "success",
            "data": monomers,
            "meta": {
                "count": len(monomers),
                "limit": limit,
                "offset": offset,
                "total": len(monomers),  # Optional
                "timestamp": datetime.datetime.now().isoformat() + "Z"
            }
        }
        return jsonify(response), 200
    except ValueError:
        return jsonify({
            "status": "error",
            "message": "Invalid query parameter values.",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 400
            }
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"An unexpected error occurred: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500


@bp.route('/monomers/fields', methods=['GET'])
def get_monomers_fields():
    """
    Returns a list of all field names present in the public_monomers collection.
    Useful for clients to see available filter fields.
    """
    try:
        db_name = request.args.get("db_name")
        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        result = monomers_service.get_fields(owner_id=owner_id, db_name=db_name)
        if not result:
            # If the collection is empty, just return an empty list
            return jsonify({
                    "status": "success",
                    "data": [],
                    "meta": {
                        "count": 0,
                        "timestamp": datetime.datetime.now().isoformat() + "Z",
                    }
            }), 200
        
        all_fields = result[0]["allFields"]

        response = {
            "status": "success",
            "data": list(all_fields),
            "meta": {
                "count": len(all_fields),
                "timestamp": datetime.datetime.now().isoformat() + "Z",
            }
        }
        return jsonify(response), 200
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500


@bp.route('/monomers/search', methods=['GET'])
def search_monomers():
    """
    Searches monomers either in a specific field or across all text-indexed fields.
    - ?field=m_name&search=poly  --> specific field regex search
    - ?search=poly               --> full text search (on all indexed fields)
    """
    try:
        filters, projection, limit, offset, sort_by, sort_order, search_text = extract_query_parameters(request.args)

        db_name = request.args.get("db_name")
        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        include_images = _coerce_bool(request.args.get("include_images"), default=False) or False

        documents = monomers_service.search_monomers(
            search_text=search_text,
            projection=projection,
            limit=limit,
            offset=offset,
            owner_id=owner_id,
            include_images=include_images,
            db_name=db_name,
        )

        response = {
            "status": "success",
            "data": documents,
            "meta": {
                "count": len(documents),
                "limit": limit,
                "offset": offset,
                "timestamp": datetime.datetime.now().isoformat() + "Z"
            }
        }
        return jsonify(response), 200

    except ValueError:
        return jsonify({
            "status": "error",
            "message": "Invalid query parameter values.",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400}
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500}
        }), 500


@bp.route('/monomers/exists', methods=['GET'])
def monomers_exists():
    """Check if monomer fields already exist.

    Checks across the public collection and, when owner_id/user_id is provided,
    also the corresponding user collection.

    Query params (or JSON body):
      - symbol: exact match
      - name: matched against m_name (case-insensitive exact)
      - pdb: matched against pdbName (case-insensitive exact)
      - owner_id/user_id: optional (enables user-scope check)
      - db_name: optional

    Example:
      /api/db/monomers/exists?db_name=pepedit&owner_id=...&symbol=A_test&name=Alanine_test&pdb=ALT

    HTTPIE example:
        http GET :5000/api/db/monomers/exists db_name==pepedit owner_id==user_1 symbol==A_test name==Alanine_test pdb==ALT
    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}
        args = request.args

        db_name = payload.get("db_name") or args.get("db_name")
        owner_id = payload.get("owner_id") or args.get("owner_id")
        user_id = payload.get("user_id") or args.get("user_id")

        symbol = payload.get("symbol") or args.get("symbol")
        name = payload.get("name") or payload.get("m_name") or args.get("name") or args.get("m_name")
        pdb = payload.get("pdb") or payload.get("pdbName") or args.get("pdb") or args.get("pdbName")

        result = monomers_service.check_monomer_fields_exist(
            symbol=symbol,
            name=name,
            pdb=pdb,
            owner_id=owner_id,
            user_id=user_id,
            db_name=db_name,
        )

        return jsonify({
            "status": "success",
            "data": result,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/images', methods=['GET'])
def get_monomers_with_image():
    """
    Retrieve monomers with images and properties, supporting filtering, search, and field selection.

    Examples:
        - Get all monomers with images:
            /api/db/monomers/images

        - Filter by monomer subtype and minimum qed:
            /api/db/monomers/images?filter=m_subtype:cap&filter=qed_min:0.5

        - Full-text search for "poly" in name, type, etc.:
            /api/db/monomers/images?search=poly

        - Only return the m_name field:
            /api/db/monomers/images?ifields=m_name

        - Sort by MolLogP descending, limit to 10 results:
            /api/db/monomers/images?sort_by=MolLogP&order=desc&limit=10

        - Combine filters, search, and field selection:
            /api/db/monomers/images?filter=m_type:protein&search=ala&ifields=m_name,symbol

    HTTPIE examples ( from simple to more complex - no properties to filtering to search + sorting ):
        http GET :5000/api/db/monomers/images
        http GET :5000/api/db/monomers/images filter==m_subtype:cap filter==qed_min:0.5
        http GET :5000/api/db/monomers/images search==poly ifields==m_name,symbol order==desc limit==10
        http GET :5000/api/db/monomers/images filter==m_type:protein search==ala ifields==m_name,symbol sort_by==MolLogP order==desc limit==10 offset==5

    Query Parameters:
        filter      - Filtering, e.g. filter=m_subtype:cap or filter=qed_min:0.5
        search      - Text search across indexed fields
        ifields     - Comma-separated list of fields to include
        efields     - Comma-separated list of fields to exclude
        sort_by     - Field to sort by
        order       - asc or desc
        limit       - Max number of results
        offset      - Skip this many results

    Returns:
        JSON response with filtered monomers, images, and metadata.
    """
    try:
        filters, projection, limit, offset, sort_by, sort_order, search_text = extract_query_parameters(request.args)

        db_name = request.args.get("db_name")
        owner_id = request.args.get("owner_id") or request.args.get("user_id")

        documents, metadata = monomers_service.get_monomers_with_image(
            filters=filters,
            projection=projection,
            sort_by=sort_by,
            sort_order=sort_order,
            limit=limit,
            offset=offset,
            search_text=search_text,
            owner_id=owner_id,
            db_name=db_name,
        )

        response = {
            "status": "success",
            "data": documents,
            "min_max_values": metadata,
            "meta": {
                "count": len(documents),
                "limit": limit,
                "offset": offset,
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "filters": filters,
                "projection": projection,
                "search_text": search_text,
            }
        }
        return jsonify(response), 200

    except ValueError:
        return jsonify({
            "status": "error",
            "message": "Invalid query parameter values.",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400}
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500}
        }), 500
    

@bp.route("/monomers/add", methods=["POST"])
def add_monomers_route():
    """ Add monomers from SDF payload to the database.
    
    Expects raw SDF text in the request body.

    Returns JSON response with number of affected documents.

    HTTPIE Examples:
        # Raw SDF body + query params (recommended)
        http POST :5000/api/db/monomers/add db_name==test_db scope==public write_mode==upsert < ./path/to/monomers.sdf

        # Raw SDF body + owner_id (scope will be forced to "user")
        http POST :5000/api/db/monomers/add db_name==test_db owner_id==user_1 < ./path/to/monomers.sdf

        # Multipart form upload (requires --form)
        http --form POST :5000/api/db/monomers/add db_name==test_db owner_id==user_1 sdf_content@./path/to/monomers.sdf

        # Multipart form upload with backfill_canonic (requires --form)
        http --form POST :5000/api/db/monomers/add db_name==test_db owner_id==user_1 backfill_canonic==true sdf_content@./path/to/monomers.sdf

        # rpbs_staff exception (scope forced to "public")
        http POST :5000/api/db/monomers/add db_name==test_db owner_id==rpbs_staff < ./path/to/monomers.sdf

    CURL Examples:
    curl -X POST "http://localhost:5000/api/db/monomers/add" -H "Content-Type: application/json" -d @payload.json
    where payload.json contains:
    {
        "db_name": "test_db",
        "owner_id": "user_1",
        "sdf_content": "<SDF data here>",
        "scope": "user",
        "write_mode": "upsert",
        "backfill_canonic": true
    }

    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}

        args = request.args

        # When client uses multipart/form-data (httpie --form with sdf_content@file),
        # the raw body includes MIME boundaries/headers. Read the file content instead.
        sdf_from_file = None
        if request.files:
            file_obj = (
                request.files.get("sdf_content")
                or request.files.get("file")
                or request.files.get("sdf")
                or next(iter(request.files.values()), None)
            )
            if file_obj is not None:
                raw = file_obj.read()
                if isinstance(raw, bytes):
                    sdf_from_file = raw.decode("utf-8", errors="replace")
                else:
                    sdf_from_file = str(raw)

        # Accept SDF as raw body (common) OR in JSON payload.
        sdf_data = (
            payload.get("sdf_content")
            or payload.get("sdf")
            or payload.get("sdf_data")
            or (request.form.get("sdf_content") if request.form else None)
            or sdf_from_file
            or request.get_data(as_text=True)
            or ""
        )
        if not isinstance(sdf_data, str) or not sdf_data.strip():
            return jsonify({
                "status": "error",
                "message": "SDF payload is required",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        # Accept options from query params OR JSON payload.
        # Query params are strings; JSON can carry native booleans.
        form = request.form if request.form else {}
        db_name = payload.get("db_name") or args.get("db_name") or form.get("db_name") or "test_db"
        owner_id = payload.get("owner_id") or args.get("owner_id") or form.get("owner_id")
        scope_raw = payload.get("scope") or args.get("scope") or form.get("scope")
        scope = scope_raw or "public"
        write_mode = payload.get("write_mode") or args.get("write_mode") or form.get("write_mode") or "upsert"
        backfill_canonic = _coerce_bool(payload.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(args.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(form.get("backfill_canonic"), default=True)
        skip_invalid = _coerce_bool(
            payload.get("skip_invalid") or args.get("skip_invalid") or form.get("skip_invalid"),
            default=False,
        )

        # Optional collection name overrides (maps to monomers_service.MonomerCollections)
        collections_payload = payload.get("collections")
        public_collection = payload.get("public_collection") or args.get("public_collection") or form.get("public_collection")
        user_collection = payload.get("user_collection") or args.get("user_collection") or form.get("user_collection")
        if isinstance(collections_payload, dict):
            public_collection = public_collection or collections_payload.get("public")
            user_collection = user_collection or collections_payload.get("user")
        collections = monomers_service.MonomerCollections(
            public=public_collection or monomers_service.MonomerCollections().public,
            user=user_collection or monomers_service.MonomerCollections().user,
        )

        # return received params as json for debugging
        received_params = {
            "db_name": db_name,
            "owner_id": owner_id,
            "scope": scope,
            "write_mode": write_mode,
            "backfill_canonic": backfill_canonic,
            "collections": {
                "public": collections.public,
                "user": collections.user,
            },
            "sdf_data_snippet": sdf_data[:100] + ("..." if len(sdf_data) > 100 else ""),
        }

        # Enforce owner_id/scope rules:
        # - if owner_id is given: scope must be 'user'
        # - except if owner_id == 'rpbs_staff': force scope to 'public'
        if owner_id:
            if owner_id == "rpbs_staff":
                scope = "public"
            else:
                if scope_raw and scope_raw != "user":
                    return jsonify({
                        "status": "error",
                        "message": "If owner_id is provided, scope must be 'user' (except owner_id='rpbs_staff').",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400
                scope = "user"

        if scope not in {"public", "user"}:
            return jsonify({
                "status": "error",
                "message": "scope must be 'public' or 'user'",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400
        if scope == "user" and not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id is required for user scope",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        affected = monomers_service.add_monomers_from_sdf(
            db_name=db_name,
            sdf_content=sdf_data,
            scope=scope,
            owner_id=owner_id,
            collections=collections,
            write_mode=write_mode,
            backfill_canonic=bool(backfill_canonic),
            skip_invalid=bool(skip_invalid),
        )

        return jsonify({
            "status": "success",
            "message": "Monomer(s) successfully added to the database.",
            "data": {"affected": affected["added"], "skipped": affected["skipped"]},
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "params": received_params,
            },
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "params": received_params,
            },
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Error during ingestion: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "params": received_params,
            },
        }), 500



@bp.route('/monomers/update', methods=['PATCH'])
def patch_monomers():
    """Update monomer documents.

    Expects JSON body with:
    - targets: str | list[str] | dict[id -> updateSpec]
    - collection: optional (default public_monomers)
    - set_fields/unset_fields/... or raw_update
    - extra_filter: optional (e.g. {"owner_id": "user_1"} for user_monomers)
    """
    try:
        payload = request.get_json(silent=True) or {}
        if "targets" not in payload or payload.get("targets") in (None, ""):
            return jsonify({
                "status": "error",
                "message": "Missing required field: targets",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400
        db_name = payload.get("db_name") or request.args.get("db_name")
        db = get_db(name=db_name) if db_name else get_db()

        collection = payload.get("collection", "public_monomers")
        id_field = payload.get("id_field", "_id")
        set_fields = payload.get("set_fields") if isinstance(payload.get("set_fields"), dict) else None
        if isinstance(set_fields, dict) and "id_field" in set_fields:
            set_fields = dict(set_fields)
            set_fields.pop("id_field", None)
        unset_fields = payload.get("unset_fields")

        # For pypeptdb >= current, the preferred update semantics are:
        # update == recreate from stored SDF (SD-tag edits + re-ingest).
        # We enable this for public_monomers and per-user collections (user_<owner_id>),
        # but keep legacy shared user_monomers on the older patch+sync path.
        collection_str = str(collection)

        # Optional admin guard for public monomer modifications.
        if collection_str == "public_monomers":
            denied = _require_public_admin()
            if denied:
                return jsonify(denied[0]), denied[1]

        is_monomers_collection = (
            collection_str == "public_monomers" or collection_str == "user_monomers" or collection_str.startswith("user_")
        )
        sdf_driven_allowed = (
            collection_str == "public_monomers" or (collection_str.startswith("user_") and collection_str != "user_monomers")
        )
        extra_filter = payload.get("extra_filter")

        if is_monomers_collection and sdf_driven_allowed:
            # Normalize tag updates.
            targets = payload.get("targets")
            per_target: dict[str, dict] = {}

            if isinstance(targets, dict):
                for k, v in targets.items():
                    if not isinstance(v, dict):
                        return jsonify({
                            "status": "error",
                            "message": "When targets is a dict, each value must be an object.",
                            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                        }), 400
                    if "set_fields" in v or "unset_fields" in v:
                        tag_updates = {}
                        if isinstance(v.get("set_fields"), dict):
                            tag_updates.update(v["set_fields"])
                        if isinstance(v.get("unset_fields"), (list, tuple)):
                            for tag in v["unset_fields"]:
                                tag_updates[str(tag)] = None
                        per_target[str(k)] = tag_updates
                    else:
                        per_target[str(k)] = dict(v)
            else:
                tag_updates: dict[str, object] = {}
                if isinstance(set_fields, dict):
                    tag_updates.update(set_fields)
                if isinstance(unset_fields, (list, tuple)):
                    for tag in unset_fields:
                        tag_updates[str(tag)] = None
                if not tag_updates:
                    return jsonify({
                        "status": "error",
                        "message": "No tag updates provided (use set_fields/unset_fields, or dict targets).",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400
                if isinstance(targets, str):
                    per_target = {targets: tag_updates}
                elif isinstance(targets, (list, tuple)):
                    per_target = {str(t): dict(tag_updates) for t in targets}
                else:
                    return jsonify({
                        "status": "error",
                        "message": "targets must be a string, list, or dict.",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400

            # Run SDF-driven update/recreate.
            from pypeptdb.database.ingestion import crud as pypept_ingest_crud

            scope_filter = extra_filter if isinstance(extra_filter, dict) else None
            results: list[dict] = []
            updated = 0
            renamed = 0

            for source_id, tag_updates in per_target.items():
                desired_symbol = None
                if isinstance(tag_updates, dict):
                    tag_updates = monomers_service.normalize_monomer_tag_updates(tag_updates)
                    desired_symbol = tag_updates.get("symbol") or tag_updates.get("m_abbr") or tag_updates.get("_id")
                    # `_id` is not an SD tag; treat it as alias for symbol.
                    if "_id" in tag_updates:
                        tag_updates = dict(tag_updates)
                        tag_updates.pop("_id", None)

                if desired_symbol is not None and str(desired_symbol) != str(source_id):
                    if id_field not in {"_id", "symbol"}:
                        return jsonify({
                            "status": "error",
                            "message": "Renaming requires id_field to be '_id' or 'symbol' for SDF-driven updates.",
                            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                        }), 400
                    res = pypept_ingest_crud.rename_monomer_symbol(
                        db,
                        source_symbol=str(source_id),
                        new_symbol=str(desired_symbol),
                        collection=collection_str,
                        scope_filter=scope_filter,
                        delete_source=True,
                        allow_target_overwrite=False,
                        backfill_canonic=True,
                    )
                    renamed += 1
                    results.append(res)
                else:
                    res = pypept_ingest_crud.recreate_monomer_from_sdf(
                        db,
                        source_id=str(source_id),
                        tag_updates=tag_updates,
                        collection=collection_str,
                        id_field=id_field,
                        scope_filter=scope_filter,
                        delete_source=False,
                        allow_target_overwrite=False,
                        backfill_canonic=True,
                    )
                    updated += 1
                    results.append(res)

            return jsonify({
                "status": "success",
                "data": {"updated": updated, "renamed": renamed, "results": results},
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
            }), 200

        # If updating identity fields, `_id` is immutable; use insert+delete rename.
        rename_requested = False
        desired_symbol = None
        if is_monomers_collection and isinstance(set_fields, dict):
            candidates = [set_fields.get("symbol"), set_fields.get("m_abbr"), set_fields.get("_id")]
            candidates = [c for c in candidates if c not in (None, "")]
            if candidates:
                desired_symbol = str(candidates[0])
                if any(str(c) != desired_symbol for c in candidates):
                    return jsonify({
                        "status": "error",
                        "message": "If updating symbol/m_abbr/_id, they must all match.",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400
                set_fields = dict(set_fields)
                set_fields["symbol"] = desired_symbol
                set_fields["m_abbr"] = desired_symbol
                # Never attempt to update _id via update operators.
                set_fields.pop("_id", None)
                rename_requested = True

        targets = payload.get("targets")
        if rename_requested:
            # Only allow rename for exactly one target to avoid collisions.
            if not isinstance(targets, str):
                return jsonify({
                    "status": "error",
                    "message": "Renaming requires targets to be a single string",
                    "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                }), 400

            res = monomers_service.rename_monomer_document(
                db,
                collection=collection,
                id_field=id_field,
                target=str(targets),
                desired_symbol=str(desired_symbol),
                scope_filter=extra_filter if isinstance(extra_filter, dict) else None,
                set_fields=set_fields,
                unset_fields=unset_fields,
                raw_update=payload.get("raw_update"),
                touch_updated_at=bool(payload.get("touch_updated_at", True)),
            )
        else:
            # Never attempt to update _id via update operators.
            if isinstance(set_fields, dict) and "_id" in set_fields:
                set_fields = dict(set_fields)
                set_fields.pop("_id", None)

            raw_update = payload.get("raw_update")
            if isinstance(raw_update, dict) and isinstance(raw_update.get("$set"), dict) and "_id" in raw_update["$set"]:
                raw_update = dict(raw_update)
                raw_set = dict(raw_update.get("$set") or {})
                raw_set.pop("_id", None)
                raw_update["$set"] = raw_set

            res = update_monomers(
                db,
                targets,
                collection=collection,
                id_field=id_field,
                scope_filter=extra_filter,
                set_fields=set_fields,
                unset_fields=unset_fields,
                rename_fields=payload.get("rename_fields"),
                inc_fields=payload.get("inc_fields"),
                push_fields=payload.get("push_fields"),
                pull_fields=payload.get("pull_fields"),
                add_to_set_fields=payload.get("add_to_set_fields"),
                raw_update=raw_update,
                upsert=bool(payload.get("upsert", False)),
                ordered=bool(payload.get("ordered", False)),
                touch_updated_at=bool(payload.get("touch_updated_at", True)),
                allow_id_update=False,
            )

        # Fix SDF tags to reflect updated fields (only if tags exist in stored SDF)
        if is_monomers_collection:
            keys: set[str] = set()
            if isinstance(set_fields, dict):
                keys.update(set_fields.keys())
            if isinstance(unset_fields, (list, tuple)):
                keys.update([str(x) for x in unset_fields])
            keys.update({"symbol", "m_abbr", "_id"})

            if isinstance(targets, str):
                target_ids = [targets]
            elif isinstance(targets, (list, tuple)):
                target_ids = [str(x) for x in targets]
            elif isinstance(targets, dict):
                target_ids = [str(x) for x in targets.keys()]
            else:
                target_ids = []

            # If we renamed, sync using the new symbol (single-doc only).
            if rename_requested and desired_symbol:
                target_ids = [str(desired_symbol)]

            if target_ids:
                match_query = {id_field: {"$in": target_ids}}
                if isinstance(extra_filter, dict) and extra_filter:
                    match_query = {"$and": [match_query, extra_filter]}
                monomers_service.sync_sdf_tags_in_collection(
                    db,
                    collection=collection,
                    match_query=match_query,
                    keys=keys,
                )

        return jsonify({
            "status": "success",
            "data": res,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200
    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route("/monomers/delete", methods=["DELETE"])
def delete_monomers_route():
    """ Delete monomers by symbols.

    Expects JSON body with:
    - db_name: optional (default "test_db")
    - symbols: list of monomer symbols to delete
    - scope: optional (default "public")
    - owner_id: optional (required if scope is "user")

    Returns JSON response with number of deleted documents.

    HTTPIE Examples:
        http DELETE :5000/api/db/monomers/delete db_name==test_db scope==public symbols:='["A", "B", "C"]'
        http DELETE :5000/api/db/monomers/delete db_name==test_db owner_id==user_1 symbols:='["A", "B", "C"]'
    CURL Examples:
        curl -X DELETE "http://localhost:5000/api/db/monomers/delete" -H "Content-Type: application/json" -d @payload.json
    where payload.json contains:
    {
        "db_name": "test_db",
        "symbols": ["A", "B", "C"],
        "scope": "public"
    }    
    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}
        args = request.args
        form = request.form if request.form else {}

        db_name = payload.get("db_name") or args.get("db_name") or form.get("db_name") or "test_db"
        owner_id = payload.get("owner_id") or args.get("owner_id") or form.get("owner_id")
        scope_raw = payload.get("scope") or args.get("scope") or form.get("scope")
        scope = scope_raw or "public"

        # Symbols can be provided as:
        # - JSON list: {"symbols": ["A", "B"]}
        # - JSON string: {"symbols": "A,B"}
        # - query params: ?symbols=A&symbols=B or ?symbols=A,B
        symbols = payload.get("symbols")
        if symbols in (None, ""):
            symbols = form.get("symbols")
        if symbols in (None, ""):
            symbols = args.getlist("symbols")
            if not symbols:
                symbols = args.get("symbols")

        symbols_list = _parse_symbols_param(symbols)

        if not symbols_list:
            raise ValueError("symbols is required")

        # Enforce owner_id/scope rules:
        # - if owner_id is given: scope must be 'user'
        # - except if owner_id == 'rpbs_staff': force scope to 'public'
        if owner_id:
            if owner_id == "rpbs_staff":
                scope = "public"
            else:
                if scope_raw and scope_raw != "user":
                    raise ValueError("If owner_id is provided, scope must be 'user' (except owner_id='rpbs_staff').")
                scope = "user"

        # Optional admin guard for public monomer deletions.
        if scope == "public":
            denied = _require_public_admin()
            if denied:
                return jsonify(denied[0]), denied[1]

        result = monomers_service.delete_monomers_api(
            db_name=db_name,
            symbols=symbols_list,
            scope=scope,
            owner_id=owner_id,
        )

        return jsonify({
            "status": "success",
            "message": "Monomer(s) deleted.",
            "data": result,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['GET'])
def list_personal_monomers_route():
    """List monomers from the user scope only.

    Same query style as GET /monomers, but requires owner_id/user_id and does NOT
    include public monomers.

    Examples:
      /api/db/monomers/personal?owner_id=user_1
      /api/db/monomers/personal?owner_id=user_1&filter=m_type:protein&limit=50

    HTTPIE examples:
        # include image_binary fields
        http GET :5000/api/db/monomers/personal owner_id==user_1 ifields==m_name,symbol,image_binary limit==5
    """
    try:
        filters, projection, limit, offset, sort_by, sort_order, _ = extract_query_parameters(request.args)

        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id (or user_id) is required",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only and has no personal monomers",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = request.args.get("db_name", type=str) or "pepedit"

        monomers = monomers_service.list_personal_monomers(
            filters,
            projection,
            sort_by,
            sort_order,
            limit,
            offset,
            owner_id=owner_id,
            db_name=db_name,
        )

        return jsonify({
            "status": "success",
            "data": monomers,
            "meta": {
                "count": len(monomers),
                "limit": limit,
                "offset": offset,
                "timestamp": datetime.datetime.now().isoformat() + "Z",
            },
        }), 200
    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['POST'])
def create_personal_monomers_route():
    """Create one or multiple personal monomers (user scope only).

    Expects SDF content (raw body, JSON, form, or multipart file) and requires owner_id.

    HTTPIE:
      http POST :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 < ./monomers.sdf
      http --form POST :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 sdf_content@./monomers.sdf
    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}

        args = request.args
        form = request.form if request.form else {}

        # multipart file support
        sdf_from_file = None
        if request.files:
            file_obj = (
                request.files.get("sdf_content")
                or request.files.get("file")
                or request.files.get("sdf")
                or next(iter(request.files.values()), None)
            )
            if file_obj is not None:
                raw = file_obj.read()
                sdf_from_file = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else str(raw)

        sdf_data = (
            payload.get("sdf_content")
            or payload.get("sdf")
            or payload.get("sdf_data")
            or (form.get("sdf_content") if form else None)
            or sdf_from_file
            or request.get_data(as_text=True)
            or ""
        )
        if not isinstance(sdf_data, str) or not sdf_data.strip():
            return jsonify({
                "status": "error",
                "message": "SDF payload is required",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = payload.get("db_name") or args.get("db_name") or form.get("db_name") or "test_db"
        owner_id = payload.get("owner_id") or args.get("owner_id") or form.get("owner_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id is required",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only; use /monomers/add for public monomers",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        backfill_canonic = _coerce_bool(payload.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(args.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(form.get("backfill_canonic"), default=True)
        skip_invalid = _coerce_bool(
            payload.get("skip_invalid") or args.get("skip_invalid") or form.get("skip_invalid"),
            default=False,
        )

        affected = monomers_service.add_monomers_from_sdf(
            db_name=db_name,
            sdf_content=sdf_data,
            scope="user",
            owner_id=owner_id,
            write_mode="upsert",
            backfill_canonic=bool(backfill_canonic),
            skip_invalid=bool(skip_invalid),
        )

        # Track personal monomer creation
        try:
            analytics_service.record_event(
                event_type="monomer_create",
                ip=get_client_ip(),
                session_id=owner_id,
                metadata={"count": affected["added"], "scope": "personal"},
                db_name=db_name,
            )
        except Exception:
            pass  # analytics must never break the app

        return jsonify({
            "status": "success",
            "message": "Personal monomer(s) successfully created.",
            "data": {"affected": affected["added"], "skipped": affected["skipped"]},
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 201

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Error during ingestion: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['PATCH'])
def update_personal_monomers_route():
    """Update personal monomers (user scope only).

        Expects JSON body with:
            - owner_id (required)
            - db_name (optional; default test_db)
            - targets (required): str | list[str] | dict[id -> tag_updates]
            - SD-tag edits via:
                    - set_fields (dict[tag -> value]) and/or unset_fields (list[tag])
                    - OR per-target tag_updates in targets (dict[id -> dict[tag -> value]])

    Default id_field is 'symbol'. For legacy shared user_monomers collection the
    update is scoped by owner_id.

        HTTPIE examples:
          http PATCH :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 targets:='["A", "B"]' set_fields:='{"m_name": "New Name"}'
          http PATCH :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 targets:='{"A": {"set_fields": {"m_name": "Name A"}}, "B": {"unset_fields": ["m_description"]}}'
    """
    try:
        payload = request.get_json(silent=True) or {}

        owner_id = payload.get("owner_id") or request.args.get("owner_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id is required",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only and has no personal monomers",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        if "targets" not in payload or payload.get("targets") in (None, ""):
            return jsonify({
                "status": "error",
                "message": "Missing required field: targets",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = payload.get("db_name") or request.args.get("db_name") or "test_db"

        set_fields = payload.get("set_fields") if isinstance(payload.get("set_fields"), dict) else None
        if set_fields:
            candidates = [set_fields.get("symbol"), set_fields.get("m_abbr"), set_fields.get("_id")]
            candidates = [c for c in candidates if c not in (None, "")]
            if candidates:
                desired = str(candidates[0])
                if any(str(c) != desired for c in candidates):
                    return jsonify({
                        "status": "error",
                        "message": "If updating symbol/m_abbr/_id, they must all match.",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400
                set_fields = dict(set_fields)
                set_fields["symbol"] = desired
                set_fields["m_abbr"] = desired
                # `_id` is not an SD tag; treat it as alias for symbol.
                set_fields.pop("_id", None)

        # If targets is per-id mapping, accept either direct tag_updates dict or
        # a legacy {set_fields, unset_fields} style object and normalize it.
        targets = payload.get("targets")
        if isinstance(targets, dict):
            normalized: dict[str, dict] = {}
            for k, v in targets.items():
                if not isinstance(v, dict):
                    return jsonify({
                        "status": "error",
                        "message": "When targets is a dict, each value must be an object.",
                        "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
                    }), 400
                if "set_fields" in v or "unset_fields" in v:
                    tag_updates = {}
                    if isinstance(v.get("set_fields"), dict):
                        tag_updates.update(v["set_fields"])
                    if isinstance(v.get("unset_fields"), (list, tuple)):
                        for tag in v["unset_fields"]:
                            tag_updates[str(tag)] = None
                    normalized[str(k)] = tag_updates
                else:
                    normalized[str(k)] = dict(v)
            targets = normalized

        res = monomers_service.update_personal_monomers(
            db_name=db_name,
            owner_id=owner_id,
            targets=targets,
            id_field=payload.get("id_field") or "symbol",
            set_fields=set_fields,
            unset_fields=payload.get("unset_fields"),
            rename_fields=payload.get("rename_fields"),
            inc_fields=payload.get("inc_fields"),
            push_fields=payload.get("push_fields"),
            pull_fields=payload.get("pull_fields"),
            add_to_set_fields=payload.get("add_to_set_fields"),
            raw_update=payload.get("raw_update"),
            upsert=bool(payload.get("upsert", False)),
            ordered=bool(payload.get("ordered", False)),
            touch_updated_at=bool(payload.get("touch_updated_at", True)),
            allow_id_update=False,
        )

        return jsonify({
            "status": "success",
            "data": res,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['DELETE'])
def delete_personal_monomers_route():
    """Delete personal monomers (user scope only).

    Requires owner_id and symbols.

    HTTPIE:
      http DELETE :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 symbols==A,B
      http DELETE :5000/api/db/monomers/personal db_name==test_db owner_id==user_1 symbols:='["A","B"]'
    """
    try:
        payload = request.get_json(silent=True) if request.is_json else None
        payload = payload if isinstance(payload, dict) else {}
        args = request.args
        form = request.form if request.form else {}

        db_name = payload.get("db_name") or args.get("db_name") or form.get("db_name") or "test_db"
        owner_id = payload.get("owner_id") or args.get("owner_id") or form.get("owner_id")
        if not owner_id:
            raise ValueError("owner_id is required")
        if owner_id == "rpbs_staff":
            raise ValueError("owner_id='rpbs_staff' is public-only")

        symbols = payload.get("symbols")
        if symbols in (None, ""):
            symbols = form.get("symbols")
        if symbols in (None, ""):
            symbols = args.getlist("symbols")
            if not symbols:
                symbols = args.get("symbols")

        symbols_list = _parse_symbols_param(symbols)

        if not symbols_list:
            raise ValueError("symbols is required")

        result = monomers_service.delete_monomers_api(
            db_name=db_name,
            symbols=symbols_list,
            scope="user",
            owner_id=owner_id,
        )

        return jsonify({
            "status": "success",
            "message": "Personal monomer(s) deleted.",
            "data": result,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


# ---------------------------------------------------------------------------
# Public-only endpoints (session-free, no owner_id required)
# ---------------------------------------------------------------------------

@bp.route('/monomers/public', methods=['GET'])
def get_public_monomers():
    """List monomers from the public collection only (no session/owner required).

    Supports the same query parameters as the main /monomers endpoint:
        ifields, efields, filter, sort_by, order, limit, offset, include_images.

    HTTPIE Examples:
        http GET :5000/api/db/monomers/public
        http GET :5000/api/db/monomers/public?ifields=symbol,m_name,smiles
        http GET :5000/api/db/monomers/public?filter=m_subtype:cap&limit=20
    """
    try:
        filters, projection, limit, offset, sort_by, sort_order, text_search = extract_query_parameters(request.args)

        db_name = request.args.get("db_name")
        include_images = _coerce_bool(request.args.get("include_images"), default=False) or False

        monomers = monomers_service.list_monomers(
            filters,
            projection,
            sort_by,
            sort_order,
            limit,
            offset,
            owner_id=None,
            include_images=include_images,
            db_name=db_name,
        )

        return jsonify({
            "status": "success",
            "data": monomers,
            "meta": {
                "count": len(monomers),
                "limit": limit,
                "offset": offset,
                "timestamp": datetime.datetime.now().isoformat() + "Z",
            },
        }), 200

    except ValueError:
        return jsonify({
            "status": "error",
            "message": "Invalid query parameter values.",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"An unexpected error occurred: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/public/<identifier>', methods=['GET'])
def get_public_monomer(identifier):
    """Fetch a single monomer from the public collection by _id or symbol.

    Supports field projection via ifields/efields query parameters.

    HTTPIE Examples:
        http GET :5000/api/db/monomers/public/Ala
        http GET :5000/api/db/monomers/public/Ala?ifields=symbol,m_name,smiles,m_type
    """
    try:
        _, projection, *__ = extract_query_parameters(request.args)

        db_name = request.args.get("db_name")

        monomer = monomers_service.get_public_monomer(
            identifier,
            projection=projection,
            db_name=db_name,
        )

        if monomer is None:
            return jsonify({
                "status": "error",
                "message": f"Monomer '{identifier}' not found in public collection.",
                "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 404},
            }), 404

        return jsonify({
            "status": "success",
            "data": monomer,
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z"},
        }), 200

    except ValueError:
        return jsonify({
            "status": "error",
            "message": "Invalid query parameter values.",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"An unexpected error occurred: {str(e)}",
            "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 500},
        }), 500