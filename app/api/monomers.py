import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from app.lib.monomers import extract_query_parameters
from app.services import monomers_service

from app.services.monomers_crud import ingest_sdf_to_collection, update_monomers, delete_monomers
from pypeptdb.database.utils.db_connection import get_db


from pypeptdb.log import get_logger
logger = get_logger(__name__)


bp = Blueprint('monomers', __name__)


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

@bp.route('/monomers', methods=['GET'])
def get_monomers():
    """Fetch a list of monomers based on query parameters.

    Returns:
        JSON response containing the list of monomers and metadata.

    Examples:
        - Get all monomers:
            /api/db/monomers
        - Filter by monomer type:
            /api/db/monomers?filter=m_type:protein
        - Search by name:
            /api/db/monomers?search=alanine
        - Select specific fields:
            /api/db/monomers?ifields=m_name,symbol
        - Sort by molecular weight:
            /api/db/monomers?sort_by=MolWt&order=asc
        - Pagination:
            /api/db/monomers?limit=10&offset=20
        - Return only specific fields:
            /api/db/monomers?ifields=m_name,symbol
    """
    try:
        # Extract query parameters (logic omitted for brevity)
        filters, projection, limit, offset, sort_by, sort_order, text_search = extract_query_parameters(request.args)

        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        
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
        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        result = monomers_service.get_fields(owner_id=owner_id)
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

        owner_id = request.args.get("owner_id") or request.args.get("user_id")

        documents = monomers_service.search_monomers(
            search_text=search_text,
            projection=projection,
            limit=limit,
            offset=offset,
            owner_id=owner_id,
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
    

# @bp.route('/monomers/add', methods=['POST'])
# def add_monomers():
#     try:
#         sdf_data = request.get_data(as_text=True) or ''
#         if not sdf_data.strip():
#             return jsonify({
#                 "status": "error",
#                 "message": "SDF payload is required",
#                 "meta": {"timestamp": datetime.datetime.now().isoformat() + "Z", "error_code": 400},
#             }), 400
#         affected = ingest_sdf_to_collection(sdf_content=sdf_data, collection="public_monomers")
#         return jsonify({
#             "status": "success",
#             "message": "Monomer(s) successfully added to the database.",
#             "data": {"affected": affected},
#             "meta": {
#                 "timestamp": datetime.datetime.now().isoformat() + "Z"
#             }
#         }), 200
#     except Exception as e:
#         return jsonify({
#             "status": "error",
#             "message": f"Error during ingestion: {str(e)}",
#             "meta": {
#                 "timestamp": datetime.datetime.now().isoformat() + "Z",
#                 "error_code": 500
#             }
#         }), 500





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
        )

        return jsonify({
            "status": "success",
            "message": "Monomer(s) successfully added to the database.",
            "data": {"affected": affected},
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
        db = get_db()

        res = update_monomers(
            db,
            payload.get("targets"),
            collection=payload.get("collection", "public_monomers"),
            id_field=payload.get("id_field", "_id"),
            set_fields=payload.get("set_fields"),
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
            allow_id_update=bool(payload.get("allow_id_update", False)),
            extra_filter=payload.get("extra_filter"),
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

        if isinstance(symbols, str):
            symbols_list = [s.strip() for s in symbols.split(",") if s.strip()]
        elif isinstance(symbols, (list, tuple)):
            symbols_list = [str(s).strip() for s in symbols if str(s).strip()]
        else:
            symbols_list = []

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
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['GET'])
def list_personal_monomers_route():
    """List monomers from the user scope only.

    Same query style as GET /monomers, but requires owner_id/user_id and does NOT
    include public monomers.

    Examples:
      /api/db/monomers/personal?owner_id=user_1
      /api/db/monomers/personal?owner_id=user_1&filter=m_type:protein&limit=50
    """
    try:
        filters, projection, limit, offset, sort_by, sort_order, _ = extract_query_parameters(request.args)

        owner_id = request.args.get("owner_id") or request.args.get("user_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id (or user_id) is required",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only and has no personal monomers",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = request.args.get("db_name")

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
                "timestamp": datetime.datetime.utcnow().isoformat() + "Z",
            },
        }), 200
    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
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
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = payload.get("db_name") or args.get("db_name") or form.get("db_name") or "test_db"
        owner_id = payload.get("owner_id") or args.get("owner_id") or form.get("owner_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id is required",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only; use /monomers/add for public monomers",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400

        backfill_canonic = _coerce_bool(payload.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(args.get("backfill_canonic"), default=None)
        if backfill_canonic is None:
            backfill_canonic = _coerce_bool(form.get("backfill_canonic"), default=True)

        affected = monomers_service.add_monomers_from_sdf(
            db_name=db_name,
            sdf_content=sdf_data,
            scope="user",
            owner_id=owner_id,
            write_mode="upsert",
            backfill_canonic=bool(backfill_canonic),
        )

        return jsonify({
            "status": "success",
            "message": "Personal monomer(s) successfully created.",
            "data": {"affected": affected},
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z"},
        }), 201

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Error during ingestion: {str(e)}",
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
        }), 500


@bp.route('/monomers/personal', methods=['PATCH'])
def update_personal_monomers_route():
    """Update personal monomers (user scope only).

    Expects JSON body with:
      - owner_id (required)
      - db_name (optional; default test_db)
      - targets (required): str | list[str] | dict[id -> updateSpec]
      - update fields: set_fields/unset_fields/... or raw_update

    Default id_field is 'symbol'. For legacy shared user_monomers collection the
    update is scoped by owner_id.
    """
    try:
        payload = request.get_json(silent=True) or {}

        owner_id = payload.get("owner_id") or request.args.get("owner_id")
        if not owner_id:
            return jsonify({
                "status": "error",
                "message": "owner_id is required",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400
        if owner_id == "rpbs_staff":
            return jsonify({
                "status": "error",
                "message": "owner_id='rpbs_staff' is public-only and has no personal monomers",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400

        if "targets" not in payload or payload.get("targets") in (None, ""):
            return jsonify({
                "status": "error",
                "message": "Missing required field: targets",
                "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
            }), 400

        db_name = payload.get("db_name") or request.args.get("db_name") or "test_db"

        res = monomers_service.update_personal_monomers(
            db_name=db_name,
            owner_id=owner_id,
            targets=payload.get("targets"),
            id_field=payload.get("id_field") or "symbol",
            set_fields=payload.get("set_fields"),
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
            allow_id_update=bool(payload.get("allow_id_update", False)),
        )

        return jsonify({
            "status": "success",
            "data": res,
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
        }), 400
    except PyMongoError as e:
        return jsonify({
            "status": "error",
            "message": f"Database error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
        }), 500
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Unexpected error: {str(e)}",
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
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

        if isinstance(symbols, str):
            symbols_list = [s.strip() for s in symbols.split(",") if s.strip()]
        elif isinstance(symbols, (list, tuple)):
            symbols_list = [str(s).strip() for s in symbols if str(s).strip()]
        else:
            symbols_list = []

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
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z"},
        }), 200

    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 400},
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": str(e),
            "meta": {"timestamp": datetime.datetime.utcnow().isoformat() + "Z", "error_code": 500},
        }), 500