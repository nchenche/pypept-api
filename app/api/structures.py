import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from app.services.structures import parse_pdb_file, get_template_chains, delete_template_by_id
from app.services import analytics_service
from app.services.utils import get_client_ip

from pypeptdb.log import get_logger
logger = get_logger(__name__)

bp = Blueprint('structures', __name__)


@bp.route('/status', methods=['GET'])
def status():
    return jsonify({"status": "success", "message": "Structures API is running..."}), 200


@bp.route('/parse_pdb', methods=['POST'])
def parse_pdb():
    """ Parse a PDB file or PDB ID and return chain information.
    
    Expects either a file upload (form-data) with key 'file' or a JSON body with key 'pdb_id'.
    Returns a JSON response with chain details or error message.

    Returns:
        JSON response with status and data or error message.

    HTTPIE example Request:
        http -f POST http://localhost:5000/api/structures/parse_pdb file@path/to/file.pdb
        http POST http://localhost:5000/api/structures/parse_pdb pdb_id="1TUP"
    """
    try:
        file_storage = request.files.get('file')

        standardize_raw = request.args.get("standardize", "true")
        standardize = str(standardize_raw).lower() not in {"0", "false", "no"}

        backbone_raw = request.args.get("backbone_only", "false")
        backbone_only = str(backbone_raw).lower() in {"1", "true", "yes", "y", "on"}

        pdb_id = None
        if request.is_json:
            data = request.get_json(silent=True) or {}
            pdb_id = data.get("pdb_id")
        else:
            pdb_id = request.form.get("pdb_id")

        template_doc = parse_pdb_file(
            file_storage=file_storage,
            pdb_id=pdb_id,
            standardize=standardize,
            backbone_only=backbone_only,
        )
        warnings = template_doc.get("warnings") if isinstance(template_doc, dict) else None

        source = template_doc.get("source") if isinstance(template_doc, dict) else None
        standardization = {
            "requested": bool(standardize),
            "applied": bool((source or {}).get("standardized")),
            "standardizer": (source or {}).get("standardizer"),
        }

        standardization_message = None
        if standardization["applied"] and standardization.get("standardizer") == "biopython_pdbio":
            standardization_message = (
                "Input PDB was standardized by pypept-api using Biopython (Bio.PDB.PDBIO)."
            )
        standardization["message"] = standardization_message

        client_messages = list(warnings or [])
        if standardization_message:
            client_messages.append(standardization_message)
        if (source or {}).get("input_format") == "mmcif":
            client_messages.append("Input mmCIF was converted to PDB format by pypept-api (gemmi).")

        logger.info(f"PDB parsing successful for pdb_id={pdb_id or 'uploaded_file'}")

        # Track PDB upload
        try:
            source_type = "pdb_id" if pdb_id else "file_upload"
            chain_count = len(template_doc.get("chains", [])) if isinstance(template_doc, dict) else None
            analytics_service.record_event(
                event_type="pdb_upload",
                ip=get_client_ip(),
                metadata={
                    "source": source_type,
                    "pdb_id": pdb_id if pdb_id else None,
                    "chains": chain_count,
                    "standardized": standardization["applied"],
                },
            )
        except Exception:
            pass  # analytics must never break the app

        # Flatten response: return template fields at top level (no embedded `data: {...}`)
        # while keeping warnings/messages/standardization alongside.
        template_payload = dict(template_doc) if isinstance(template_doc, dict) else {}
        template_payload.pop("warnings", None)
        return jsonify(
            {
                "status": "success",
                **template_payload,
                "warnings": list(warnings or []),
                "standardization": standardization,
                "messages": client_messages,
            }
        ), 200
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")

        raw_message = str(ve)

        # Normalize "Invalid PDB format" into a clean structure:
        # - message: short, stable
        # - errors: detailed list
        if raw_message.startswith("Invalid PDB format:"):
            tail = raw_message.split(":", 1)[1].strip()
            errors = [p.strip() for p in tail.split(";") if p.strip()] if tail else []
            return jsonify({"status": "error", "message": "Invalid PDB format.", "errors": errors}), 400

        # Other ValueErrors: preserve message, no redundant nesting.
        return jsonify({"status": "error", "message": raw_message}), 400
    except PyMongoError as pme:
        logger.error(f"Database error: {pme}")
        return jsonify({"status": "error", "message": "Database error occurred."}), 500
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        return jsonify({"status": "error", "message": "An unexpected error occurred."}), 500

@bp.route('/get_pdb_template', methods=['GET'])
def get_pdb_template():
    template_id = request.args.get("template_id")
    if not template_id:
        return jsonify({"status": "error", "message": "Missing template_id parameter."}), 400
    try:
        pdb_text, chains, _doc = get_template_chains(template_id)
        return jsonify({"status": "success", "data": {"pdb_text": pdb_text, "chains": chains}}), 200
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")
        return jsonify({"status": "error", "message": str(ve), "params": {"template_id": template_id}}), 404
    except PyMongoError as pme:
        logger.error(f"Database error: {pme}")
        return jsonify({"status": "error", "message": "Database error occurred.", "params": {"template_id": template_id}}), 500
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        return jsonify({"status": "error", "message": "An unexpected error occurred.", "params": {"template_id": template_id}}), 500
    
@bp.route('/delete_pdb_template', methods=['DELETE'])
def delete_pdb_template():
    template_id = request.args.get("template_id")
    if not template_id:
        return jsonify({"status": "error", "message": "Missing template_id parameter."}), 400
    try:
        success = delete_template_by_id(template_id)
        if not success:
            return jsonify({"status": "error", "message": "Template not found.", "params": {"template_id": template_id}}), 404
        return jsonify({"status": "success", "message": "Template deleted successfully.", "params": {"template_id": template_id}}), 200
    except PyMongoError as pme:
        logger.error(f"Database error: {pme}")
        return jsonify({"status": "error", "message": "Database error occurred.", "params": {"template_id": template_id}}), 500
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        return jsonify({"status": "error", "message": "An unexpected error occurred.", "params": {"template_id": template_id}}), 500