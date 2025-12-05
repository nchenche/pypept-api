import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from app.services.structures import parse_pdb_file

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

        pdb_id = None
        if request.is_json:
            data = request.get_json(silent=True) or {}
            pdb_id = data.get("pdb_id")
        else:
            pdb_id = request.form.get("pdb_id")

        chains = parse_pdb_file(file_storage=file_storage, pdb_id=pdb_id)
        return jsonify({"status": "success", "data": {"chains": chains}}), 200
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")
        return jsonify({"status": "error", "message": str(ve)}), 400
    except PyMongoError as pme:
        logger.error(f"Database error: {pme}")
        return jsonify({"status": "error", "message": "Database error occurred."}), 500
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        return jsonify({"status": "error", "message": "An unexpected error occurred."}), 500

