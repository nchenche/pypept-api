import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from app.lib.monomers import extract_query_parameters
from app.services import monomers_service

from pypeptdb.database.ingestion.crud import add_monomer_to_pypeptdb


from pypeptdb.log import get_logger
logger = get_logger(__name__)


bp = Blueprint('monomers', __name__)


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
        
        # return jsonify(filters), 200
        
        # Fetch data
        monomers = monomers_service.list_monomers(filters, projection, sort_by, sort_order, limit, offset)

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
    Returns a list of all field names present in the global_monomers collection.
    Useful for clients to see available filter fields.
    """
    try:
        result = monomers_service.get_fields()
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

        documents = monomers_service.search_monomers(search_text=search_text, projection=projection, limit=limit, offset=offset)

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

        documents, metadata = monomers_service.get_monomers_with_image(
            filters=filters,
            projection=projection,
            sort_by=sort_by,
            sort_order=sort_order,
            limit=limit,
            offset=offset,
            search_text=search_text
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
    

@bp.route('/monomers/add', methods=['POST'])
def add_monomers():
    # Decode the binary data to a string
    sdf_data = request.get_data(as_text=True) or ''
    logger.info(sdf_data)

    try:
        # Ingest the SDF data
        add_monomer_to_pypeptdb(sdf_content=sdf_data)
        return jsonify({
            "status": "success",
            "message": "Monomer successfully added to the database.",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z"
            }
        }), 200
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"Error during ingestion: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500    
