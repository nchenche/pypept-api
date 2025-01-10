import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from app.lib.monomers import extract_query_parameters
from app.services import monomers_service


bp = Blueprint('monomers', __name__)


# @bp.route('/monomers', methods=['GET'])
# def get_monomers():
#     try:
#         # Extract query parameters
#         query_parameters = request.args.to_dict()
        
#         # Pagination
#         limit = int(query_parameters.pop('limit', 10))  # Default to 10 items per page
#         offset = int(query_parameters.pop('offset', 0))  # Default to starting from 0

#         # Sorting
#         sort_by = query_parameters.pop('sort_by', None)
#         order = query_parameters.pop('order', 'asc')
#         sort_order = 1 if order == 'asc' else -1

#         # Projection (field inclusion/exclusion)
#         projection = {key: int(value) for key, value in query_parameters.items() if value in ['0', '1']}

#         # Filtering (remaining query parameters)
#         filters = {key: value for key, value in query_parameters.items() if value not in ['0', '1']}

#         # Call service function
#         monomers = monomers_service.list_monomers(filters, projection, sort_by, sort_order, limit, offset)

#         # Return the results
#         return jsonify(monomers), 200
#     except ValueError:
#         return jsonify({"error": "Invalid query parameter values."}), 400
#     except PyMongoError as e:
#         return jsonify({"error": f"Database error: {str(e)}"}), 500
#     except Exception as e:
#         return jsonify({"error": f"Unexpected error: {str(e)}"}), 500


@bp.route('/monomers', methods=['GET'])
def get_monomers():
    try:
        # Extract query parameters (logic omitted for brevity)
        filters, projection, limit, offset, sort_by, sort_order = extract_query_parameters(request.args)
        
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
