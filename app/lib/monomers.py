import base64

from flask import request
from werkzeug.datastructures.structures import MultiDict


class MixedProjectionError(Exception):
    """Custom error for mixing include and exclude fields in projection."""
    pass


def _extract_query_parameters(request_args: MultiDict):
    # Extract query parameters
    query_parameters = request_args.to_dict()
    
    # Pagination (no default limit; return all if not specified)
    limit = query_parameters.pop('limit', None)
    offset = int(query_parameters.pop('offset', 0))
    limit = int(limit) if limit else None

    # Sorting
    sort_by = query_parameters.pop('sort_by', None)
    order = query_parameters.pop('order', 'asc')
    sort_order = 1 if order == 'asc' else -1

    # Projection (field inclusion/exclusion)
    projection = {key: int(value) for key, value in query_parameters.items() if value in ['0', '1']}

    # Filtering (remaining query parameters)
    filters = {key: value for key, value in query_parameters.items() if value not in ['0', '1']}

    return filters, projection, limit, offset, sort_by, sort_order


def extract_query_parameters(request_args: MultiDict):
    """Extract query parameters from the request.

    Args:
        request_args (MultiDict): The request arguments.

    Raises:
        MixedProjectionError: If both include and exclude fields are specified.

    Returns:
        tuple: A tuple containing the extracted filters, projection, limit, offset, sort_by, sort_order, and search_text.
        
    Example:
        - ?ifields=m_type,m_subtype&efields=m_name
        - ?filter=m_type:protein&filter=m_subtype:peptide&limit=
        - ?sort_by=MolLogP&order=desc&search=poly
        - ?filter=m_subtype:cap&qed_max=0.2"  ->  {"m_subtype": "cap", "properties.qed": {"$lte": 0.2}}
    """
    # Extract query parameters
    include_fields_param = request.args.get("ifields", None)  # e.g. "m_type,m_subtype" -> 1
    exclude_fields_param = request.args.get("efields", None)  # e.g. "m_type,m_subtype" -> 0
    filter_params = request.args.getlist("filter", None)  # e.g. "filter=m_type:protein,filter=m_subtype:peptide"
    limit = int(request.args.get("limit", 0))
    offset = int(request.args.get("offset", 0))
    sort_by = request.args.get("sort_by", None)
    order = request.args.get('order', 'asc')
    sort_order = 1 if order == 'asc' else -1
    search_text = request_args.get("search", None) or request_args.get("text", None)


    # Projection (field inclusion/exclusion)
    if include_fields_param and exclude_fields_param:
        raise MixedProjectionError("Cannot mix include_fields (ifield) and exclude_fields (efield) in the same request.")
    elif include_fields_param:
        field_params = include_fields_param
        field_value = 1
    else:
        field_params = exclude_fields_param
        field_value = 0

    projection = {x.strip(): field_value for x in field_params.split(',') if x.strip()} if field_params else None

    # Filtering
    filters = {}

    # Handle property range filters (e.g., MolLogP_min, MolLogP_max)
    property_fields = [
        "MolLogP", "MolWt", "qed", "RingCount", "NumRotatableBonds",
        "NumHDonors", "NumHAcceptors", "NumAliphaticCarbocycles"
    ]
    for field in property_fields:
        min_val = request_args.get(f"{field}_min")
        max_val = request_args.get(f"{field}_max")
        if min_val is not None or max_val is not None:
            filters[f"properties.{field}"] = {}
            if min_val is not None:
                filters[f"properties.{field}"]["$gte"] = float(min_val)
            if max_val is not None:
                filters[f"properties.{field}"]["$lte"] = float(max_val)
            # Remove empty dict if both are None
            if not filters[f"properties.{field}"]:
                del filters[f"properties.{field}"]

    # Handle generic filter params (e.g., filter=field:value)
    if filter_params:
        for f in filter_params:
            if ':' in f:
                k, v = f.split(':', 1)
                filters[k] = v

    return filters or None, projection, limit, offset, sort_by, sort_order, search_text

def process_monomers_with_images(documents, binary_field="image_binary"):
    for doc in documents:
        if "image_data" in doc and doc["image_data"]:
            raw_bytes = doc["image_data"].get(binary_field)
            if raw_bytes:                
                doc["image_url"] = base64.b64encode(raw_bytes).decode("utf-8")  # Encode the binary data to Base64
            del doc["image_data"]


        # Optionally handle properties_data if needed
        # For example, rename or process fields as necessary
        # Currently, properties_data is a single object

    return documents