import base64
from pymongo.errors import PyMongoError

from pypeptdb.database.utils.db_connection import get_db


MONOMERS_COLLECTION_NAME = "public_monomers"


def _encode_image_binary_in_docs(documents: list[dict], field: str = "image_binary") -> list[dict]:
    """Make BSON/bytes fields JSON-serializable by base64 encoding."""
    for doc in documents:
        if not isinstance(doc, dict):
            continue
        if field not in doc:
            continue
        raw = doc.get(field)
        if raw is None:
            continue
        if isinstance(raw, (bytes, bytearray, memoryview)):
            doc[field] = base64.b64encode(bytes(raw)).decode("utf-8")
        else:
            # bson.binary.Binary is bytes-like but not always a direct instance of bytes
            try:
                doc[field] = base64.b64encode(bytes(raw)).decode("utf-8")
            except Exception:
                # If we can't safely encode it, drop it rather than break JSON serialization
                doc.pop(field, None)
    return documents


def _attach_image_url_from_binary(
    documents: list[dict],
    *,
    binary_field: str = "image_binary",
    url_field: str = "image_url",
    keep_binary: bool = False,
) -> list[dict]:
    """Create a base64 image string from a binary field.

    - If keep_binary is False (default): sets image_url and removes image_binary.
    - If keep_binary is True: leaves image_binary present (but it should be encoded separately).
    """
    for doc in documents:
        if not isinstance(doc, dict):
            continue
        raw = doc.get(binary_field)
        if raw is None:
            continue
        try:
            b = bytes(raw) if not isinstance(raw, (bytes, bytearray, memoryview)) else bytes(raw)
        except Exception:
            # If we can't read it as bytes, don't break serialization
            if not keep_binary:
                doc.pop(binary_field, None)
            continue
        doc[url_field] = base64.b64encode(b).decode("utf-8")
        if not keep_binary:
            doc.pop(binary_field, None)
    return documents


def _normalize_projection(projection: dict | None, *, default_exclude_image_binary: bool = True) -> dict | None:
    """Ensure projections don't accidentally include non-JSON-serializable fields.

    - If projection is None (return all fields), exclude image_binary by default.
    - If projection is exclusion-style (all values == 0), also exclude image_binary unless explicitly excluded already.
    - If projection is inclusion-style, we leave it unchanged; if it includes image_binary, we'll encode later.
    """
    if projection is None:
        return {"image_binary": 0} if default_exclude_image_binary else None
    if not isinstance(projection, dict) or not projection:
        return projection

    # Determine inclusion vs exclusion projection
    values = list(projection.values())
    is_exclusion = all(v == 0 for v in values)
    if default_exclude_image_binary and is_exclusion and "image_binary" not in projection:
        projection = dict(projection)
        projection["image_binary"] = 0
    return projection


def _ensure_image_binary_available_for_images(projection: dict | None) -> tuple[dict | None, bool]:
    """For the /monomers/images endpoint we need image_binary available to build image_url.

    Returns (projection_for_db, keep_binary_in_response).

    - If projection is inclusion-style, ensure image_binary is included for DB read.
    - If projection is exclusion-style, ensure image_binary is NOT excluded so we can read it.
    - If projection is None, read all fields.
    """
    if projection is None:
        return None, False
    if not isinstance(projection, dict) or not projection:
        return projection, False

    values = list(projection.values())
    is_exclusion = all(v == 0 for v in values)
    is_inclusion = all(v == 1 for v in values)

    if is_inclusion:
        keep_binary = projection.get("image_binary") == 1
        if "image_binary" not in projection:
            projection = dict(projection)
            projection["image_binary"] = 1
        return projection, keep_binary

    if is_exclusion:
        # If excluded, remove that exclusion so we can compute image_url
        keep_binary = False
        if projection.get("image_binary") == 0:
            projection = dict(projection)
            projection.pop("image_binary", None)
        return projection, keep_binary

    # Mixed projections are not supported by Mongo, but if caller passed one, don't mutate.
    return projection, False


def list_monomers(filters: dict=None, projection: dict=None, sort_by: str=None, sort_order: int=1, limit: int=10, offset: int=0):
    try:
        db = get_db()
        monomers_collection = db[MONOMERS_COLLECTION_NAME]

        # By default, avoid returning non-JSON-serializable binary fields
        projection = _normalize_projection(projection, default_exclude_image_binary=True)

        # Construct MongoDB query and options
        cursor = monomers_collection.find(filters, projection)

        if sort_by:
            cursor = cursor.sort(sort_by, sort_order)
        if offset:
            cursor = cursor.skip(offset)
        if limit:
            cursor = cursor.limit(limit)
         
        docs = list(cursor)
        return _encode_image_binary_in_docs(docs)
    
    except PyMongoError as e:
        raise e


def get_fields():
    try:
        db = get_db()
        collection = db[MONOMERS_COLLECTION_NAME]
        
        pipeline = [
            {"$project": {"fields": {"$objectToArray": "$$ROOT"}}},  # converts the entire document into an array of key-value pairs.
            {"$unwind": "$fields"},  # flattens that array so each key is on its own row.
            {"$group": {"_id": None, "allFields": {"$addToSet": "$fields.k"}}}  # collects all keys into a set (allFields).
        ]

        result = list(collection.aggregate(pipeline))
        return result
    
    except PyMongoError as e:
        raise e


def search_monomers(search_text: str, projection: dict=None, limit: int=0, offset: int=0):
    """
    Performs a text search in the public_monomers collection
    on indexed fields (m_name, m_type, pdbName, etc.).
    """
    fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
    try:
        db = get_db()  # assume you have a function get_db() returning your MongoDB instance
        collection = db[MONOMERS_COLLECTION_NAME]

        # By default, avoid returning non-JSON-serializable binary fields
        projection = _normalize_projection(projection, default_exclude_image_binary=True)

        or_conditions = []
        for f in fields:
            or_conditions.append({ f: {"$regex": search_text, "$options": "i"} })

        query = { "$or": or_conditions }

        cursor = (collection
          .find(query, projection)
          .skip(offset)
          .limit(limit))

        docs = list(cursor)
        return _encode_image_binary_in_docs(docs)
    except PyMongoError as e:
        raise e


def get_monomers_with_image(
        filters: dict=None,
        projection: dict=None,
        sort_by: str=None,
        sort_order: int=1,
        limit: int=10,
        offset: int=0,
        search_text: str=None
):
    db = get_db()
    monomers_collection = db[MONOMERS_COLLECTION_NAME]

    # For the images endpoint, we must be able to read image_binary to build image_url
    projection, keep_binary = _ensure_image_binary_available_for_images(projection)
    
    query: dict = dict(filters or {})

    if search_text:
        search_fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
        or_conditions = [{field: {"$regex": search_text, "$options": "i"}} for field in search_fields]
        if or_conditions:
            query = {"$and": [query, {"$or": or_conditions}]} if query else {"$or": or_conditions}

    cursor = monomers_collection.find(query, projection)

    if sort_by:
        cursor = cursor.sort(sort_by, sort_order)
    if offset:
        cursor = cursor.skip(offset)
    if limit:
        cursor = cursor.limit(limit)

    documents = list(cursor)

    # image_binary is stored directly on the monomer doc
    documents = _attach_image_url_from_binary(documents, keep_binary=keep_binary)
    if keep_binary:
        documents = _encode_image_binary_in_docs(documents)

    # No properties metadata anymore
    return documents, {}






if __name__ == "__main__":
    db = get_db()
    monomers_colection = db[MONOMERS_COLLECTION_NAME]

    doc = monomers_colection.find_one({'_id': 'ac'}, {'image_binary': 0})
    
    pipeline = [
        {"$project": {"fields": {"$objectToArray": "$$ROOT"}}},
        {"$unwind": "$fields"},
        {"$group": {"_id": None, "allFields": {"$addToSet": "$fields.k"}}}
    ]

    result = db[MONOMERS_COLLECTION_NAME].aggregate(pipeline).next()
    existing_fields = set(result["allFields"])