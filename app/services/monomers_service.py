import base64
from pymongo.errors import PyMongoError

from app.lib.monomers import process_monomers_with_images
from pypeptdb.utils.db_connection import get_db


def list_monomers(filters: dict=None, projection: dict=None, sort_by: str=None, sort_order: int=1, limit: int=10, offset: int=0):
    try:
        db = get_db()
        monomers_collection = db.global_monomers

        # Construct MongoDB query and options
        cursor = monomers_collection.find(filters, projection)

        if sort_by:
            cursor = cursor.sort(sort_by, sort_order)
        if offset:
            cursor = cursor.skip(offset)
        if limit:
            cursor = cursor.limit(limit)
         
        return list(cursor)
    
    except PyMongoError as e:
        raise e


def get_fields():
    try:
        db = get_db()
        collection = db['global_monomers']
        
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
    Performs a text search in the global_monomers collection
    on indexed fields (m_name, m_type, pdbName, etc.).
    """
    fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
    try:
        db = get_db()  # assume you have a function get_db() returning your MongoDB instance
        collection = db.global_monomers

        or_conditions = []
        for f in fields:
            or_conditions.append({ f: {"$regex": search_text, "$options": "i"} })

        query = { "$or": or_conditions }

        cursor = (collection
          .find(query, projection)
          .skip(offset)
          .limit(limit))

        return list(cursor)
    except PyMongoError as e:
        raise e


def get_monomers_with_image(
        filters: dict=None,
        projection: dict=None,
        sort_by: str=None,
        sort_order: int=1,
        limit: int=10,
        offset: int=0
):
    db = get_db()
    monomers_collection = db.global_monomers

    pipeline = []

    # 1. Match stage (filters)
    if filters:
        pipeline.append({"$match": filters})

    # Lookup for images with projection
    pipeline.append({
        "$lookup": {
            "from": "monomer_images",
            "localField": "_id",
            "foreignField": "_id",
            "as": "image_data"
        }
    })

    # Lookup for properties_data with projection
    pipeline.append({
        "$lookup": {
            "from": "global_properties",
            "let": { "localId": "$_id" },
            "pipeline": [
                { "$match": { "$expr": { "$eq": ["$_id", "$$localId"] } } },
                { "$project": {  "_id": 0 } }  # "MolWt": 1, "qed": 1
            ],
            "as": "properties"
        }
    })

    # Flatten the image_data array to a single object
    pipeline.append({
        "$addFields": {
            "image_data": { "$arrayElemAt": ["$image_data", 0] },
            "properties": { "$arrayElemAt": ["$properties", 0] }
        }
    })

    # Projection stage (fields to include/exclude)
    if projection:
        pipeline.append({"$project": projection})

    # Sort stage
    if sort_by:
        pipeline.append({"$sort": {sort_by: sort_order}})

    # Skip stage
    if offset:
        pipeline.append({"$skip": offset})

    # Limit stage
    if limit:
        pipeline.append({"$limit": limit})

    # Run aggregate
    result_cursor = monomers_collection.aggregate(pipeline)

    documents = list(result_cursor)

    # Process binary data to make it JSON serializable
    documents = process_monomers_with_images(documents)

    # Convert bytes to a Base64-encoded string
    for doc in documents:
        if "image_data" in doc and doc["image_data"] and "image_binary" in doc["image_data"]:
            doc["image_url"] = base64.b64encode(doc["image_data"]["image_binary"]).decode("utf-8")
            del doc["image_data"]

    return documents



if __name__ == "__main__":
    db = get_db()
    monomers_colection = db.global_monomers

    doc = monomers_colection.find_one({'_id': 'ac'}, {'image_binary': 0})
    
    pipeline = [
        {"$project": {"fields": {"$objectToArray": "$$ROOT"}}},
        {"$unwind": "$fields"},
        {"$group": {"_id": None, "allFields": {"$addToSet": "$fields.k"}}}
    ]

    result = db.global_monomers.aggregate(pipeline).next()
    existing_fields = set(result["allFields"])