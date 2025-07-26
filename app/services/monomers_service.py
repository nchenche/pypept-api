import base64
from pymongo.errors import PyMongoError

from app.lib.monomers import process_monomers_with_images
from pypeptdb.database.utils.db_connection import get_db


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


def _get_monomers_with_image(
        filters: dict=None,
        projection: dict=None,
        sort_by: str=None,
        sort_order: int=1,
        limit: int=10,
        offset: int=0
):
    db = get_db()
    monomers_collection = db.global_monomers

    # Set up properties projection
    properties_projection = {
        "_id": 0,
        "MolLogP": 1,
        "MolWt": 1,
        "qed": 1,
        "RingCount": 1,
        "NumRotatableBonds": 1,
        "NumHDonors": 1,
        "NumHAcceptors": 1,
        "NumAliphaticCarbocycles": 1
    }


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
                { "$project": properties_projection}  # Project only the required fields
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

    # Calculate metadata
    pipeline.append({
        "$facet": {
            "documents": [
                { "$skip": offset },
                { "$limit": limit }
            ],
            "metadata": [
                {"$group": {
                    "_id": None,
                    "MolLogP_min": {"$min": "$properties.MolLogP"},
                    "MolLogP_max": {"$max": "$properties.MolLogP"},
                    "MolWt_min": {"$min": "$properties.MolWt"},
                    "MolWt_max": {"$max": "$properties.MolWt"},
                    "qed_min": {"$min": "$properties.qed"},
                    "qed_max": {"$max": "$properties.qed"},
                    "RingCount_min": {"$min": "$properties.RingCount"},
                    "RingCount_max": {"$max": "$properties.RingCount"},
                    "NumRotatableBonds_min": {"$min": "$properties.NumRotatableBonds"},
                    "NumRotatableBonds_max": {"$max": "$properties.NumRotatableBonds"},
                    "NumHDonors_min": {"$min": "$properties.NumHDonors"},
                    "NumHDonors_max": {"$max": "$properties.NumHDonors"},
                    "NumHAcceptors_min": {"$min": "$properties.NumHAcceptors"},
                    "NumHAcceptors_max": {"$max": "$properties.NumHAcceptors"},
                    "NumAliphaticCarbocycles_min": {"$min": "$properties.NumAliphaticCarbocycles"},
                    "NumAliphaticCarbocycles_max": {"$max": "$properties.NumAliphaticCarbocycles"}
                }}
            ]
        }
    })

    # Run aggregate
    result_cursor = monomers_collection.aggregate(pipeline)
    result = list(result_cursor)[0]

    documents = result["documents"]
    metadata = result["metadata"][0] if result["metadata"] else {}

    # Process binary data to make it JSON serializable
    documents = process_monomers_with_images(documents)

    return documents, metadata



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
    monomers_collection = db.global_monomers
    
    # Separate root and property filters
    root_filters = {}
    property_filters = {}

    if filters:
        for k, v in filters.items():
            if k.startswith("properties."):
                property_filters[k] = v
            else:
                root_filters[k] = v

    # Set up properties projection
    properties_projection = {
        "_id": 0,
        "MolLogP": 1,
        "MolWt": 1,
        "qed": 1,
        "RingCount": 1,
        "NumRotatableBonds": 1,
        "NumHDonors": 1,
        "NumHAcceptors": 1,
        "NumAliphaticCarbocycles": 1
    }

    # Calculate metadata for all monomers
    metadata_pipeline = [
        {"$lookup": {
            "from": "global_properties",
            "localField": "_id",
            "foreignField": "_id",
            "as": "properties"
        }},
        {"$unwind": "$properties"},
        {"$group": {
            "_id": None,
            "MolLogP_min": {"$min": "$properties.MolLogP"},
            "MolLogP_max": {"$max": "$properties.MolLogP"},
            "MolWt_min": {"$min": "$properties.MolWt"},
            "MolWt_max": {"$max": "$properties.MolWt"},
            "qed_min": {"$min": "$properties.qed"},
            "qed_max": {"$max": "$properties.qed"},
            "RingCount_min": {"$min": "$properties.RingCount"},
            "RingCount_max": {"$max": "$properties.RingCount"},
            "NumRotatableBonds_min": {"$min": "$properties.NumRotatableBonds"},
            "NumRotatableBonds_max": {"$max": "$properties.NumRotatableBonds"},
            "NumHDonors_min": {"$min": "$properties.NumHDonors"},
            "NumHDonors_max": {"$max": "$properties.NumHDonors"},
            "NumHAcceptors_min": {"$min": "$properties.NumHAcceptors"},
            "NumHAcceptors_max": {"$max": "$properties.NumHAcceptors"},
            "NumAliphaticCarbocycles_min": {"$min": "$properties.NumAliphaticCarbocycles"},
            "NumAliphaticCarbocycles_max": {"$max": "$properties.NumAliphaticCarbocycles"}
        }},
        {"$project": {
            "MolLogP_min": {"$divide": [{"$floor": {"$multiply": ["$MolLogP_min", 100]}}, 100]},
            "MolLogP_max": {"$divide": [{"$ceil": {"$multiply": ["$MolLogP_max", 100]}}, 100]},
            "MolWt_min": {"$divide": [{"$floor": {"$multiply": ["$MolWt_min", 100]}}, 100]},
            "MolWt_max": {"$divide": [{"$ceil": {"$multiply": ["$MolWt_max", 100]}}, 100]},
            "qed_min": {"$divide": [{"$floor": {"$multiply": ["$qed_min", 100]}}, 100]},
            "qed_max": {"$divide": [{"$ceil": {"$multiply": ["$qed_max", 100]}}, 100]},
            "RingCount_min": {"$divide": [{"$floor": {"$multiply": ["$RingCount_min", 100]}}, 100]},
            "RingCount_max": {"$divide": [{"$ceil": {"$multiply": ["$RingCount_max", 100]}}, 100]},
            "NumRotatableBonds_min": {"$divide": [{"$floor": {"$multiply": ["$NumRotatableBonds_min", 100]}}, 100]},
            "NumRotatableBonds_max": {"$divide": [{"$ceil": {"$multiply": ["$NumRotatableBonds_max", 100]}}, 100]},
            "NumHDonors_min": {"$divide": [{"$floor": {"$multiply": ["$NumHDonors_min", 100]}}, 100]},
            "NumHDonors_max": {"$divide": [{"$ceil": {"$multiply": ["$NumHDonors_max", 100]}}, 100]},
            "NumHAcceptors_min": {"$divide": [{"$floor": {"$multiply": ["$NumHAcceptors_min", 100]}}, 100]},
            "NumHAcceptors_max": {"$divide": [{"$ceil": {"$multiply": ["$NumHAcceptors_max", 100]}}, 100]},
            "NumAliphaticCarbocycles_min": {"$divide": [{"$floor": {"$multiply": ["$NumAliphaticCarbocycles_min", 100]}}, 100]},
            "NumAliphaticCarbocycles_max": {"$divide": [{"$ceil": {"$multiply": ["$NumAliphaticCarbocycles_max", 100]}}, 100]}
        }}
    ]

    metadata_result = list(monomers_collection.aggregate(metadata_pipeline))
    metadata = metadata_result[0] if metadata_result else {}


    # Build the main pipeline for fetching monomers with images
    pipeline = []

    # 1. Match stage for root & property fields
    if root_filters:
        pipeline.append({"$match": root_filters})

    # 1b. Search text condition (add this block)
    if search_text:
        search_fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
        or_conditions = [{field: {"$regex": search_text, "$options": "i"}} for field in search_fields]
        pipeline.append({"$match": {"$or": or_conditions}})

    # 2. Lookup for images
    pipeline.append({
        "$lookup": {
            "from": "monomer_images",
            "localField": "_id",
            "foreignField": "_id",
            "as": "image_data"
        }
    })

    # 3. Lookup for properties
    pipeline.append({
        "$lookup": {
            "from": "global_properties",
            "let": { "localId": "$_id" },
            "pipeline": [
                { "$match": { "$expr": { "$eq": ["$_id", "$$localId"] } } },
                { "$project": properties_projection}  # Project only the required fields
            ],
            "as": "properties"
        }
    })

    # 4. Flatten arrays
    pipeline.append({
        "$addFields": {
            "image_data": { "$arrayElemAt": ["$image_data", 0] },
            "properties": { "$arrayElemAt": ["$properties", 0] }
        }
    })
    
    # 5. Match stage for property filters
    if property_filters:
        pipeline.append({"$match": property_filters})

    # 6. Sort stage
    if sort_by:
        pipeline.append({"$sort": {sort_by: sort_order}})

    # 7. Skip stage
    if offset:
        pipeline.append({"$skip": offset})

    # 8. Limit stage
    if limit:
        pipeline.append({"$limit": limit})

    # 9. Projection stage (fields to include/exclude)
    if projection:
        pipeline.append({"$project": projection})

    #  Run aggregate
    result_cursor = monomers_collection.aggregate(pipeline)
    documents = list(result_cursor)

    # Process binary data to make it JSON serializable
    documents = process_monomers_with_images(documents)

    return documents, metadata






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