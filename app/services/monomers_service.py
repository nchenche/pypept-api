import base64
from pymongo.errors import PyMongoError

from pypeptdb.utils.db_connection import get_db


def list_monomers(filters: dict = None, projection: dict = None, sort_by: str = None, sort_order: int = 1, limit: int = 10, offset: int = 0):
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


def search_monomers(search_text: str, field: str=None, limit: int=20, offset: int=0):
    """
    Performs a text search in the global_monomers collection
    on indexed fields (m_name, m_type, pdbName, etc.).
    """
    try:
        db = get_db()  # assume you have a function get_db() returning your MongoDB instance
        collection = db.global_monomers
        projection = {"image_binary": 0}

        # 1. Search in a specific field (regex), if 'field' is provided
        if field:
            query = { field: {"$regex": search_text, "$options": "i"} }
            cursor = collection.find(query, projection).skip(offset).limit(limit)
            print(list(cursor))

        # 2. Otherwise, search using the text index (across all text fields)
        else:
            query = { "$text": { "$search": search_text } }
            cursor = (collection.find(query, {"score": {"$meta": "textScore"}, "image_binary": 0})
                      .sort([("score", {"$meta": "textScore"})])
                      .skip(offset)
                      .limit(limit))

        documents = list(cursor)
        return documents
    except PyMongoError as e:
        raise e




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