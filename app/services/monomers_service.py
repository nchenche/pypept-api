from pymongo.errors import PyMongoError

from pypeptdb.utils.db_connection import get_db


def list_monomers(filters: dict = None, projection: dict = None, sort_by: str = None, sort_order: int = 1, limit: int = 10, offset: int = 0):
    try:
        db = get_db()
        monomers_collection = db.global_monomers

        # Construct MongoDB query and options
        cursor = monomers_collection.find(filters, projection)

        # Apply sorting if specified
        if sort_by:
            cursor = cursor.sort(sort_by, sort_order)

        # Apply pagination
        if offset:
            cursor = cursor.skip(offset)
        if limit:
            cursor = cursor.limit(limit)
            
        # Convert cursor to list of documents
        return list(cursor)
    except PyMongoError as e:
        raise e



if __name__ == "__main__":
    db = get_db()
    monomers_colection = db.global_monomers

    doc = monomers_colection.find_one({'_id': 'ac'}, {'image_binary': 0})