from __future__ import annotations
import base64
from dataclasses import dataclass
from io import BytesIO
from typing import Any, Iterable, Mapping, Optional, Sequence

from pymongo.errors import PyMongoError

from pypeptdb.database.utils.db_connection import get_db
from pypeptdb.database.ingestion.data_serializers import _normalize_sdf_text, split_sdf_records
from pypeptdb.utils.data_pypept import load_sdf_data
from pypeptdb.database.ingestion.data_cleaners import clean_dataframe
from pypeptdb.database.ingestion.crud import add_monomers, update_monomers, delete_monomers


MONOMERS_COLLECTION_NAME = "public_monomers"


def _get_db(db_name: str | None = None):
    return get_db(name=db_name) if db_name else get_db()


def _merge_filters(base: dict | None, extra: dict | None) -> dict | None:
    if not base and not extra:
        return None
    merged: dict = dict(base or {})
    if extra:
        merged.update(extra)
    return merged


def _get_nested_value(doc: Mapping[str, Any], dotted_key: str) -> Any:
    cur: Any = doc
    for part in dotted_key.split("."):
        if not isinstance(cur, Mapping) or part not in cur:
            return None
        cur = cur[part]
    return cur


def _sort_documents(documents: list[dict], *, sort_by: str | None, sort_order: int) -> list[dict]:
    if not sort_by:
        return documents

    reverse = sort_order == -1
    # Keep Nones grouped at the end for ascending, at the start for descending.
    def _key(doc: Mapping[str, Any]):
        v = _get_nested_value(doc, sort_by)
        return (v is None, v)

    return sorted(documents, key=_key, reverse=reverse)


def _get_monomer_collections_for_query(
    db,
    *,
    owner_id: str | None,
    collections: MonomerCollections,
) -> list[tuple[str, dict | None]]:
    """Return [(collection_name, extra_filter)] to query.

    Default: public collection only.
    If owner_id provided: query both public and user-specific collection.
    """
    colls: list[tuple[str, dict | None]] = [(collections.public, None)]
    if not owner_id:
        return colls

    user_collection = _resolve_user_collection(collections.user, owner_id)
    if user_collection == "user_monomers":
        colls.append((user_collection, {"owner_id": owner_id}))
    else:
        colls.append((user_collection, None))
    return colls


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


def list_monomers(
    filters: dict | None = None,
    projection: dict | None = None,
    sort_by: str | None = None,
    sort_order: int = 1,
    limit: int = 10,
    offset: int = 0,
    *,
    owner_id: str | None = None,
    user_id: str | None = None,
    db_name: str | None = None,
    collections: MonomerCollections | None = None,
):
    try:
        db = _get_db(db_name)

        collections = collections or MonomerCollections()

        effective_owner_id = owner_id or user_id

        # By default, avoid returning non-JSON-serializable binary fields
        projection = _normalize_projection(projection, default_exclude_image_binary=True)

        # Query public + (optionally) user collection, then apply sort/pagination on the merged set.
        documents: list[dict] = []
        for coll_name, extra_filter in _get_monomer_collections_for_query(
            db,
            owner_id=effective_owner_id,
            collections=collections,
        ):
            coll = db[coll_name]
            q = _merge_filters(filters, extra_filter)
            documents.extend(list(coll.find(q, projection)))

        documents = _sort_documents(documents, sort_by=sort_by, sort_order=sort_order)
        if offset:
            documents = documents[offset:]
        if limit:
            documents = documents[:limit]

        return _encode_image_binary_in_docs(documents)
    
    except PyMongoError as e:
        raise e


def list_personal_monomers(
    filters: dict | None = None,
    projection: dict | None = None,
    sort_by: str | None = None,
    sort_order: int = 1,
    limit: int = 10,
    offset: int = 0,
    *,
    owner_id: str,
    db_name: str | None = None,
    collections: MonomerCollections | None = None,
):
    """List monomers from the user scope only.

    This does NOT merge with the public collection.
    """
    if not owner_id:
        raise ValueError("owner_id is required")

    db = _get_db(db_name)
    collections = collections or MonomerCollections()

    # By default, avoid returning non-JSON-serializable binary fields
    projection = _normalize_projection(projection, default_exclude_image_binary=True)

    user_collection = _resolve_user_collection(collections.user, owner_id)
    extra_filter = {"owner_id": owner_id}
    q = _merge_filters(filters, extra_filter)

    coll = db[user_collection]
    documents = list(coll.find(q, projection))

    documents = _sort_documents(documents, sort_by=sort_by, sort_order=sort_order)
    if offset:
        documents = documents[offset:]
    if limit:
        documents = documents[:limit]

    return _encode_image_binary_in_docs(documents)


def get_fields(
    *,
    owner_id: str | None = None,
    user_id: str | None = None,
    db_name: str | None = None,
    collections: MonomerCollections | None = None,
):
    try:
        db = _get_db(db_name)
        collections = collections or MonomerCollections()
        effective_owner_id = owner_id or user_id
        
        pipeline = [
            {"$project": {"fields": {"$objectToArray": "$$ROOT"}}},  # converts the entire document into an array of key-value pairs.
            {"$unwind": "$fields"},  # flattens that array so each key is on its own row.
            {"$group": {"_id": None, "allFields": {"$addToSet": "$fields.k"}}}  # collects all keys into a set (allFields).
        ]

        all_fields: set[str] = set()
        for coll_name, extra_filter in _get_monomer_collections_for_query(
            db,
            owner_id=effective_owner_id,
            collections=collections,
        ):
            coll = db[coll_name]
            coll_pipeline = list(pipeline)
            if extra_filter:
                coll_pipeline = [{"$match": extra_filter}] + coll_pipeline
            result = list(coll.aggregate(coll_pipeline))
            if result and isinstance(result[0], dict) and "allFields" in result[0]:
                all_fields.update(result[0]["allFields"])

        return [{"_id": None, "allFields": list(all_fields)}] if all_fields else []
    
    except PyMongoError as e:
        raise e


def search_monomers(
    search_text: str,
    projection: dict | None = None,
    limit: int = 0,
    offset: int = 0,
    *,
    owner_id: str | None = None,
    user_id: str | None = None,
    db_name: str | None = None,
    collections: MonomerCollections | None = None,
):
    """
    Performs a text search in the public_monomers collection
    on indexed fields (m_name, m_type, pdbName, etc.).
    """
    fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
    try:
        db = _get_db(db_name)
        collections = collections or MonomerCollections()
        effective_owner_id = owner_id or user_id

        # By default, avoid returning non-JSON-serializable binary fields
        projection = _normalize_projection(projection, default_exclude_image_binary=True)

        or_conditions = []
        for f in fields:
            or_conditions.append({ f: {"$regex": search_text, "$options": "i"} })

        query = { "$or": or_conditions }

        documents: list[dict] = []
        for coll_name, extra_filter in _get_monomer_collections_for_query(
            db,
            owner_id=effective_owner_id,
            collections=collections,
        ):
            coll = db[coll_name]
            q = _merge_filters(query, extra_filter)
            documents.extend(list(coll.find(q, projection)))

        # Keep previous behavior: paginate, but no explicit sorting
        if offset:
            documents = documents[offset:]
        if limit:
            documents = documents[:limit]
        return _encode_image_binary_in_docs(documents)
    except PyMongoError as e:
        raise e


def update_personal_monomers(
    *,
    db_name: str,
    owner_id: str,
    targets,
    id_field: str = "symbol",
    set_fields=None,
    unset_fields=None,
    rename_fields=None,
    inc_fields=None,
    push_fields=None,
    pull_fields=None,
    add_to_set_fields=None,
    raw_update=None,
    upsert: bool = False,
    ordered: bool = False,
    touch_updated_at: bool = True,
    allow_id_update: bool = False,
    collections: MonomerCollections | None = None,
) -> dict[str, Any]:
    """Update monomers in the user scope only.

    This wraps pypeptdb's `update_monomers` while forcing the user collection and
    ensuring legacy shared collection updates are scoped to the owner.
    """
    if not owner_id:
        raise ValueError("owner_id is required")
    if targets in (None, ""):
        raise ValueError("targets is required")

    db = get_db(name=db_name)
    collections = collections or MonomerCollections()

    user_collection = _resolve_user_collection(collections.user, owner_id)
    legacy_shared_user_collection = user_collection == "user_monomers"

    extra_filter = {"owner_id": owner_id} if legacy_shared_user_collection else None

    return update_monomers(
        db,
        targets,
        collection=user_collection,
        id_field=id_field,
        set_fields=set_fields,
        unset_fields=unset_fields,
        rename_fields=rename_fields,
        inc_fields=inc_fields,
        push_fields=push_fields,
        pull_fields=pull_fields,
        add_to_set_fields=add_to_set_fields,
        raw_update=raw_update,
        upsert=bool(upsert),
        ordered=bool(ordered),
        touch_updated_at=bool(touch_updated_at),
        allow_id_update=bool(allow_id_update),
        extra_filter=extra_filter,
    )


def get_monomers_with_image(
        filters: dict=None,
        projection: dict=None,
        sort_by: str=None,
        sort_order: int=1,
        limit: int=10,
        offset: int=0,
        search_text: str=None,
        *,
        owner_id: str | None = None,
        user_id: str | None = None,
        db_name: str | None = None,
        collections: MonomerCollections | None = None,
):
    db = _get_db(db_name)
    collections = collections or MonomerCollections()
    effective_owner_id = owner_id or user_id

    # For the images endpoint, we must be able to read image_binary to build image_url
    projection, keep_binary = _ensure_image_binary_available_for_images(projection)
    
    query: dict = dict(filters or {})

    if search_text:
        search_fields = ["m_name", "symbol", "m_type", "m_subtype", "natAnalog", "pdbName"]
        or_conditions = [{field: {"$regex": search_text, "$options": "i"}} for field in search_fields]
        if or_conditions:
            query = {"$and": [query, {"$or": or_conditions}]} if query else {"$or": or_conditions}

    documents: list[dict] = []
    for coll_name, extra_filter in _get_monomer_collections_for_query(
        db,
        owner_id=effective_owner_id,
        collections=collections,
    ):
        coll = db[coll_name]
        q = _merge_filters(query, extra_filter)
        documents.extend(list(coll.find(q, projection)))

    documents = _sort_documents(documents, sort_by=sort_by, sort_order=sort_order)
    if offset:
        documents = documents[offset:]
    if limit:
        documents = documents[:limit]

    # image_binary is stored directly on the monomer doc
    documents = _attach_image_url_from_binary(documents, keep_binary=keep_binary)
    if keep_binary:
        documents = _encode_image_binary_in_docs(documents)

    # No properties metadata anymore
    return documents, {}



def generate_owner_id(user_id: str, suffix: Optional[str] = None) -> str:
    """Generate a random token for owner identification."""
    import os
    import hashlib

    random_bytes = os.urandom(24)
    base_str = f"{random_bytes.hex()}"
    owner_id = hashlib.sha256(base_str.encode("utf-8")).hexdigest()
    return owner_id


@dataclass(frozen=True)
class MonomerCollections:
    public: str = "public_monomers"
    # Template supported: "user_{owner_id}" (recommended)
    # Legacy option: "user_monomers" (shared collection with owner_id field)
    user: str = "user_{owner_id}"


def _user_doc_id(owner_id: str, symbol: str) -> str:
    return f"{owner_id}:{symbol}"


def _resolve_user_collection(user_collection: str, owner_id: str) -> str:
    """Resolve the target collection name for user-scoped monomers.

    Supports a template collection name (recommended):
    - "user_{owner_id}"  -> "user_<owner_id>"

    Also supports explicit per-user collection names:
    - "user_user_test" (already resolved)

    And legacy shared collection:
    - "user_monomers"
    """
    if not user_collection:
        return f"user_{owner_id}"

    # Legacy shared collection name
    if user_collection == "user_monomers":
        return user_collection

    # Template formats
    if "{" in user_collection and "}" in user_collection:
        try:
            return user_collection.format(owner_id=owner_id, id=owner_id)
        except Exception:
            # Fall back to a safe default if the template is malformed
            return f"user_{owner_id}"

    return user_collection


def _sdf_payload_to_enriched_docs(sdf_content: str) -> list[dict[str, Any]]:
    """
    Convert raw SDF text (1..N molecules) into enriched MongoDB-ready documents.
    Ensures df['sdf'] matches EXACT per-record normalized SDF (no molblock rewrite).
    """
    if not sdf_content or not sdf_content.strip():
        raise ValueError("SDF payload is empty")

    normalized = _normalize_sdf_text(sdf=sdf_content)

    # Parse with RDKit from the SAME normalized string
    df = load_sdf_data(from_file=BytesIO(normalized.encode("utf-8")))

    # Split per-molecule records from the SAME normalized string
    records = split_sdf_records(normalized)
    if len(df) != len(records):
        raise ValueError(
            f"Mismatch: RDKit parsed {len(df)} molecules but SDF contains {len(records)} records."
        )

    df["sdf"] = records

    # Enrich (smiles, image_binary, etc.)
    df_enriched = clean_dataframe(df)

    return df_enriched.to_dict(orient="records")


def add_monomers_from_sdf(
    *,
    db_name: str,
    sdf_content: str,
    scope: str = "public",  # "public" | "user"
    owner_id: Optional[str] = None,
    collections: MonomerCollections = MonomerCollections(),
    write_mode: str = "upsert",  # "upsert" or "replace"
    backfill_canonic: bool = True,
) -> int:
    """
    Adds 1..N monomers from SDF. Returns affected count from add_monomers().
    """
    db = get_db(name=db_name)
    docs = _sdf_payload_to_enriched_docs(sdf_content)

    if scope == "public":
        # Expect symbol-based identity
        return add_monomers(
            db,
            docs,
            collection=collections.public,
            id_field="symbol",
            mode=write_mode,  # "upsert" is generally safer for API usage
            backfill_canonic=backfill_canonic,
        )

    if scope == "user":
        if not owner_id:
            raise ValueError("owner_id is required for user scope")

        user_collection = _resolve_user_collection(collections.user, owner_id)
        legacy_shared_user_collection = user_collection == "user_monomers"

        if legacy_shared_user_collection:
            # Shared collection: keep per-user uniqueness via scoped _id
            for d in docs:
                sym = d.get("symbol")
                if not sym:
                    raise ValueError("Missing symbol in parsed monomer document")
                d["owner_id"] = owner_id
                d["_id"] = _user_doc_id(owner_id, sym)
        else:
            # Per-user collection: _id can simply be the chemistry key
            for d in docs:
                sym = d.get("symbol")
                if not sym:
                    raise ValueError("Missing symbol in parsed monomer document")
                d["owner_id"] = owner_id

        # Optional: reject collisions against public (your stated rule)
        public_syms = set(
            x["symbol"]
            for x in db[collections.public].find(
                {"symbol": {"$in": [d["symbol"] for d in docs]}},
                {"symbol": 1, "_id": 0},
            )
        )
        collisions = sorted(public_syms.intersection({d["symbol"] for d in docs}))
        if collisions:
            raise ValueError(f"User monomers collide with public symbols: {collisions}")

        # Optional: reject duplicates for that owner (instead of upsert)
        # If you want strict "add only", you can check existence and throw.
        # Check duplicates within the user's scope
        existing_query: dict[str, Any]
        if legacy_shared_user_collection:
            existing_query = {"owner_id": owner_id, "symbol": {"$in": [d["symbol"] for d in docs]}}
        else:
            existing_query = {"symbol": {"$in": [d["symbol"] for d in docs]}}

        existing = set(
            x["symbol"]
            for x in db[user_collection].find(
                existing_query,
                {"symbol": 1, "_id": 0},
            )
        )
        if existing:
            raise ValueError(f"User monomers already exist for owner_id={owner_id}: {sorted(existing)}")

        if legacy_shared_user_collection:
            # IMPORTANT: scope_filter prevents mode="replace" from wiping all users,
            # and also scopes canonical SMILES backfill to that user.
            return add_monomers(
                db,
                docs,
                collection=user_collection,
                id_field="_id",
                mode=write_mode,
                backfill_canonic=backfill_canonic,
                scope_filter={"owner_id": owner_id},
            )

        return add_monomers(
            db,
            docs,
            collection=user_collection,
            id_field="symbol",
            mode=write_mode,
            backfill_canonic=backfill_canonic,
        )

    raise ValueError("scope must be 'public' or 'user'")


def delete_monomers_api(
    *,
    db_name: str,
    symbols: Iterable[str],
    scope: str = "public",
    owner_id: Optional[str] = None,
) -> dict[str, Any]:
    db = get_db(name=db_name)
    syms = list(symbols)

    if scope == "public":
        # delete by symbol
        return delete_monomers(
            db,
            {"symbol": {"$in": syms}},
            collection="public_monomers",
        )

    if scope == "user":
        if not owner_id:
            raise ValueError("owner_id is required for user scope")
        user_collection = _resolve_user_collection(MonomerCollections().user, owner_id)
        legacy_shared_user_collection = user_collection == "user_monomers"

        if legacy_shared_user_collection:
            # owner scoped delete
            return delete_monomers(
                db,
                {"symbol": {"$in": syms}},
                collection=user_collection,
                extra_filter={"owner_id": owner_id},
            )

        # per-user collection: delete by symbol
        return delete_monomers(
            db,
            {"symbol": {"$in": syms}},
            collection=user_collection,
        )

    raise ValueError("scope must be 'public' or 'user'")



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