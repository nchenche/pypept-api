from __future__ import annotations
import base64
import ast
from dataclasses import dataclass
from datetime import datetime
from io import BytesIO
import re
from typing import Any, Iterable, Mapping, Optional, Sequence

from pymongo.errors import DuplicateKeyError, PyMongoError

from pypeptdb.database.utils.db_connection import get_db
from pypeptdb.database.ingestion.data_serializers import _normalize_sdf_text, split_sdf_records
from pypeptdb.utils.data_pypept import load_sdf_data
from pypeptdb.database.ingestion.data_cleaners import clean_dataframe
from app.services.monomers_crud import add_monomers, update_monomers, delete_monomers
from pypeptdb.database.ingestion import crud as pypept_ingest_crud


def _safe_set_sd_tag_value(sdf_record: str, tag: str, value: Any) -> str:
    """Safe replacement for pypeptdb's _set_sd_tag_value.

    pypeptdb's implementation uses a replacement string like "\\1{value}\\3".
    If `value` starts with a digit (e.g. "2-amino..."), the regex engine may
    interpret "\\12" as a backreference to group 12 and raise:
    "invalid group reference".

    This version uses a callable replacement and is safe for any value.
    """
    value_str = "" if value is None else str(value)

    pattern = re.compile(
        rf"(>\s*<\s*{re.escape(tag)}\s*>[^\n]*\n)([^\n\r]*)(\r?\n)",
        flags=0,
    )

    def _repl(m: re.Match) -> str:
        return m.group(1) + value_str + m.group(3)

    out, n = pattern.subn(_repl, sdf_record, count=1)
    if n == 1:
        return out

    insert = f"\n>  <{tag}>\n{value_str}\n\n"
    if "$$$$" in sdf_record:
        return sdf_record.replace("$$$$", f"{insert}$$$$", 1)
    return sdf_record.rstrip() + insert + "$$$$\n"


# Patch pypeptdb in-process so all SDF-driven update paths become robust.
# This keeps backwards compatibility and avoids requiring a pypeptdb release.
try:
    if getattr(pypept_ingest_crud, "_set_sd_tag_value", None) is not _safe_set_sd_tag_value:
        pypept_ingest_crud._set_sd_tag_value = _safe_set_sd_tag_value  # type: ignore[attr-defined]
except Exception:
    # If patching fails for any reason, leave behavior unchanged.
    pass


MONOMERS_COLLECTION_NAME = "public_monomers"


_LIST_LIKE_SD_TAGS: set[str] = {
    "m_Rgroups",
    "m_RgroupIdx",
    "m_attachmentPointIdx",
}


def _normalize_list_like_sd_tag(tag: str, value: Any) -> Any:
    """Normalize list-like monomer SD tag values to canonical CSV-ish single-line strings.

    The monomer SDF parsing logic expects these tags to be stored as comma-separated
    strings such as: H,OH,None,None.

    If clients send arrays (JSON list) or a Python list string representation
    like "['H', 'OH', None, None]", we normalize them back to the canonical form.
    """
    if tag not in _LIST_LIKE_SD_TAGS:
        return value

    if value is None:
        return None

    parsed = value

    # If value is a string that looks like a Python list literal, parse it.
    if isinstance(value, str):
        s = value.strip()
        if s.startswith("[") and s.endswith("]"):
            try:
                parsed = ast.literal_eval(s)
            except Exception:
                parsed = value
        else:
            # Allow CSV-ish strings as already-canonical inputs.
            parsed = value

    # Convert list/tuple inputs to canonical CSV-ish string.
    if isinstance(parsed, (list, tuple)):
        items = list(parsed)
    elif isinstance(parsed, str):
        # Treat as CSV-ish: split and strip.
        items = [p.strip() for p in parsed.split(",")]
    else:
        # Fallback: don't mutate unknown types.
        return value

    normalized_tokens: list[str] = []
    for item in items:
        if item is None:
            normalized_tokens.append("None")
            continue

        if isinstance(item, str):
            token = item.strip()
            # Clean up tokens originating from bad list-string forms.
            token = token.strip("[]")
            token = token.strip("\"")
            token = token.strip("'")
            token = token.strip()
            if token.lower() in {"none", "null", ""}:
                normalized_tokens.append("None")
            else:
                normalized_tokens.append(token)
            continue

        # Numeric / other types
        if tag != "m_Rgroups":
            try:
                normalized_tokens.append(str(int(item)))
            except Exception:
                normalized_tokens.append(str(item))
        else:
            normalized_tokens.append(str(item))

    return ",".join(normalized_tokens)


def normalize_monomer_tag_updates(tag_updates: Mapping[str, Any]) -> dict[str, Any]:
    """Normalize tag_updates before writing them into SDF SD tags."""
    out: dict[str, Any] = dict(tag_updates or {})
    for tag, value in list(out.items()):
        if tag in _LIST_LIKE_SD_TAGS:
            out[tag] = _normalize_list_like_sd_tag(tag, value)
    return out


def check_monomer_fields_exist(
    *,
    symbol: str | None = None,
    name: str | None = None,
    pdb: str | None = None,
    owner_id: str | None = None,
    user_id: str | None = None,
    db_name: str | None = None,
    collections: MonomerCollections | None = None,
) -> dict[str, Any]:
    """Check whether monomers already exist by key fields.

    Searches across:
    - public collection always
    - and, when owner_id/user_id provided, the corresponding user collection

    Matching rules:
    - symbol: exact match
    - name/pdb: case-insensitive exact match (regex anchored)
    """
    effective_owner_id = owner_id or user_id

    def _clean(s: str | None) -> str | None:
        if s is None:
            return None
        s2 = str(s).strip()
        return s2 or None

    symbol = _clean(symbol)
    name = _clean(name)
    pdb = _clean(pdb)
    if not any([symbol, name, pdb]):
        raise ValueError("At least one of symbol, name, or pdb is required")

    db = _get_db(db_name)
    collections = collections or MonomerCollections()

    fields_to_check: list[tuple[str, str, str | None]] = [
        ("symbol", "symbol", symbol),
        ("name", "m_name", name),
        ("pdb", "pdbName", pdb),
    ]

    out: dict[str, Any] = {"symbol": None, "name": None, "pdb": None}
    for label, mongo_field, value in fields_to_check:
        if value is None:
            continue

        if label == "symbol":
            query_base: dict[str, Any] = {mongo_field: value}
        else:
            # case-insensitive exact match
            query_base = {mongo_field: {"$regex": f"^{re.escape(value)}$", "$options": "i"}}

        where: list[dict[str, Any]] = []
        exists = False
        for coll_name, extra_filter in _get_monomer_collections_for_query(
            db,
            owner_id=effective_owner_id,
            collections=collections,
        ):
            q = _merge_filters(query_base, extra_filter)
            doc = db[coll_name].find_one(q, {"_id": 1, "symbol": 1, "m_name": 1, "pdbName": 1, "owner_id": 1})
            if doc:
                exists = True
                where.append({
                    "collection": coll_name,
                    "_id": str(doc.get("_id")) if doc.get("_id") is not None else None,
                    "symbol": doc.get("symbol"),
                    "m_name": doc.get("m_name"),
                    "pdbName": doc.get("pdbName"),
                    "owner_id": doc.get("owner_id"),
                })

        out[label] = {"value": value, "exists": exists, "where": where}

    return out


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
    include_images: bool = False,
):
    try:
        db = _get_db(db_name)

        collections = collections or MonomerCollections()

        effective_owner_id = owner_id or user_id

        # By default, avoid returning non-JSON-serializable binary fields.
        # If include_images=True, allow image_binary to be returned (it will be base64-encoded).
        projection = _normalize_projection(
            projection,
            default_exclude_image_binary=not bool(include_images),
        )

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


def get_public_monomer(
    identifier: str,
    *,
    projection: dict | None = None,
    db_name: str | None = None,
    collection: str = MONOMERS_COLLECTION_NAME,
) -> dict | None:
    """Fetch a single monomer from the public collection by _id or symbol.

    Returns the document dict, or None if not found.
    """
    db = _get_db(db_name)
    projection = _normalize_projection(projection, default_exclude_image_binary=True)

    query: dict[str, Any] = {"$or": [{"_id": identifier}, {"symbol": identifier}]}
    doc = db[collection].find_one(query, projection)
    if doc is None:
        return None

    _encode_image_binary_in_docs([doc])
    return doc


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
    projection = _normalize_projection(projection, default_exclude_image_binary=False)

    user_collection = _resolve_user_collection(collections.user, owner_id)

    # Only the legacy shared collection needs owner scoping.
    extra_filter = {"owner_id": owner_id} if user_collection == "user_monomers" else None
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
    include_images: bool = False,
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

        # By default, avoid returning non-JSON-serializable binary fields.
        # If include_images=True, allow image_binary to be returned (it will be base64-encoded).
        projection = _normalize_projection(
            projection,
            default_exclude_image_binary=not bool(include_images),
        )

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


def _format_sdf_tag_value(value: Any) -> str:
    if value is None:
        return "None"
    if isinstance(value, (list, tuple)):
        return ",".join(_format_sdf_tag_value(x) for x in value)
    return str(value)


def _sync_sdf_tags_text(*, sdf_text: str, doc: Mapping[str, Any], keys: set[str]) -> str:
    """Update existing SDF data-item tags in `sdf_text` to match values in `doc`.

    Only tags already present in the SDF are updated; nothing new is added.
    """
    if not sdf_text or not isinstance(sdf_text, str):
        return sdf_text

    out = sdf_text
    for key in keys:
        # Match: ">  <key>  (N)" then capture value lines until blank line.
        pattern = re.compile(
            rf'(>\s*<\s*{re.escape(str(key))}\s*>[^\n]*\n)(.*?)(\n\s*\n)',
            re.DOTALL,
        )
        if not pattern.search(out):
            continue

        # If the field is missing/unset, remove that tag block.
        if key not in doc or doc.get(key) is None:
            out = pattern.sub("", out)
            continue

        replacement_value = _format_sdf_tag_value(doc.get(key)).rstrip("\n") + "\n"

        def _repl(m: re.Match):
            return m.group(1) + replacement_value + m.group(3)

        out = pattern.sub(_repl, out)

    return out


def sync_sdf_tags_in_collection(
    db,
    *,
    collection: str,
    match_query: dict[str, Any],
    keys: set[str],
) -> dict[str, int]:
    """Sync SDF tags for matching docs in `collection`.

    Updates `sdf` only when it exists and actually changes.
    """
    if not collection:
        raise ValueError("collection is required")
    if not isinstance(match_query, dict) or not match_query:
        raise ValueError("match_query must be a non-empty dict")
    if not keys:
        return {"matched": 0, "modified": 0}

    coll = db[collection]
    matched = 0
    modified = 0
    projection: dict[str, Any] = {"sdf": 1}
    for k in keys:
        if str(k) == "_id":
            continue
        projection[str(k)] = 1

    for doc in coll.find(match_query, projection):
        matched += 1
        sdf_text = doc.get("sdf")
        if not isinstance(sdf_text, str) or not sdf_text.strip():
            continue

        new_sdf = _sync_sdf_tags_text(sdf_text=sdf_text, doc=doc, keys=keys)
        if new_sdf != sdf_text:
            r = coll.update_one({"_id": doc.get("_id")}, {"$set": {"sdf": new_sdf}})
            modified += int(r.modified_count)
    return {"matched": matched, "modified": modified}


def _apply_simple_updates_to_doc(
    doc: dict[str, Any],
    *,
    set_fields: dict[str, Any] | None,
    unset_fields,
    raw_update,
    touch_updated_at: bool,
) -> dict[str, Any]:
    new_doc = dict(doc)

    if isinstance(set_fields, dict):
        for k, v in set_fields.items():
            if k == "_id":
                continue
            new_doc[k] = v

    if isinstance(unset_fields, (list, tuple)):
        for k in unset_fields:
            if k == "_id":
                continue
            new_doc.pop(str(k), None)

    if raw_update is not None:
        if not isinstance(raw_update, dict):
            raise ValueError("raw_update must be a dict")
        unsupported = set(raw_update.keys()) - {"$set", "$unset"}
        if unsupported:
            raise ValueError(f"raw_update operators not supported for rename: {sorted(unsupported)}")
        if isinstance(raw_update.get("$set"), dict):
            for k, v in raw_update["$set"].items():
                if k == "_id":
                    continue
                new_doc[k] = v
        if isinstance(raw_update.get("$unset"), dict):
            for k in raw_update["$unset"].keys():
                if k == "_id":
                    continue
                new_doc.pop(str(k), None)

    if touch_updated_at:
        new_doc["updated_at"] = datetime.utcnow()

    return new_doc


def rename_monomer_document(
    db,
    *,
    collection: str,
    id_field: str,
    target: str,
    desired_symbol: str,
    scope_filter: dict[str, Any] | None = None,
    extra_filter: dict[str, Any] | None = None,
    set_fields: dict[str, Any] | None = None,
    unset_fields=None,
    raw_update=None,
    touch_updated_at: bool = True,
) -> dict[str, Any]:
    """Rename a monomer by creating a new doc with a new _id and deleting the old one.

    MongoDB `_id` is immutable, so symbol changes that require `_id` alignment must
    be implemented as insert+delete.
    """
    if not collection:
        raise ValueError("collection is required")
    if not target:
        raise ValueError("target is required")
    if not desired_symbol or not isinstance(desired_symbol, str) or not desired_symbol.strip():
        raise ValueError("desired_symbol is required")

    coll = db[collection]
    if scope_filter is not None and extra_filter is not None:
        raise TypeError("Provide only one of scope_filter or extra_filter")
    if scope_filter is None:
        scope_filter = extra_filter

    q: dict[str, Any] = {id_field: target}
    if scope_filter:
        q = {"$and": [q, scope_filter]}

    old_doc = coll.find_one(q)
    if not old_doc:
        return {"renamed": 0, "message": "not found"}

    old_id = old_doc.get("_id")
    desired_symbol = desired_symbol.strip()

    # Build new document
    new_doc = dict(old_doc)

    # Apply the updates to the new doc first
    new_doc = _apply_simple_updates_to_doc(
        new_doc,
        set_fields=set_fields,
        unset_fields=unset_fields,
        raw_update=raw_update,
        touch_updated_at=touch_updated_at,
    )

    # Keep identity fields aligned (symbol/m_abbr) and compute new _id.
    new_doc["symbol"] = desired_symbol
    new_doc["m_abbr"] = desired_symbol

    if collection == "user_monomers":
        # legacy shared collection uses an owner-scoped _id
        owner_id = None
        if isinstance(scope_filter, dict):
            owner_id = scope_filter.get("owner_id")
        owner_id = owner_id or new_doc.get("owner_id")
        if not owner_id:
            raise ValueError("owner_id is required to rename documents in user_monomers")
        new_id = _user_doc_id(str(owner_id), desired_symbol)
    else:
        new_id = desired_symbol

    new_doc["_id"] = new_id

    # Sync SDF tags to match the new doc (only if tags exist)
    keys = set()
    if isinstance(set_fields, dict):
        keys.update(set_fields.keys())
    if isinstance(unset_fields, (list, tuple)):
        keys.update([str(x) for x in unset_fields])
    if isinstance(raw_update, dict):
        if isinstance(raw_update.get("$set"), dict):
            keys.update(raw_update["$set"].keys())
        if isinstance(raw_update.get("$unset"), dict):
            keys.update(raw_update["$unset"].keys())
    keys.update({"symbol", "m_abbr"})
    if isinstance(new_doc.get("sdf"), str):
        new_doc["sdf"] = _sync_sdf_tags_text(sdf_text=new_doc["sdf"], doc=new_doc, keys=keys)

    # Insert new doc then delete old one
    try:
        coll.insert_one(new_doc)
    except DuplicateKeyError as e:
        raise e

    del_q: dict[str, Any] = {"_id": old_id}
    if collection == "user_monomers" and scope_filter:
        del_q = {"$and": [del_q, scope_filter]}
    r = coll.delete_one(del_q)

    return {"renamed": int(r.deleted_count), "old_id": old_id, "new_id": new_id}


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

    New behavior (pypeptdb >= current): "update == recreate from stored SDF".
    We treat provided updates as SD-tag edits, then re-ingest the updated SDF so
    derived fields (smiles/image_binary/_id/etc) stay consistent.
    """
    if not owner_id:
        raise ValueError("owner_id is required")
    if targets in (None, ""):
        raise ValueError("targets is required")

    db = get_db(name=db_name)
    collections = collections or MonomerCollections()

    user_collection = _resolve_user_collection(collections.user, owner_id)
    legacy_shared_user_collection = user_collection == "user_monomers"
    scope_filter = {"owner_id": owner_id} if legacy_shared_user_collection else None

    # Translate update payload into SD tag updates.
    # - Prefer per-target mapping when `targets` is a dict.
    # - Otherwise use `set_fields` and `unset_fields` as a shared tag_updates mapping.
    per_target: dict[str, dict[str, Any]] = {}

    if isinstance(targets, dict):
        for k, v in targets.items():
            if isinstance(v, dict):
                per_target[str(k)] = dict(v)
            else:
                raise ValueError("When targets is a dict, each value must be a dict of tag_updates")
    else:
        tag_updates: dict[str, Any] = {}
        if isinstance(set_fields, dict):
            tag_updates.update(set_fields)
        if isinstance(unset_fields, (list, tuple)):
            for k in unset_fields:
                tag_updates[str(k)] = None

        # Ignore non-tag patch operators for this SDF-driven workflow.
        if raw_update is not None or rename_fields or inc_fields or push_fields or pull_fields or add_to_set_fields:
            pass

        if not tag_updates:
            raise ValueError("No tag updates provided (use set_fields and/or unset_fields, or per-target dict)")

        if isinstance(targets, str):
            per_target = {targets: tag_updates}
        elif isinstance(targets, (list, tuple)):
            per_target = {str(t): dict(tag_updates) for t in targets}
        else:
            raise TypeError("targets must be str, list[str], or dict[target->tag_updates]")

    results: list[dict[str, Any]] = []
    updated = 0
    renamed = 0

    for source_id, tag_updates in per_target.items():
        if not isinstance(tag_updates, dict) or not tag_updates:
            raise ValueError("tag_updates must be a non-empty dict")

        tag_updates = normalize_monomer_tag_updates(tag_updates)

        # Determine rename vs edit-in-place.
        desired_symbol = tag_updates.get("symbol") or tag_updates.get("m_abbr")
        if desired_symbol is not None and str(desired_symbol) != str(source_id):
            # Rename: use pypeptdb helper that recreates under new symbol and deletes source.
            res = pypept_ingest_crud.rename_monomer_symbol(
                db,
                source_symbol=str(source_id),
                new_symbol=str(desired_symbol),
                collection=user_collection,
                scope_filter=scope_filter,
                delete_source=True,
                allow_target_overwrite=False,
                backfill_canonic=True,
            )
            renamed += 1
            results.append(res)

            # Apply remaining tag updates (other than symbol/m_abbr) to the renamed doc.
            remaining_updates = {
                k: v for k, v in tag_updates.items()
                if k not in ("symbol", "m_abbr", "_id")
            }
            if remaining_updates:
                try:
                    extra_res = pypept_ingest_crud.recreate_monomer_from_sdf(
                        db,
                        source_id=str(desired_symbol),
                        tag_updates=remaining_updates,
                        collection=user_collection,
                        id_field=id_field,
                        scope_filter=scope_filter,
                        delete_source=False,
                        allow_target_overwrite=False,
                        backfill_canonic=True,
                    )
                    results.append({"post_rename_update": extra_res})
                    updated += 1
                except Exception as e:
                    # Log but don't fail the entire operation; rename succeeded.
                    logger.warning(
                        "Rename succeeded but post-rename update failed for %s: %s",
                        desired_symbol, e,
                    )
                    results.append({"post_rename_update_error": str(e)})
            continue

        # Edit-in-place: recreate from stored SDF and upsert back onto the same id.
        res = pypept_ingest_crud.recreate_monomer_from_sdf(
            db,
            source_id=str(source_id),
            tag_updates=tag_updates,
            collection=user_collection,
            id_field=id_field,
            scope_filter=scope_filter,
            delete_source=False,
            allow_target_overwrite=False,
            backfill_canonic=True,
        )
        updated += 1
        results.append(res)

    return {"updated": updated, "renamed": renamed, "results": results}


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


def _extract_record_symbol(rec: str, idx: int) -> str:
    """Extract the symbol from an SDF record, falling back to molecule name or index."""
    m = re.search(r">\s*<\s*symbol\s*>[^\n]*\n([^\n]*)", rec)
    if m and m.group(1).strip():
        return m.group(1).strip()
    first_line = rec.split("\n", 1)[0].strip()
    return first_line or f"<record#{idx}>"


def _sdf_payload_to_enriched_docs(
    sdf_content: str,
    *,
    skip_invalid: bool = False,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """
    Convert raw SDF text (1..N molecules) into enriched MongoDB-ready documents.
    Ensures df['sdf'] matches EXACT per-record normalized SDF (no molblock rewrite).

    Returns (docs, skipped) where *skipped* is a list of
    ``{"index": int, "symbol": str, "reason": str}`` for records RDKit could not parse.
    When *skip_invalid* is False (default), a mismatch raises ValueError instead.
    """
    if not sdf_content or not sdf_content.strip():
        raise ValueError("SDF payload is empty")

    normalized = _normalize_sdf_text(sdf=sdf_content)

    # Split per-molecule records from the normalized string
    records = split_sdf_records(normalized)

    # Iterate with ForwardSDMolSupplier to detect which records RDKit rejects.
    from rdkit import Chem

    valid_indices: list[int] = []
    skipped: list[dict[str, Any]] = []
    supplier = Chem.ForwardSDMolSupplier(
        BytesIO(normalized.encode("utf-8")),
        sanitize=False,
        removeHs=False,
        strictParsing=True,
    )
    for idx, mol in enumerate(supplier):
        if mol is None:
            symbol = _extract_record_symbol(records[idx], idx) if idx < len(records) else f"<record#{idx}>"
            skipped.append({"index": idx, "symbol": symbol, "reason": "RDKit failed to parse molblock"})
            continue
        # Try sanitization to catch valence / chemistry errors
        try:
            Chem.SanitizeMol(mol)
        except Exception as e:
            symbol = _extract_record_symbol(records[idx], idx) if idx < len(records) else f"<record#{idx}>"
            skipped.append({"index": idx, "symbol": symbol, "reason": str(e)})
            continue
        valid_indices.append(idx)

    if skipped and not skip_invalid:
        raise ValueError(
            f"RDKit failed to parse {len(skipped)} of {len(records)} records. "
            f"Failed records: {skipped}"
        )

    if not valid_indices:
        raise ValueError("No valid molecules found in SDF payload")

    # Rebuild a clean SDF from only the valid records and re-parse via load_sdf_data
    valid_sdf = "".join(records[i] for i in valid_indices)
    df = load_sdf_data(from_file=BytesIO(valid_sdf.encode("utf-8")))
    valid_records = [records[i] for i in valid_indices]
    df["sdf"] = valid_records

    # Enrich (smiles, image_binary, etc.)
    df_enriched = clean_dataframe(df)

    return df_enriched.to_dict(orient="records"), skipped


def add_monomers_from_sdf(
    *,
    db_name: str,
    sdf_content: str,
    scope: str = "public",  # "public" | "user"
    owner_id: Optional[str] = None,
    collections: MonomerCollections = MonomerCollections(),
    write_mode: str = "upsert",  # "upsert" or "replace"
    backfill_canonic: bool = True,
    skip_invalid: bool = False,
) -> dict[str, Any]:
    """
    Adds 1..N monomers from SDF.

    Returns ``{"added": int, "skipped": list}`` where *skipped* contains
    details of records RDKit could not parse (empty when all records are valid).
    """
    db = get_db(name=db_name)
    docs, skipped = _sdf_payload_to_enriched_docs(sdf_content, skip_invalid=skip_invalid)

    def _result(added: int) -> dict[str, Any]:
        return {"added": added, "skipped": skipped}

    if scope == "public":
        # Expect symbol-based identity
        return _result(add_monomers(
            db,
            docs,
            collection=collections.public,
            id_field="symbol",
            mode=write_mode,  # "upsert" is generally safer for API usage
            backfill_canonic=backfill_canonic,
        ))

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
            return _result(add_monomers(
                db,
                docs,
                collection=user_collection,
                id_field="_id",
                mode=write_mode,
                backfill_canonic=backfill_canonic,
                scope_filter={"owner_id": owner_id},
            ))

        return _result(add_monomers(
            db,
            docs,
            collection=user_collection,
            id_field="symbol",
            mode=write_mode,
            backfill_canonic=backfill_canonic,
        ))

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


    sdf_content_valid = """

     RDKit          2D

  7  6  0  0  0  0  0  0  0  0999 V2000
    2.0625    0.7145    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2375    0.7145    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.8250    1.4289    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.8250    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.2375    2.1434    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
    1.2375   -0.7145    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  1
  2  3  1  0
  3  6  1  0
  2  4  1  0
  4  7  1  0
  4  5  2  0
M  RGP  2   6   1   7   2
V    6 *
V    7 *
M  END

>  <m_name>  (1) 
Alanine

>  <symbol>  (1) 
A

>  <m_abbr>  (1) 
A

>  <m_type>  (1) 
aa

>  <m_subtype>  (1) 
natural

>  <m_Rgroups>  (1) 
H,OH,None,None

>  <m_RgroupIdx>  (1) 
5,6,None,None

>  <m_attachmentPointIdx>  (1) 
2,3,None,None

>  <natAnalog>  (1) 
A

>  <pdbName>  (1) 
ALA

$$$$
"""

    sdf_content_valid_2 = """

     RDKit          2D

 12 12  0  0  0  0  0  0  0  0999 V2000
   -1.8157    0.9682    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.6493   -1.6245    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -1.1505    2.3126    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -0.9841   -0.2801    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5128   -0.1840    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.5067    0.0081    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.6750    1.2564    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8414   -1.3363    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.1781    1.1604    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3445   -1.4324    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.1463   -1.7206    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
   -3.3127    0.8721    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
  1  3  2  0
  4  1  1  0
  4  2  1  6
  4  5  1  0
  5  9  2  0
  6  7  2  0
  8  6  1  0
  9  7  1  0
 10  5  1  0
 10  8  2  0
  2 11  1  0
  1 12  1  0
M  RGP  2  11   1  12   2
V   11 *
V   12 *
M  END

>  <m_name>
(2S)-Amino(Phenyl)Ethanoic Acid

>  <symbol>
004

>  <m_abbr>
004

>  <m_type>
aa

>  <m_subtype>
natural

>  <m_Rgroups>
H,OH,None,None

>  <m_RgroupIdx>
10,11,None,None

>  <m_attachmentPointIdx>
1,0,None,None

>  <natAnalog>
004

>  <pdbName>
004

$$$$
"""

    sdf_content_invalid = """

     RDKit          2D

 46 47  0  0  0  0  0  0  0  0999 V2000
    6.1458   -0.5410    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    5.4108    0.7666    0.0000 C   0  0  0  0  0  5  0  0  0  0  0  0
    5.1674    2.2467    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.3275    3.1976    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.3766    4.3577    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.2784    2.0375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.4875    4.1485    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6330   -2.5078    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.8765   -1.0276    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.7705   -3.0370    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.9306   -2.0861    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.3341   -2.6153    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.5776   -4.0954    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    4.4942   -1.6644    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.2508   -0.1843    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    5.8978   -2.1936    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.0578   -1.2427    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.4614   -1.7719    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.8144    0.2374    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.6215   -0.8210    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.9745    1.1883    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    9.3780    0.6591    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.7931   -3.4587    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -3.1967   -2.9294    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -4.3567   -3.8803    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.7603   -3.3511    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -6.0037   -1.8710    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -6.9204   -4.3020    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.4073   -1.3418    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.3239   -3.7728    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.5674   -2.2927    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.4401   -1.4493    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.2800   -0.4984    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -4.8437   -0.9201    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.0871    0.5600    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.9270    1.5109    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -6.4907    1.0892    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -6.7341    2.5693    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.1377    3.0985    0.0000 C   0  0  0  0  0  3  0  0  0  0  0  0
   -8.3811    4.5786    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -5.5740    3.5202    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.8175    5.0003    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -4.6574    5.9512    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.2210    5.5295    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8472    0.3449    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
    6.8262    1.2634    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  1  0
  3  4  1  0
  4  5  1  0
  4  6  1  0
  4  7  1  0
  8  9  2  0
  8 10  1  0
 10 11  1  0
 11 12  1  0
 12 13  1  1
 12 14  1  0
 14 15  1  0
 14 16  1  1
 16 17  1  0
 17 18  2  0
 17 19  1  0
 18 20  1  0
 19 21  2  0
 20 22  2  0
 21 22  1  0
 23 24  1  0
 24 25  1  1
 24 32  1  0
 25 26  1  0
 26 27  1  0
 26 28  1  0
 27 29  1  0
 28 30  1  0
 29 31  1  0
 30 31  1  0
 32 33  1  6
 32 34  1  0
 34 35  1  0
 35 36  2  0
 37 38  1  0
 38 39  1  0
 38 41  1  6
 39 40  2  0
 41 42  1  0
 42 43  1  0
 42 44  1  0
  2 15  1  0
  8 23  1  0
 35 37  1  0
 15 45  1  0
  2 46  1  0
M  RAD  1  39   2
M  RGP  2  45   1  46   2
V   45 *
V   46 *
M  END

>  <m_name>
5-Cyclohexyl-4Pentanoylamino-2,3-Dihydroxybenzoic Acid

>  <symbol>
0EO

>  <m_abbr>
0EO

>  <m_type>
aa

>  <m_subtype>
non-natural

>  <m_Rgroups>
H,OH,None,None

>  <m_RgroupIdx>
44,45,None,None

>  <m_attachmentPointIdx>
14,1,None,None

>  <natAnalog>
0EO

>  <pdbName>
0EO

$$$$
"""
# removed ';'

# from pypeptdb.utils.data_pypept import get_monomers_df

    sdf_content = sdf_content_invalid

    normalized = _normalize_sdf_text(sdf=sdf_content)


    source = BytesIO(normalized.encode("utf-8"))
    df = get_monomers_df(source)


    df = load_sdf_data(sdf_content=normalized)