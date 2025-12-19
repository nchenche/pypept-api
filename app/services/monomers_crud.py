from __future__ import annotations

import base64
from io import BytesIO
from typing import Any, Iterable, Literal, Mapping, Optional, Union

from bson.binary import Binary
from pymongo import UpdateOne
from pymongo.database import Database

from pypeptdb.database.ingestion import crud as pypept_crud
from pypeptdb.database.ingestion.data_cleaners import clean_dataframe
from pypeptdb.database.ingestion.data_serializers import create_mongodb_indexes
from pypeptdb.database.ingestion.ingest import _normalize_sdf_text, split_sdf_records
from pypeptdb.database.utils.db_connection import get_db
from pypeptdb.log import get_logger
from pypeptdb.utils.data_pypept import load_sdf_data

logger = get_logger(__name__)


def ingest_sdf_to_collection(
    *,
    sdf_content: str,
    db: Optional[Database] = None,
    collection: str = "public_monomers",
    mode: Literal["upsert", "replace"] = "upsert",
    ordered: bool = False,
    create_indexes: bool = True,
) -> int:
    """Ingest SDF text into Mongo using the pypeptdb ingestion pipeline.

    This follows pypeptdb.database.ingestion.ingest.ingest_data's flow, but lets the
    API choose the destination collection.
    """
    if not isinstance(sdf_content, str) or not sdf_content.strip():
        raise ValueError("Empty SDF payload")

    if db is None:
        db = get_db()

    normalized_sdf = _normalize_sdf_text(sdf=sdf_content)

    df = load_sdf_data(from_file=BytesIO(normalized_sdf.encode("utf-8")))
    sdf_records = split_sdf_records(normalized_sdf)
    if len(df) != len(sdf_records):
        raise ValueError(
            f"Mismatch: RDKit parsed {len(df)} molecules but SDF contains {len(sdf_records)} records. "
            "One record likely failed to parse."
        )
    df["sdf"] = sdf_records

    df_enriched = clean_dataframe(df)

    n = pypept_crud.add_monomers(
        db,
        df_enriched.to_dict(orient="records"),
        collection=collection,
        id_field="symbol",
        mode=mode,
        ordered=ordered,
    )

    if create_indexes:
        try:
            create_mongodb_indexes(db=db)
        except Exception as e:
            # Index creation is optional; don't fail ingestion on it
            logger.warning("Index creation failed: %s", e)

    return n


def _is_operator_update(update: Mapping[str, Any]) -> bool:
    return bool(update) and all(isinstance(k, str) and k.startswith("$") for k in update.keys())


def _build_update_doc(
    *,
    set_fields: Optional[Mapping[str, Any]] = None,
    unset_fields: Optional[Union[Iterable[str], Mapping[str, Any]]] = None,
    rename_fields: Optional[Mapping[str, str]] = None,
    inc_fields: Optional[Mapping[str, Any]] = None,
    push_fields: Optional[Mapping[str, Any]] = None,
    pull_fields: Optional[Mapping[str, Any]] = None,
    add_to_set_fields: Optional[Mapping[str, Any]] = None,
    raw_update: Optional[Mapping[str, Any]] = None,
    touch_updated_at: bool = True,
) -> dict[str, Any]:
    # Delegate to pypeptdb's internal builder so update semantics stay aligned.
    return pypept_crud._build_update_doc(
        set_fields=set_fields,
        unset_fields=unset_fields,
        rename_fields=rename_fields,
        inc_fields=inc_fields,
        push_fields=push_fields,
        pull_fields=pull_fields,
        add_to_set_fields=add_to_set_fields,
        raw_update=raw_update,
        touch_updated_at=touch_updated_at,
    )


def add_monomers(*args, **kwargs):
    """Re-export pypeptdb CRUD: add_monomers."""
    return pypept_crud.add_monomers(*args, **kwargs)


def update_monomers(
    db: Database,
    targets: Union[str, Iterable[str], Mapping[str, Mapping[str, Any]]],
    *,
    collection: str = "public_monomers",
    id_field: str = "_id",
    set_fields: Optional[Mapping[str, Any]] = None,
    unset_fields: Optional[Union[Iterable[str], Mapping[str, Any]]] = None,
    rename_fields: Optional[Mapping[str, str]] = None,
    inc_fields: Optional[Mapping[str, Any]] = None,
    push_fields: Optional[Mapping[str, Any]] = None,
    pull_fields: Optional[Mapping[str, Any]] = None,
    add_to_set_fields: Optional[Mapping[str, Any]] = None,
    raw_update: Optional[Mapping[str, Any]] = None,
    upsert: bool = False,
    ordered: bool = False,
    touch_updated_at: bool = True,
    allow_id_update: bool = False,
    scope_filter: Optional[Mapping[str, Any]] = None,
    extra_filter: Optional[Mapping[str, Any]] = None,
) -> dict[str, Any]:
    if scope_filter is not None and extra_filter is not None:
        raise TypeError("Provide only one of scope_filter or extra_filter")
    if scope_filter is None:
        scope_filter = extra_filter

    # If no owner scoping (etc.) is needed, use pypeptdb directly.
    if scope_filter is None:
        try:
            return pypept_crud.update_monomers(
                db,
                targets,
                collection=collection,
                id_field=id_field,
                scope_filter=None,
                set_fields=set_fields,
                unset_fields=unset_fields,
                rename_fields=rename_fields,
                inc_fields=inc_fields,
                push_fields=push_fields,
                pull_fields=pull_fields,
                add_to_set_fields=add_to_set_fields,
                raw_update=raw_update,
                upsert=upsert,
                ordered=ordered,
                touch_updated_at=touch_updated_at,
                allow_id_update=allow_id_update,
            )
        except TypeError:
            # Older pypeptdb versions don't accept scope_filter.
            return pypept_crud.update_monomers(
                db,
                targets,
                collection=collection,
                id_field=id_field,
                set_fields=set_fields,
                unset_fields=unset_fields,
                rename_fields=rename_fields,
                inc_fields=inc_fields,
                push_fields=push_fields,
                pull_fields=pull_fields,
                add_to_set_fields=add_to_set_fields,
                raw_update=raw_update,
                upsert=upsert,
                ordered=ordered,
                touch_updated_at=touch_updated_at,
                allow_id_update=allow_id_update,
            )

    # Otherwise, implement a thin query-scoping wrapper.
    if not isinstance(scope_filter, Mapping):
        raise TypeError("scope_filter must be a mapping")

    coll = db[collection]

    def _guard_no_id_mutation(update_doc: Mapping[str, Any]) -> None:
        if allow_id_update:
            return
        for op in ("$set", "$unset", "$rename", "$inc"):
            sub = update_doc.get(op)
            if not isinstance(sub, Mapping):
                continue
            if id_field in sub or "_id" in sub:
                raise ValueError("Updating document id is not allowed (set allow_id_update=True to override)")

    # Per-document bulk updates
    if isinstance(targets, Mapping):
        ops: list[UpdateOne] = []
        for doc_id, spec in targets.items():
            if not isinstance(spec, Mapping):
                raise TypeError("Per-document update spec must be a mapping")
            update_doc = _build_update_doc(raw_update=spec, touch_updated_at=touch_updated_at)
            _guard_no_id_mutation(update_doc)
            q: dict[str, Any] = {id_field: doc_id, **dict(scope_filter)}
            ops.append(UpdateOne(q, update_doc, upsert=upsert))

        if not ops:
            return {"matched": 0, "modified": 0, "upserted": 0}

        res = coll.bulk_write(ops, ordered=ordered)
        return {"matched": int(res.matched_count), "modified": int(res.modified_count), "upserted": int(res.upserted_count)}

    update_doc = _build_update_doc(
        set_fields=set_fields,
        unset_fields=unset_fields,
        rename_fields=rename_fields,
        inc_fields=inc_fields,
        push_fields=push_fields,
        pull_fields=pull_fields,
        add_to_set_fields=add_to_set_fields,
        raw_update=raw_update,
        touch_updated_at=touch_updated_at,
    )
    _guard_no_id_mutation(update_doc)

    if isinstance(targets, str):
        q: dict[str, Any] = {id_field: targets, **dict(scope_filter)}
        res = coll.update_one(q, update_doc, upsert=upsert)
        return {"matched": int(res.matched_count), "modified": int(res.modified_count), "upserted": 1 if res.upserted_id is not None else 0}

    if isinstance(targets, Iterable):
        ids = list(targets)
        q: dict[str, Any] = {id_field: {"$in": ids}, **dict(scope_filter)}
        res = coll.update_many(q, update_doc, upsert=upsert)
        return {"matched": int(res.matched_count), "modified": int(res.modified_count), "upserted": 0}

    raise TypeError("targets must be a str, an iterable of str, or a mapping of id->update")


def delete_monomers(
    db: Database,
    targets: Union[str, Iterable[str], Mapping[str, Any]],
    *,
    collection: str = "public_monomers",
    id_field: str = "_id",
    extra_filter: Optional[Mapping[str, Any]] = None,
    allow_delete_all: bool = False,
) -> dict[str, Any]:
    return pypept_crud.delete_monomers(
        db,
        targets,
        collection=collection,
        id_field=id_field,
        extra_filter=extra_filter,
        allow_delete_all=allow_delete_all,
    )
