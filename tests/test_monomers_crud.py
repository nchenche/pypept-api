import pytest

from pypeptdb.database.utils.db_connection import get_db

from app.services.monomers_crud import add_monomers, delete_monomers, update_monomers


@pytest.fixture
def db():
    db = get_db(name="test_db")
    if db is None:
        pytest.skip("MongoDB is not available")
    return db


def test_update_single_set_and_unset(db):
    db["public_monomers"].delete_many({})

    add_monomers(
        db,
        [
            {
                "_id": "Y",
                "symbol": "Y",
                "m_name": "Tyrosine",
                "pdbName": "TYR",
                "extra": "to_remove",
            }
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = update_monomers(
        db,
        "Y",
        collection="public_monomers",
        set_fields={"m_name": "Tyrosine (updated)", "new_field": 123},
        unset_fields=["extra"],
    )
    assert res["matched"] == 1

    doc = db["public_monomers"].find_one({"_id": "Y"})
    assert doc["m_name"] == "Tyrosine (updated)"
    assert doc["new_field"] == 123
    assert "extra" not in doc
    assert "updated_at" in doc


def test_update_multiple_same_update(db):
    db["public_monomers"].delete_many({})

    add_monomers(
        db,
        [
            {"_id": "A", "symbol": "A", "m_name": "Alanine"},
            {"_id": "C", "symbol": "C", "m_name": "Cysteine"},
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = update_monomers(
        db,
        ["A", "C"],
        collection="public_monomers",
        set_fields={"m_subtype": "natural"},
    )

    assert res["matched"] == 2
    assert db["public_monomers"].find_one({"_id": "A"})["m_subtype"] == "natural"
    assert db["public_monomers"].find_one({"_id": "C"})["m_subtype"] == "natural"


def test_update_per_document_bulk(db):
    db["public_monomers"].delete_many({})

    add_monomers(
        db,
        [
            {"_id": "A", "symbol": "A", "pdbName": "ALA"},
            {"_id": "Y", "symbol": "Y", "pdbName": "TYR"},
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = update_monomers(
        db,
        {
            "A": {"$set": {"pdbName": "ALA1"}},
            "Y": {"$unset": {"pdbName": ""}},
        },
        collection="public_monomers",
    )

    assert res["matched"] == 2
    assert db["public_monomers"].find_one({"_id": "A"})["pdbName"] == "ALA1"
    assert "pdbName" not in db["public_monomers"].find_one({"_id": "Y"})


def test_delete_single(db):
    db["public_monomers"].delete_many({})
    add_monomers(
        db,
        [
            {"_id": "A", "symbol": "A"},
            {"_id": "Y", "symbol": "Y"},
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = delete_monomers(db, "Y", collection="public_monomers")
    assert res["deleted"] == 1
    assert db["public_monomers"].find_one({"_id": "Y"}) is None
    assert db["public_monomers"].find_one({"_id": "A"}) is not None


def test_delete_many_ids(db):
    db["public_monomers"].delete_many({})
    add_monomers(
        db,
        [
            {"_id": "A", "symbol": "A"},
            {"_id": "C", "symbol": "C"},
            {"_id": "Y", "symbol": "Y"},
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = delete_monomers(db, ["A", "C"], collection="public_monomers")
    assert res["deleted"] == 2
    assert db["public_monomers"].find_one({"_id": "A"}) is None
    assert db["public_monomers"].find_one({"_id": "C"}) is None
    assert db["public_monomers"].find_one({"_id": "Y"}) is not None


def test_delete_by_filter(db):
    db["public_monomers"].delete_many({})
    add_monomers(
        db,
        [
            {"_id": "cap1", "symbol": "cap1", "m_type": "cap"},
            {"_id": "cap2", "symbol": "cap2", "m_type": "cap"},
            {"_id": "A", "symbol": "A", "m_type": "aa"},
        ],
        collection="public_monomers",
        mode="upsert",
    )

    res = delete_monomers(db, {"m_type": "cap"}, collection="public_monomers")
    assert res["deleted"] == 2
    assert db["public_monomers"].find_one({"_id": "A"}) is not None


def test_delete_filter_guard(db):
    with pytest.raises(ValueError):
        delete_monomers(db, {}, collection="public_monomers")
