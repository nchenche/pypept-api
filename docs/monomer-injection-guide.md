# Monomer Injection & Database Management Guide

## Overview

The pypept-api supports targeting **any MongoDB database by name** via the `db_name` parameter. This allows injecting monomers into a fresh database without affecting the default `pepedit` one.

---

## 1. Injecting Monomers from an SDF File

### Endpoint

```
POST /api/db/monomers/add
```

### Parameters

| Parameter          | Source               | Default    | Description                                                        |
| ------------------ | -------------------- | ---------- | ------------------------------------------------------------------ |
| `db_name`          | query / body / form  | `test_db`  | Target MongoDB database name                                       |
| `scope`            | query / body / form  | `public`   | `"public"` or `"user"`                                             |
| `owner_id`         | query / body / form  | —          | If set, forces `scope=user` (except `rpbs_staff` → `public`)      |
| `write_mode`       | query / body / form  | `upsert`   | `"upsert"` (insert/update) or `"replace"` (drop collection first) |
| `backfill_canonic` | query / body / form  | `true`     | Compute canonical SMILES on ingestion                              |
| `skip_invalid`     | query / body / form  | `false`    | When `true`, skip records that RDKit cannot parse instead of failing |
| `sdf_content`      | file upload / body   | —          | The SDF data                                                       |

> **Note:** `db_name` defaults to `test_db`, **not** `pepedit`. Always specify it explicitly.

### HTTPie

```bash
# Upload SDF file as multipart form — into a new database
http --form POST :5000/api/db/monomers/add \
  db_name==my_new_db \
  scope==public \
  write_mode==upsert \
  sdf_content@./monomers.sdf

# Replace mode (drops collection before inserting)
http --form POST :5000/api/db/monomers/add \
  db_name==my_new_db \
  scope==public \
  write_mode==replace \
  sdf_content@./monomers.sdf

# User-scoped monomers
http --form POST :5000/api/db/monomers/add \
  db_name==my_new_db \
  owner_id==user_123 \
  sdf_content@./monomers.sdf

# Skip invalid records (e.g. valence errors) and ingest the rest
http --form POST :5000/api/db/monomers/add \
  db_name==my_new_db \
  scope==public \
  skip_invalid==true \
  sdf_content@./monomers.sdf
```

### cURL

```bash
# Upload SDF file as multipart form
curl -X POST "http://localhost:5000/api/db/monomers/add?db_name=my_new_db&scope=public&write_mode=upsert" \
  -F "sdf_content=@./monomers.sdf"

# Raw body (text/plain)
curl -X POST "http://localhost:5000/api/db/monomers/add?db_name=my_new_db&scope=public" \
  -H "Content-Type: text/plain" \
  --data-binary @./monomers.sdf
```

### Response

The response includes the number of successfully added monomers and any skipped records:

```json
{
  "status": "success",
  "message": "Monomer(s) successfully added to the database.",
  "data": {
    "affected": 42,
    "skipped": [
      {
        "index": 5,
        "symbol": "0EO",
        "reason": "Explicit valence for atom # 1 C, 5, is greater than permitted"
      }
    ]
  }
}
```

- `affected` — number of monomers successfully ingested.
- `skipped` — list of records RDKit could not parse (empty when all records are valid). Each entry has `index` (0-based position in the SDF), `symbol`, and `reason`.

When `skip_invalid` is `false` (default) and any record fails to parse, the entire request returns a `400` error with details about the failed records.

---

## 2. Deleting Monomers by Symbol

### Endpoint

```
DELETE /api/db/monomers/delete
```

### Parameters

| Parameter  | Source              | Default   | Description                                    |
| ---------- | ------------------- | --------- | ---------------------------------------------- |
| `db_name`  | query / body        | `test_db` | Target MongoDB database name                   |
| `scope`    | query / body        | `public`  | `"public"` or `"user"`                         |
| `owner_id` | query / body        | —         | Required when deleting user-scoped monomers    |
| `symbols`  | query / body        | —         | **Required.** JSON array, CSV, or repeated key |

> If `PUBLIC_ADMIN_TOKEN` is configured and `scope=public`, the request must include the `X-Admin-Token` header.

### HTTPie

```bash
# Delete specific public monomers
http DELETE :5000/api/db/monomers/delete \
  db_name==my_new_db \
  scope==public \
  symbols:='["Ala", "Gly", "dLeu"]'

# Delete user-scoped monomers
http DELETE :5000/api/db/monomers/delete \
  db_name==my_new_db \
  owner_id==user_123 \
  symbols:='["CustomMon1", "CustomMon2"]'
```

### cURL

```bash
curl -X DELETE "http://localhost:5000/api/db/monomers/delete" \
  -H "Content-Type: application/json" \
  -d '{"db_name": "my_new_db", "scope": "public", "symbols": ["Ala", "Gly", "dLeu"]}'
```

---

## 3. Wiping an Entire Database

There is **no bulk "delete all" API endpoint** — the delete route requires explicit symbol names and prevents accidental full wipes.

To completely clean a database, use MongoDB directly:

### Drop the entire database

```bash
mongosh --eval 'db.getMongo().getDB("my_new_db").dropDatabase()'
```

### Drop only the monomers collections

```bash
# Public monomers
mongosh --eval 'db.getMongo().getDB("my_new_db").getCollection("public_monomers").drop()'

# User monomers
mongosh --eval 'db.getMongo().getDB("my_new_db").getCollection("user_monomers").drop()'
```

### From Python

```python
from pypeptdb.database.utils.db_connection import get_db

db = get_db(name="my_new_db")
db.client.drop_database("my_new_db")
```

---

## 4. Verifying the Injection

After injecting, list monomers from the new database:

```bash
# List all public monomers
http GET :5000/api/db/monomers db_name==my_new_db

# Count
http GET :5000/api/db/monomers db_name==my_new_db limit==0 | jq '.meta.total'

# Lookup a specific symbol
http GET :5000/api/db/monomers db_name==my_new_db symbol==Ala
```

---

## 5. Using the New Database for Conversions

All core endpoints (HELM↔BILN, depiction, etc.) also accept `db_name`:

```bash
# HELM to BILN using monomers from the new database
http POST :5000/api/core/conversions/helm-to-biln \
  sequence="PEPTIDE1{A.G.L}$$$$V2.0" \
  db_name=my_new_db

# 2D depiction
http POST :5000/api/core/depict-2d \
  sequence="A.G.L" \
  db_name=my_new_db
```
