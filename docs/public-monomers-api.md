# Public Monomers API

Session-free, read-only endpoints for programmatic access to the public monomers collection.

**Base URL:** `/api/db`

---

## Endpoints

| Method | Path | Description |
|--------|------|-------------|
| GET | `/monomers/public` | List public monomers |
| GET | `/monomers/public/<identifier>` | Get a single monomer by `_id` or `symbol` |

---

## Monomer document fields

Each monomer document contains the following fields, usable with `ifields`, `efields`, `filter`, and `sort_by`:

| Field | Type | Description | Example value |
|-------|------|-------------|---------------|
| `_id` | string | Document identifier (usually same as `symbol`) | `"A"` |
| `symbol` | string | Monomer symbol (short code) | `"A"` |
| `m_name` | string | Full monomer name | `"Alanine"` |
| `m_abbr` | string | Abbreviation (usually same as `symbol`) | `"A"` |
| `m_type` | string | Monomer type | `"aa"` or `"other"` or `"cap"` |
| `m_subtype` | string | Monomer subtype | `"natural"` or `"non-natural"` or `"cap"` |
| `m_Rgroups` | array | R-group labels | `["H", "OH", null, null]` |
| `m_RgroupIdx` | array | R-group atom indices | `[5, 6, null, null]` |
| `m_attachmentPointIdx` | array | Attachment point atom indices | `[2, 3, null, null]` |
| `natAnalog` | string | Natural analog symbol | `"A"` |
| `pdbName` | string | PDB residue name | `"ALA"` |
| `ID` | string | Optional external identifier | `""` |
| `sdf` | string | Full SDF/molfile text (large) | *(SDF block)* |
| `smiles` | string | SMILES with R-group placeholders | `"[1*]N[C@@H](C)C([2*])=O"` |
| `canonic_smiles` | string | Canonical SMILES (no R-groups) | `"C[C@H](N)C(=O)O"` |
| `image_binary` | binary | 2D depiction image (excluded by default) | *(base64 when included)* |
| `created_at` | datetime | Creation timestamp | `"2026-02-19T08:12:39.927Z"` |
| `updated_at` | datetime | Last update timestamp | `"2026-02-19T08:12:39.999Z"` |

> **Tip:** The `sdf` and `image_binary` fields are large. Use `efields=sdf` or `ifields=symbol,m_name,smiles` to keep responses lightweight.

### Filterable values

The `filter` parameter uses the syntax `filter=field:value` and performs exact matching on any document field. Common useful filters:

| Filter | Meaning |
|--------|---------|
| `filter=m_type:aa` | Only amino acids |
| `filter=m_subtype:natural` | Only natural monomers |
| `filter=m_subtype:cap` | Only capping groups |
| `filter=natAnalog:A` | Monomers with natural analog Alanine |
| `filter=pdbName:ALA` | Monomers with PDB name ALA |

### Sortable fields

Any document field can be used with `sort_by`. Common choices:

- `sort_by=symbol` — alphabetical by symbol
- `sort_by=m_name` — alphabetical by name
- `sort_by=m_type` — group by type
- `sort_by=created_at` — chronological order

---

## 1. List public monomers

```
GET /api/db/monomers/public
```

### Query parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `ifields` | string | — | Comma-separated fields to **include** in the response |
| `efields` | string | — | Comma-separated fields to **exclude** from the response |
| `filter` | string | — | Field filter as `field:value` (repeatable) |
| `sort_by` | string | — | Field name to sort by |
| `order` | string | `asc` | Sort direction: `asc` or `desc` |
| `limit` | int | `0` (all) | Maximum number of results |
| `offset` | int | `0` | Number of results to skip (pagination) |
| `include_images` | bool | `false` | Include base64-encoded `image_binary` |
| `db_name` | string | `pepedit` | Target MongoDB database |

> **Note:** `ifields` and `efields` are mutually exclusive — you cannot use both in the same request.

### Response

```json
{
  "status": "success",
  "data": [
    {
      "_id": "A",
      "symbol": "A",
      "m_name": "Alanine",
      "m_abbr": "A",
      "m_type": "aa",
      "m_subtype": "natural",
      "smiles": "[1*]N[C@@H](C)C([2*])=O",
      "canonic_smiles": "C[C@H](N)C(=O)O",
      "natAnalog": "A",
      "pdbName": "ALA",
      "created_at": "2026-02-19T08:12:39.927Z"
    },
    ...
  ],
  "meta": {
    "count": 5,
    "limit": 20,
    "offset": 0,
    "timestamp": "2026-03-17T12:00:00.000000Z"
  }
}
```

### Examples

#### curl

```bash
# All public monomers
curl 'http://localhost:5000/api/db/monomers/public'

# Select specific fields, limit to 5
curl 'http://localhost:5000/api/db/monomers/public?ifields=symbol,m_name,smiles,canonic_smiles&limit=5'

# Only natural amino acids
curl 'http://localhost:5000/api/db/monomers/public?filter=m_type:aa&filter=m_subtype:natural'

# Only capping groups, sorted by name
curl 'http://localhost:5000/api/db/monomers/public?filter=m_subtype:cap&sort_by=m_name&order=asc&limit=10'

# Lightweight listing: just symbols and names, exclude SDF
curl 'http://localhost:5000/api/db/monomers/public?efields=sdf,image_binary'

# Paginate: page 3, 20 items per page
curl 'http://localhost:5000/api/db/monomers/public?limit=20&offset=40'

# Filter by PDB name
curl 'http://localhost:5000/api/db/monomers/public?filter=pdbName:ALA&ifields=symbol,m_name,pdbName'

# Filter by natural analog
curl 'http://localhost:5000/api/db/monomers/public?filter=natAnalog:G&ifields=symbol,m_name,natAnalog'

# Include base64 images
curl 'http://localhost:5000/api/db/monomers/public?include_images=true&limit=3'
```

#### HTTPie

```bash
# All monomers
http GET :5000/api/db/monomers/public

# Select fields
http GET :5000/api/db/monomers/public ifields==symbol,m_name,smiles limit==5

# Filter by type and subtype
http GET :5000/api/db/monomers/public filter==m_type:aa filter==m_subtype:natural

# Capping groups sorted by name
http GET :5000/api/db/monomers/public filter==m_subtype:cap sort_by==m_name order==asc limit==10

# Exclude heavy fields
http GET :5000/api/db/monomers/public efields==sdf,image_binary

# Filter by PDB name
http GET :5000/api/db/monomers/public filter==pdbName:ALA ifields==symbol,m_name,pdbName
```

#### Python

```python
import requests

BASE = "http://localhost:5000/api/db"

# All monomers (no limit)
resp = requests.get(f"{BASE}/monomers/public", params={"limit": 0})
monomers = resp.json()["data"]

# Select specific fields
resp = requests.get(f"{BASE}/monomers/public", params={
    "ifields": "symbol,m_name,smiles,m_type,m_subtype",
    "limit": 50,
})
for m in resp.json()["data"]:
    print(m["symbol"], m["m_type"], m.get("smiles"))

# Filter by type
resp = requests.get(f"{BASE}/monomers/public", params={
    "filter": "m_type:aa",
    "ifields": "symbol,m_name,m_subtype,natAnalog",
})

# Filter + sort + paginate
resp = requests.get(f"{BASE}/monomers/public", params={
    "filter": "m_subtype:cap",
    "sort_by": "m_name",
    "order": "asc",
    "limit": 20,
    "offset": 0,
})

# Lightweight: just SMILES for all monomers
resp = requests.get(f"{BASE}/monomers/public", params={
    "ifields": "symbol,smiles,canonic_smiles",
    "limit": 0,
})
smiles_map = {m["symbol"]: m["canonic_smiles"] for m in resp.json()["data"]}

# Numeric property range
resp = requests.get(f"{BASE}/monomers/public", params={
    "ifields": "symbol,m_name,smiles",
})
```

---

## 2. Get a single public monomer

```
GET /api/db/monomers/public/<identifier>
```

`<identifier>` is matched against both the `_id` and `symbol` fields. Returns **404** if no match is found.

### Query parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `ifields` | string | — | Comma-separated fields to include |
| `efields` | string | — | Comma-separated fields to exclude |
| `db_name` | string | `pepedit` | Target MongoDB database |

### Response (200)

```json
{
  "status": "success",
  "data": {
    "_id": "A",
    "symbol": "A",
    "m_name": "Alanine",
    "m_abbr": "A",
    "m_type": "aa",
    "m_subtype": "natural",
    "m_Rgroups": ["H", "OH", null, null],
    "m_RgroupIdx": [5, 6, null, null],
    "m_attachmentPointIdx": [2, 3, null, null],
    "natAnalog": "A",
    "pdbName": "ALA",
    "ID": "",
    "sdf": "...SDF block...",
    "smiles": "[1*]N[C@@H](C)C([2*])=O",
    "canonic_smiles": "C[C@H](N)C(=O)O",
    "created_at": "2026-02-19T08:12:39.927Z",
    "updated_at": "2026-02-19T08:12:39.999Z"
  },
  "meta": {
    "timestamp": "2026-03-17T12:00:00.000000Z"
  }
}
```

### Response (404)

```json
{
  "status": "error",
  "message": "Monomer 'Xyz' not found in public collection.",
  "meta": {
    "timestamp": "2026-03-17T12:00:00.000000Z",
    "error_code": 404
  }
}
```

### Examples

#### curl

```bash
# Full document (all fields)
curl 'http://localhost:5000/api/db/monomers/public/A'

# By PDB-style name (matched against _id and symbol)
curl 'http://localhost:5000/api/db/monomers/public/Ala'

# Only key fields
curl 'http://localhost:5000/api/db/monomers/public/A?ifields=symbol,m_name,smiles,canonic_smiles,m_type,m_subtype'

# Everything except the SDF block
curl 'http://localhost:5000/api/db/monomers/public/A?efields=sdf'

# Just the SMILES
curl 'http://localhost:5000/api/db/monomers/public/A?ifields=symbol,smiles,canonic_smiles'
```

#### HTTPie

```bash
http GET :5000/api/db/monomers/public/A

http GET :5000/api/db/monomers/public/A ifields==symbol,m_name,smiles,m_type

http GET :5000/api/db/monomers/public/A efields==sdf
```

#### Python

```python
import requests

BASE = "http://localhost:5000/api/db"

# Fetch a single monomer
resp = requests.get(f"{BASE}/monomers/public/A")
if resp.status_code == 200:
    monomer = resp.json()["data"]
    print(monomer["symbol"], monomer["m_name"], monomer.get("canonic_smiles"))
elif resp.status_code == 404:
    print("Not found")

# With field projection
resp = requests.get(f"{BASE}/monomers/public/A", params={
    "ifields": "symbol,m_name,smiles,m_type,m_subtype,natAnalog,pdbName",
})
monomer = resp.json()["data"]

# Batch lookup for a list of symbols
symbols = ["A", "G", "P", "V", "Aib"]
for sym in symbols:
    r = requests.get(f"{BASE}/monomers/public/{sym}", params={
        "ifields": "symbol,m_name,smiles,canonic_smiles",
    })
    if r.ok:
        print(r.json()["data"])
    else:
        print(f"{sym}: not found")

# Get the SDF block for a monomer
resp = requests.get(f"{BASE}/monomers/public/A", params={"ifields": "symbol,sdf"})
if resp.ok:
    sdf_text = resp.json()["data"]["sdf"]
```

---

## Error responses

All error responses follow the same shape:

```json
{
  "status": "error",
  "message": "Description of the error.",
  "meta": {
    "timestamp": "...",
    "error_code": 400
  }
}
```

| Code | Cause |
|------|-------|
| 400 | Invalid query parameter values (e.g. mixing `ifields` and `efields`) |
| 404 | Monomer not found (single-monomer endpoint only) |
| 500 | Database error or unexpected server error |
