from datetime import datetime, timedelta
from pathlib import Path
import io
import uuid
import warnings as py_warnings
from datetime import timezone
from typing import List, Dict, Tuple, Optional
import requests
from Bio.PDB import PDBParser
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from Bio.PDB.PDBIO import PDBIO
from Bio.PDB.Polypeptide import protein_letters_3to1

from app.config import Config
from pypeptdb.database.utils.db_connection import get_db

from pypeptdb.log import get_logger
logger = get_logger(__name__)


_KNOWN_PDB_RECORDS: set[str] = {
    "HEADER",
    "TITLE",
    "COMPND",
    "SOURCE",
    "KEYWDS",
    "EXPDTA",
    "AUTHOR",
    "REVDAT",
    "JRNL",
    "REMARK",
    "DBREF",
    "SEQRES",
    "HELIX",
    "SHEET",
    "TURN",
    "SSBOND",
    "LINK",
    "CISPEP",
    "CRYST1",
    "ORIGX1",
    "ORIGX2",
    "ORIGX3",
    "SCALE1",
    "SCALE2",
    "SCALE3",
    "MODEL",
    "ATOM",
    "HETATM",
    "ANISOU",
    "TER",
    "ENDMDL",
    "CONECT",
    "MASTER",
    "END",
}


_BACKBONE_ATOMS: set[str] = {"N", "CA", "C", "O", "OXT"}


def _filter_pdb_backbone_only(pdb_text: str) -> Tuple[str, List[str]]:
    """Filter a PDB down to backbone atoms only.

    Keeps:
    - ATOM lines whose atom name is in _BACKBONE_ATOMS
    - MODEL/ENDMDL, TER, and header-ish records (REMARK, HEADER, etc.)

    Drops:
    - HETATM, CONECT, ANISOU (to avoid dangling connectivity/anisotropic records)

    Returns (filtered_text, warnings)
    """
    warnings: List[str] = []
    if not isinstance(pdb_text, str) or not pdb_text.strip():
        return pdb_text, ["Cannot filter empty PDB content."]

    kept_lines: List[str] = []
    total_atom = 0
    kept_atom = 0

    for line in pdb_text.splitlines():
        if not line:
            continue
        record = (line[:6].strip().upper() if len(line) >= 6 else "").strip()

        if record == "ATOM":
            total_atom += 1
            atom_name = (line[12:16].strip() if len(line) >= 16 else "")
            if atom_name in _BACKBONE_ATOMS:
                kept_lines.append(line)
                kept_atom += 1
            continue

        if record in {"HETATM", "CONECT", "ANISOU"}:
            continue

        # Preserve other records as-is.
        kept_lines.append(line)

    if total_atom == 0:
        # Let the main validator raise the canonical error.
        warnings.append("Backbone-only filtering skipped: no ATOM records found.")
        return pdb_text, warnings

    if kept_atom == 0:
        return "", [
            "Backbone-only filtering removed all atoms (no N/CA/C/O/OXT atoms found)."
        ]

    if kept_atom < total_atom:
        warnings.append(
            f"Backbone-only filtering kept {kept_atom}/{total_atom} ATOM records."
        )

    filtered = "\n".join(kept_lines).rstrip() + "\n"
    if not filtered.strip().splitlines() or filtered.strip().splitlines()[-1].strip().upper() != "END":
        filtered = filtered.rstrip() + "\nEND\n"

    return filtered, warnings


def _rdkit_validate_pdb_instantiation(
    pdb_block: str,
    *,
    remove_hs: bool,
    sanitize: bool,
) -> Optional[str]:
    """Try to instantiate an RDKit molecule from a PDB block.

    Returns an optional warning string. Raises ValueError for parse/instantiation failures.
    """
    try:
        from rdkit import Chem  # type: ignore
    except Exception:
        return "RDKit is not available; skipping RDKit PDB instantiation validation."

    try:
        mol = Chem.MolFromPDBBlock(
            pdb_block,
            removeHs=bool(remove_hs),
            sanitize=bool(sanitize),
            proximityBonding=True,
        )
    except Exception as exc:
        raise ValueError(
            "PDB passed text/Biopython validation but RDKit failed to parse it "
            f"(MolFromPDBBlock error: {exc}). This suggests the PDB structure/format may be problematic."
        ) from exc

    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError(
            "PDB passed text/Biopython validation but failed RDKit instantiation "
            "(MolFromPDBBlock returned empty molecule). This suggests something may be wrong with the PDB structure."
        )

    return None


def _validate_pdb_text(pdb_text: str) -> Tuple[List[str], List[str]]:
    """Validate PDB format (common standards) and produce warnings.

    Returns: (warnings, errors)
    - errors: should be treated as fatal (400)
    - warnings: non-fatal issues the client should know about

    Notes:
    - This is intentionally stricter than Bio.PDB's parser in order to catch
      common formatting problems early.
    - We do not accept mmCIF content here.
    """
    warnings: List[str] = []
    errors: List[str] = []

    if not isinstance(pdb_text, str) or not pdb_text.strip():
        return warnings, ["Empty PDB content."]

    # Reject mmCIF early
    if "_atom_site." in pdb_text or pdb_text.lstrip().startswith("data_"):
        return warnings, ["Input appears to be mmCIF, not PDB. Please upload a .pdb formatted file."]

    lines = pdb_text.splitlines()
    atom_like_count = 0
    has_end = False

    for idx, line in enumerate(lines, start=1):
        if not line:
            continue

        record = (line[:6].strip().upper() if len(line) >= 6 else "").strip()
        if record == "END":
            has_end = True

        if record and record not in _KNOWN_PDB_RECORDS:
            # Many files have extra records; warn rather than error.
            warnings.append(f"Line {idx}: unknown record type '{record}'.")

        if record in {"ATOM", "HETATM"}:
            atom_like_count += 1

            # Require coordinates columns (x,y,z) to exist.
            if len(line) < 54:
                errors.append(f"Line {idx}: {record} line is too short for coordinates (expected >= 54 chars).")
                continue

            # Validate chain ID and residue sequence fields.
            chain_id = line[21:22]
            if len(chain_id) != 1:
                errors.append(f"Line {idx}: invalid chain ID column.")

            resseq_raw = line[22:26].strip()
            if not resseq_raw:
                errors.append(f"Line {idx}: missing residue sequence number (resSeq).")
            else:
                try:
                    int(resseq_raw)
                except ValueError:
                    errors.append(f"Line {idx}: invalid residue sequence number '{resseq_raw}'.")

            # Validate coordinates are parseable floats.
            for label, sl in ("x", line[30:38]), ("y", line[38:46]), ("z", line[46:54]):
                try:
                    float(sl.strip())
                except ValueError:
                    errors.append(f"Line {idx}: invalid {label} coordinate '{sl.strip()}'.")

    if atom_like_count == 0:
        errors.append("No ATOM/HETATM records found; not a valid PDB structure.")

    if not has_end:
        warnings.append("PDB does not contain an END record.")

    return warnings, errors


def _collect_biopython_strict_warnings(pdb_text: str) -> List[str]:
    """Run a strict Biopython parse (PERMISSIVE=False) and collect warnings.

    This is non-fatal: if strict parsing fails, we return a warning rather than
    blocking the request (since we still parse chains with the permissive parser).
    """
    if not isinstance(pdb_text, str) or not pdb_text.strip():
        return []

    caught: List[str] = []
    with py_warnings.catch_warnings(record=True) as records:
        py_warnings.simplefilter("always", category=PDBConstructionWarning)
        try:
            strict_parser = PDBParser(QUIET=False, PERMISSIVE=False)
            strict_parser.get_structure("strict", io.StringIO(pdb_text))
        except Exception as exc:
            caught.append(f"Biopython strict parse failed: {exc}")

        for w in records:
            # Some Biopython warnings come through without the PDBConstructionWarning
            # category filter; keep anything we captured here.
            msg = str(getattr(w, "message", w))
            if msg:
                caught.append(f"Biopython: {msg}")

    # De-duplicate while preserving order
    out: List[str] = []
    seen = set()
    for item in caught:
        key = item.strip()
        if not key or key in seen:
            continue
        seen.add(key)
        out.append(item)
    return out


def _standardize_pdb_text_with_biopython(pdb_text: str) -> Tuple[str, List[str]]:
    """Rewrite PDB text using Biopython to standardize formatting.

    - Adds a REMARK line to explicitly mark pypept-api standardization
    - Ensures an END record exists

    Returns: (standardized_text, warnings)
    """
    warnings: List[str] = []

    if not isinstance(pdb_text, str) or not pdb_text.strip():
        return pdb_text, ["Cannot standardize empty PDB content."]

    # Parse permissively to maximize chance of round-trip.
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("std", io.StringIO(pdb_text))
    except Exception as exc:
        return pdb_text, [f"Standardization skipped (Biopython parse failed): {exc}"]

    try:
        buf = io.StringIO()
        io_writer = PDBIO()
        io_writer.set_structure(structure)
        io_writer.save(buf)
        rewritten = buf.getvalue()
    except Exception as exc:
        return pdb_text, [f"Standardization skipped (Biopython write failed): {exc}"]

    # Prepend REMARK describing standardization.
    # Keep it short and PDB-ish (REMARK columns are flexible).
    ts = datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")
    remark = f"REMARK   1 Standardized by pypept-api (Bio.PDB.PDBIO) at {ts}"
    if rewritten and not rewritten.startswith("REMARK"):
        rewritten = remark + "\n" + rewritten
    else:
        rewritten = remark + "\n" + (rewritten or "")

    # Ensure END exists (some writers include it; make sure anyway).
    stripped_lines = [ln.rstrip("\r") for ln in rewritten.splitlines() if ln.strip()]
    if not stripped_lines or stripped_lines[-1].strip().upper() != "END":
        rewritten = rewritten.rstrip() + "\nEND\n"

    # Light sanity checks
    if "TER" not in rewritten:
        warnings.append("Standardized PDB contains no TER records.")

    return rewritten, warnings


def allocate_template_path() -> tuple[str, Path]:
    template_id = str(uuid.uuid4())
    path = Config.SCAFFOLD_FOLDER / f"{template_id}.pdb"
    return template_id, path

def _load_pdb_text(file_storage, pdb_id: str | None) -> str:
    if file_storage:
        raw = file_storage.read()
        return raw.decode("utf-8", errors="ignore")
    if pdb_id:
        pdb_id = pdb_id.strip().upper()
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        resp = requests.get(url, timeout=15)
        resp.raise_for_status()
        return resp.text
    raise ValueError("No file or pdb_id provided.")

def _chains_from_pdb(text: str) -> List[Dict]:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("uploaded", io.StringIO(text))
    model = next(structure.get_models())
    chains_out: List[Dict] = []
    for chain in model:
        residues = []
        seq_chars = []
        for res in chain:
            if res.id[0].strip():  # skip HETATM/solvent
                continue
            resseq, icode = res.id[1], res.id[2].strip()
            name3 = res.resname.strip().upper()
            try:
                res_letter = protein_letters_3to1[name3]                
            except KeyError:
                res_letter = "X"
            seq_chars.append(res_letter)
            residues.append({"resid": int(resseq), "resn": res_letter, "resname": name3})

        chains_out.append(
            {
                "id": chain.id.strip() or "_",
                "length": len(seq_chars),
                "sequence": "".join(seq_chars),
                "residues": residues,
            }
        )
    return chains_out

def handle_template_upload(
    pdb_text: str,
    chains: List[Dict],
    source: dict,
    *,
    warnings: Optional[List[str]] = None,
) -> dict:
    try:
        db = get_db(silent=True)
        templates_col = db.scaffolds

        template_id, pdb_path = allocate_template_path()
        pdb_path.parent.mkdir(parents=True, exist_ok=True)
        pdb_path.write_text(pdb_text)

        ttl_days = Config.SCAFFOLD_TEMPLATES_TTL_DAYS
        doc = {
            "_id": template_id,
            "source": source,
            "pdb_path": str(pdb_path),
            "chains": chains,
            "warnings": list(warnings or []),
            "created_at": datetime.now(),
            "expires_at": datetime.now() + timedelta(days=ttl_days)
        }
        templates_col.insert_one(doc)
        return doc
    except Exception as e:
        raise RuntimeError("Database connection error.") from e

def parse_pdb_file(
    file_storage=None,
    pdb_id: str = None,
    *,
    standardize: bool = True,
    backbone_only: bool = False,
    remove_hs: bool = True,
    sanitize: bool = True,
    rdkit_validate: bool = True,
) -> Dict:
    pdb_text = _load_pdb_text(file_storage, pdb_id)
    logger.debug(f"Loaded PDB text ({len(pdb_text)} chars) for pdb_id={pdb_id or 'uploaded_file'}")

    warnings, errors = _validate_pdb_text(pdb_text)
    if errors:
        raise ValueError("Invalid PDB format: " + "; ".join(errors))

    biopython_warnings = _collect_biopython_strict_warnings(pdb_text)
    if biopython_warnings:
        warnings = list(warnings) + biopython_warnings

    did_standardize = False
    if standardize:
        standardized_text, std_warnings = _standardize_pdb_text_with_biopython(pdb_text)
        if std_warnings:
            warnings = list(warnings) + std_warnings

        # If standardization produces something invalid per our validator, fall back.
        _w2, e2 = _validate_pdb_text(standardized_text)
        if e2:
            warnings = list(warnings) + [
                "Standardization output failed validation; falling back to original input.",
                "Standardization errors: " + "; ".join(e2),
            ]
        else:
            pdb_text = standardized_text
            did_standardize = True


    if backbone_only:
        backbone_text, bb_warnings = _filter_pdb_backbone_only(pdb_text)
        if bb_warnings:
            warnings = list(warnings) + list(bb_warnings)

        # If filtering produced empty output, fail early with a clear message.
        if not isinstance(backbone_text, str) or not backbone_text.strip():
            raise ValueError(
                "Backbone-only parsing produced empty PDB (no backbone atoms found)."
            )

        # Ensure the filtered text still passes our validator.
        _w3, e3 = _validate_pdb_text(backbone_text)
        if e3:
            raise ValueError(
                "Backbone-only PDB failed validation: " + "; ".join(e3)
            )

        pdb_text = backbone_text

    if rdkit_validate:
        rdkit_warning = _rdkit_validate_pdb_instantiation(
            pdb_text, remove_hs=remove_hs, sanitize=sanitize
        )
        if rdkit_warning:
            warnings = list(warnings) + [rdkit_warning]

    chains = _chains_from_pdb(text=pdb_text)

    source = {
        "type": "upload" if file_storage else "pdb_id" if pdb_id else "unknown",
        "pdb_id": pdb_id.strip().upper() if pdb_id else file_storage.filename if file_storage else None,
    }

    source = {
        **source,
        "standardize_requested": bool(standardize),
        "standardized": bool(did_standardize),
        "backbone_only_requested": bool(backbone_only),
        "backbone_only": bool(backbone_only),
        "rdkit_validate_requested": bool(rdkit_validate),
    }
    if did_standardize:
        source = {**source, "standardizer": "biopython_pdbio"}

    template_doc = handle_template_upload(pdb_text=pdb_text, chains=chains, source=source, warnings=warnings)
    return template_doc

def get_template_by_id(template_id: str, properties: Optional[dict] = None) -> tuple[str, dict]:
    db = get_db(silent=True)
    templates_col = db.scaffolds
    properties = properties or {}
    doc = templates_col.find_one({"_id": template_id}, properties)
    if not doc:
        raise ValueError("Unknown template_id")
    pdb_text = Path(doc["pdb_path"]).read_text()
    return pdb_text, doc

def delete_expired_templates() -> int:
    """Permanently delete templates whose expires_at has passed.

    This includes both:
    - Naturally expired templates (TTL elapsed)
    - Soft-deleted templates whose grace period has elapsed

    For each expired template, the associated PDB file is also removed.

    Returns the number of deleted templates.
    """
    db = get_db(silent=True)
    templates_col = db.scaffolds
    now = datetime.now()

    # Find expired templates (cursor is consumed once, so collect first)
    expired_docs = list(templates_col.find({"expires_at": {"$lt": now}}))

    if not expired_docs:
        logger.debug("No expired templates to delete.")
        return 0

    # Delete associated PDB files
    files_deleted = 0
    for doc in expired_docs:
        pdb_path = Path(doc.get("pdb_path", ""))
        if pdb_path.exists():
            try:
                pdb_path.unlink()
                files_deleted += 1
            except OSError as exc:
                logger.warning(f"Failed to delete PDB file {pdb_path}: {exc}")

    # Delete from database
    result = templates_col.delete_many({"expires_at": {"$lt": now}})
    deleted_count = result.deleted_count

    logger.info(
        f"Cleaned up {deleted_count} expired templates "
        f"({files_deleted} PDB files removed)."
    )
    return deleted_count

def delete_template_by_id(template_id: str) -> bool:
    """Soft-delete a template by ID.

    Instead of immediately removing the template and its PDB file,
    we mark it as deleted and extend expires_at by a grace period.
    This allows jobs referencing this template to still restore it
    during the grace period.

    The template (and file) will be permanently removed when
    delete_expired_templates() runs after expires_at passes.
    """
    db = get_db(silent=True)
    templates_col = db.scaffolds
    doc = templates_col.find_one({"_id": template_id})
    if not doc:
        return False

    # Already soft-deleted? Just return True.
    if doc.get("deleted_at"):
        logger.info(f"Template {template_id} already soft-deleted.")
        return True

    grace_days = Config.SCAFFOLD_DELETED_GRACE_DAYS
    now = datetime.now()
    new_expires_at = now + timedelta(days=grace_days)

    result = templates_col.update_one(
        {"_id": template_id},
        {
            "$set": {
                "deleted_at": now,
                "expires_at": new_expires_at,
            }
        }
    )
    if result.modified_count == 1:
        logger.info(
            f"Soft-deleted template {template_id}; "
            f"will expire at {new_expires_at.isoformat()}"
        )
    return result.modified_count == 1 or result.matched_count == 1

