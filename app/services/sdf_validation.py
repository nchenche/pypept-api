"""Monomer SDF validation utilities.

Provides:
- ``validate_sdf_record`` – static format + tag checks for a **single** SDF record.
- ``validate_sdf``        – auto-detect 1..N records, return per-record results + summary.
- ``functional_check_monomer_sdf``       – single-record functional check (temp DB).
- ``functional_check_monomer_sdf_batch`` – optimised batch: ingest once, check each symbol.
"""
from __future__ import annotations

import logging
import re
import uuid
from io import BytesIO
from typing import Any

from rdkit import Chem

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

#: Tags that every monomer SDF record MUST contain (strict mode).
REQUIRED_MONOMER_TAGS: list[str] = [
    "m_name",
    "symbol",
    "m_abbr",
    "m_type",
    "m_subtype",
    "m_Rgroups",
    "m_RgroupIdx",
    "m_attachmentPointIdx",
    "natAnalog",
    "pdbName",
]

#: Tags whose values are expected to be 4-token comma-separated lists.
LIST_TAGS_4: list[str] = [
    "m_Rgroups",
    "m_RgroupIdx",
    "m_attachmentPointIdx",
]

#: Regex for a well-formed SD tag header line (permissive on internal whitespace).
#  Allows optional trailing content after the closing ``>`` such as the
#  record-number annotation ``(N)`` that RDKit / some editors insert.
_TAG_HEADER_RE = re.compile(r"^>\s+<([^>]+)>\s*(?:\(.*\))?\s*$")

#: Regex that matches lines that *look* like they want to be tag headers but are
#  malformed (e.g. missing closing ``>``).
_TAG_HEADER_LIKE_RE = re.compile(r"^>\s+<")


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _parse_sd_tags(lines: list[str]) -> tuple[dict[str, str], list[dict]]:
    """Extract SD tags from the lines *after* ``M  END``.

    Returns
    -------
    tags : dict[str, str]
        Mapping of tag name → value (first non-blank line after the header).
    errors : list[dict]
        Format/parse errors detected while scanning tag headers.
    """
    tags: dict[str, str] = {}
    errors: list[dict] = []
    i = 0
    while i < len(lines):
        line = lines[i]

        # Detect tag header (or malformed attempt)
        if _TAG_HEADER_LIKE_RE.match(line):
            m = _TAG_HEADER_RE.match(line)
            if m:
                tag_name = m.group(1).strip()
                # Value is the next non-blank line
                value_lines: list[str] = []
                i += 1
                while i < len(lines) and lines[i].strip() != "":
                    value_lines.append(lines[i].strip())
                    i += 1
                tags[tag_name] = "\n".join(value_lines)
            else:
                errors.append({
                    "code": "invalid_tag_header",
                    "message": f"Malformed SD tag header (missing closing '>'?): {line.rstrip()}",
                    "line": line.rstrip(),
                })
                i += 1
        else:
            i += 1

    return tags, errors


def _check_list_tag(tag_name: str, value: str, expected_tokens: int = 4) -> list[dict]:
    """Validate a comma-separated list tag has the correct number of tokens."""
    errors: list[dict] = []
    tokens = [t.strip() for t in value.split(",")]
    if len(tokens) != expected_tokens:
        errors.append({
            "code": "invalid_list_tag_length",
            "message": (
                f"Tag <{tag_name}> should have {expected_tokens} comma-separated "
                f"tokens but has {len(tokens)}: '{value}'"
            ),
            "tag": tag_name,
        })
    return errors


def _check_index_tokens(tag_name: str, value: str) -> list[dict]:
    """Validate that tokens in index list tags are either ``None`` or integers >= 0."""
    errors: list[dict] = []
    tokens = [t.strip() for t in value.split(",")]
    for ti, tok in enumerate(tokens):
        if tok in ("None", ""):
            continue
        try:
            idx = int(tok)
            if idx < 0:
                errors.append({
                    "code": "negative_index",
                    "message": f"Tag <{tag_name}> token {ti} is negative: {tok}",
                    "tag": tag_name,
                })
        except ValueError:
            errors.append({
                "code": "non_integer_index",
                "message": f"Tag <{tag_name}> token {ti} is not an integer or 'None': '{tok}'",
                "tag": tag_name,
            })
    return errors


def _cross_check_rgroup_indices(
    mol: Chem.Mol,
    rgroup_idx_str: str,
    attachment_idx_str: str,
) -> list[dict]:
    """Cross-check R-group / attachment indices against the parsed molecule."""
    warnings: list[dict] = []
    if mol is None:
        return warnings

    num_atoms = mol.GetNumAtoms()
    rg_tokens = [t.strip() for t in rgroup_idx_str.split(",")]
    at_tokens = [t.strip() for t in attachment_idx_str.split(",")]

    for i, (rg, at) in enumerate(zip(rg_tokens, at_tokens)):
        if rg in ("None", ""):
            continue
        try:
            rg_idx = int(rg)
        except ValueError:
            continue  # already reported by _check_index_tokens

        # Check dummy atom index is in range
        if rg_idx >= num_atoms:
            warnings.append({
                "code": "rgroup_idx_out_of_range",
                "message": f"m_RgroupIdx position {i}: atom index {rg_idx} >= atom count {num_atoms}",
                "tag": "m_RgroupIdx",
            })
            continue

        # Check atom at rg_idx is a dummy / R atom (atomic num 0)
        atom = mol.GetAtomWithIdx(rg_idx)
        if atom.GetAtomicNum() != 0:
            warnings.append({
                "code": "rgroup_idx_not_dummy",
                "message": (
                    f"m_RgroupIdx position {i}: atom {rg_idx} has atomic number "
                    f"{atom.GetAtomicNum()} (expected 0 / dummy)"
                ),
                "tag": "m_RgroupIdx",
            })

        # Check attachment index
        if at in ("None", ""):
            continue
        try:
            at_idx = int(at)
        except ValueError:
            continue

        if at_idx >= num_atoms:
            warnings.append({
                "code": "attachment_idx_out_of_range",
                "message": f"m_attachmentPointIdx position {i}: atom index {at_idx} >= atom count {num_atoms}",
                "tag": "m_attachmentPointIdx",
            })
            continue

        # Check neighbor relationship
        neighbor_idxs = [n.GetIdx() for n in atom.GetNeighbors()]
        if at_idx not in neighbor_idxs:
            warnings.append({
                "code": "attachment_not_neighbor",
                "message": (
                    f"m_attachmentPointIdx position {i}: atom {at_idx} is not a "
                    f"neighbor of dummy atom {rg_idx} (neighbors: {neighbor_idxs})"
                ),
                "tag": "m_attachmentPointIdx",
            })

    return warnings


def _has_amino_acid_backbone(mol: Chem.Mol | None) -> bool:
    """Return True iff the molecule looks like an amino-acid backbone.

    Mirrors the SMARTS used by pypeptdb's ``_find_backbone_indices``.
    """
    if mol is None:
        return False
    patt = Chem.MolFromSmarts("[N]-[C]-[C](=[O])")
    if patt is None:
        return False
    return bool(mol.GetSubstructMatch(patt))


# ---------------------------------------------------------------------------
# Public API – static validation
# ---------------------------------------------------------------------------

def validate_sdf_record(record_text: str, *, strict: bool = True) -> dict[str, Any]:
    """Validate a **single** SDF record (the text between two ``$$$$`` delimiters).

    This is the core per-record validation logic.  Callers should split the
    payload into records themselves (see ``validate_sdf``).

    Parameters
    ----------
    record_text : str
        Raw text of one SDF record (**without** the trailing ``$$$$``).
    strict : bool
        When *True* (default), enforce required monomer tags + R-group checks.

    Returns
    -------
    dict with keys ``valid``, ``errors``, ``warnings``, ``parsed_tags``.
    """
    errors: list[dict] = []
    warnings_list: list[dict] = []
    parsed_tags: dict[str, str] | None = None
    mol: Chem.Mol | None = None

    if not record_text or not isinstance(record_text, str) or not record_text.strip():
        errors.append({"code": "empty_sdf", "message": "SDF record is empty."})
        return {"valid": False, "errors": errors, "warnings": warnings_list, "parsed_tags": None}

    all_lines = record_text.splitlines()

    # ---- 1. M  END presence ----
    m_end_idx: int | None = None
    for i, line in enumerate(all_lines):
        if line.strip() == "M  END":
            m_end_idx = i
            break

    if m_end_idx is None:
        errors.append({"code": "missing_m_end", "message": "Molblock is missing 'M  END' line."})
    else:
        # ---- 2. Parse molblock with RDKit ----
        molblock_lines = all_lines[: m_end_idx + 1]
        molblock_text = "\n".join(molblock_lines)
        try:
            mol = Chem.MolFromMolBlock(molblock_text, sanitize=False, removeHs=False)
            if mol is None:
                errors.append({"code": "rdkit_parse_failed", "message": "RDKit could not parse the molblock."})
            else:
                try:
                    Chem.SanitizeMol(mol)
                except Exception as e:
                    warnings_list.append({
                        "code": "rdkit_sanitize_warning",
                        "message": f"RDKit sanitization issue (may still be usable): {e}",
                    })
        except Exception as e:
            errors.append({"code": "rdkit_parse_failed", "message": f"RDKit molblock parse error: {e}"})

    # ---- 3. SD tag extraction + header validation ----
    tag_start = (m_end_idx + 1) if m_end_idx is not None else 0
    tag_lines = all_lines[tag_start:]
    parsed_tags, tag_errors = _parse_sd_tags(tag_lines)
    errors.extend(tag_errors)

    # ---- 4. Required tags (strict mode) ----
    if strict:
        for tag in REQUIRED_MONOMER_TAGS:
            if tag not in parsed_tags:
                errors.append({
                    "code": "missing_required_tag",
                    "message": f"Required SD tag <{tag}> is missing.",
                    "tag": tag,
                })
            elif not parsed_tags[tag].strip():
                warnings_list.append({
                    "code": "empty_required_tag",
                    "message": f"SD tag <{tag}> is present but empty.",
                    "tag": tag,
                })

    # ---- 5. List tag format ----
    if strict:
        for tag in LIST_TAGS_4:
            if tag in parsed_tags:
                errors.extend(_check_list_tag(tag, parsed_tags[tag], expected_tokens=4))
                if tag in ("m_RgroupIdx", "m_attachmentPointIdx"):
                    errors.extend(_check_index_tokens(tag, parsed_tags[tag]))

    # ---- 6. Cross-check R-group indices against molecule ----
    if strict and mol is not None:
        rg_val = parsed_tags.get("m_RgroupIdx", "")
        at_val = parsed_tags.get("m_attachmentPointIdx", "")
        if rg_val and at_val:
            warnings_list.extend(_cross_check_rgroup_indices(mol, rg_val, at_val))

    # ---- 7. symbol == m_abbr consistency ----
    if strict:
        sym = parsed_tags.get("symbol", "").strip()
        abbr = parsed_tags.get("m_abbr", "").strip()
        if sym and abbr and sym != abbr:
            warnings_list.append({
                "code": "symbol_abbr_mismatch",
                "message": f"<symbol> ('{sym}') and <m_abbr> ('{abbr}') should match.",
                "tag": "symbol",
            })

    # ---- 8. aa-type but no AA backbone (will break correct_pdb_atoms) ----
    if strict:
        m_type = (parsed_tags.get("m_type") or "").strip()
        if m_type == "aa" and not _has_amino_acid_backbone(mol):
            warnings_list.append({
                "code": "aa_backbone_not_found",
                "message": (
                    "Record is tagged <m_type>=aa, but the molecule does not match an amino-acid "
                    "backbone pattern (N-CA-C(=O)). pypeptdb correct_pdb_atoms() may fail; "
                    "consider changing <m_type> to 'other' or supplying a true amino-acid backbone."
                ),
                "tag": "m_type",
            })

    valid = len(errors) == 0
    return {
        "valid": valid,
        "errors": errors,
        "warnings": warnings_list,
        "parsed_tags": parsed_tags,
    }


def validate_sdf(sdf_text: str, *, strict: bool = True) -> dict[str, Any]:
    """Validate an SDF payload containing **one or more** monomer records.

    The payload is split on ``$$$$`` delimiters.  Each record is validated
    independently via :func:`validate_sdf_record`.

    Parameters
    ----------
    sdf_text : str
        Raw SDF text (1..N records separated by ``$$$$``).
    strict : bool
        Forwarded to :func:`validate_sdf_record`.

    Returns
    -------
    dict with keys:
        valid        – bool  (True iff *all* records are valid)
        record_count – int
        records      – list[dict]  (per-record results, each with ``index``,
                       ``valid``, ``errors``, ``warnings``, ``parsed_tags``)
        summary      – dict  (``valid_records``, ``invalid_records``,
                       ``warning_records``)
        errors       – list[dict]  (global / payload-level errors)
        warnings     – list[dict]  (global / payload-level warnings)
        parsed_tags  – dict | None  (backward compat: equals ``records[0].parsed_tags``
                       when there is exactly one record, else ``None``)
    """
    global_errors: list[dict] = []
    global_warnings: list[dict] = []

    if not sdf_text or not isinstance(sdf_text, str) or not sdf_text.strip():
        global_errors.append({"code": "empty_sdf", "message": "SDF content is empty."})
        return {
            "valid": False,
            "record_count": 0,
            "records": [],
            "summary": {"valid_records": 0, "invalid_records": 0, "warning_records": 0},
            "errors": global_errors,
            "warnings": global_warnings,
            "parsed_tags": None,
        }

    # Split on $$$$ delimiters; ignore trailing empties
    raw_records = [r for r in sdf_text.split("$$$$") if r.strip()]

    if len(raw_records) == 0:
        global_errors.append({"code": "no_records", "message": "No SDF records found (missing $$$$?)."})
        return {
            "valid": False,
            "record_count": 0,
            "records": [],
            "summary": {"valid_records": 0, "invalid_records": 0, "warning_records": 0},
            "errors": global_errors,
            "warnings": global_warnings,
            "parsed_tags": None,
        }

    # Validate each record independently
    per_record: list[dict] = []
    for idx, record_text in enumerate(raw_records):
        # After splitting on $$$$, subsequent records inherit an extra
        # leading newline from the $$$$ line terminator.  Strip at most
        # one leading '\n' for records after the first to normalise.
        if idx > 0 and record_text.startswith("\n"):
            record_text = record_text[1:]
        rec_result = validate_sdf_record(record_text, strict=strict)
        per_record.append({
            "index": idx,
            "valid": rec_result["valid"],
            "errors": rec_result["errors"],
            "warnings": rec_result["warnings"],
            "parsed_tags": rec_result["parsed_tags"],
        })

    valid_count = sum(1 for r in per_record if r["valid"])
    invalid_count = len(per_record) - valid_count
    warning_count = sum(1 for r in per_record if r["warnings"])

    overall_valid = (invalid_count == 0) and (len(global_errors) == 0)

    # Backward compatibility: when a single record, expose its tags at top level
    top_parsed_tags = per_record[0]["parsed_tags"] if len(per_record) == 1 else None

    return {
        "valid": overall_valid,
        "record_count": len(per_record),
        "records": per_record,
        "summary": {
            "valid_records": valid_count,
            "invalid_records": invalid_count,
            "warning_records": warning_count,
        },
        "errors": global_errors,
        "warnings": global_warnings,
        "parsed_tags": top_parsed_tags,
    }


# ---------------------------------------------------------------------------
# Public API – functional check (opt-in, requires Mongo)
# ---------------------------------------------------------------------------

def functional_check_monomer_sdf(
    sdf_text: str,
    *,
    owner_id: str | None = None,
) -> dict[str, Any]:
    """Functional check for a **single-record** SDF.

    Temporarily ingests the monomer into Mongo and tries building
    Sequence → correct_pdb_atoms → Molecule.

    See :func:`functional_check_monomer_sdf_batch` for multi-record payloads.
    """
    # Lazy imports so the module loads even when Mongo/pypeptdb aren't available
    from pypeptdb.database.utils.db_connection import get_db

    from app.services.monomers_service import add_monomers_from_sdf

    # Extract symbol
    result = validate_sdf(sdf_text, strict=False)
    if not result["valid"]:
        flat_errors = []
        for rec in result.get("records", []):
            flat_errors.extend(rec.get("errors", []))
        flat_errors.extend(result.get("errors", []))
        return {
            "ok": False,
            "stage": "static_validation",
            "error": "; ".join(e["message"] for e in flat_errors),
        }

    # For single-record, grab symbol from records[0]
    records = result.get("records", [])
    tags = (records[0].get("parsed_tags") or {}) if records else {}
    symbol = tags.get("symbol", "").strip()
    if not symbol:
        return {
            "ok": False,
            "stage": "static_validation",
            "error": "Cannot run functional check: <symbol> tag is missing or empty.",
        }

    tmp_db_name = f"tmp_sdf_validate_{uuid.uuid4().hex[:12]}"
    db = None

    try:
        db = get_db(name=tmp_db_name)
        if db is None:
            return {
                "ok": False,
                "stage": "db_connection",
                "error": "MongoDB is not available; cannot run functional check.",
            }

        # --- Stage: ingest ---
        try:
            scope = "user" if owner_id else "public"
            add_monomers_from_sdf(
                db_name=tmp_db_name,
                sdf_content=sdf_text,
                scope=scope,
                owner_id=owner_id,
                write_mode="upsert",
                backfill_canonic=True,
            )
        except Exception as e:
            return {"ok": False, "stage": "ingest", "error": str(e)}

        # --- Stage: Sequence ---
        try:
            from pypeptdb.core.sequence import Sequence, correct_pdb_atoms

            biln = symbol  # single-residue BILN
            seq = Sequence(biln, db_name=tmp_db_name, owner_id=owner_id)
        except Exception as e:
            return {"ok": False, "stage": "sequence", "error": str(e)}

        # --- Stage: correct_pdb_atoms ---
        try:
            seq = correct_pdb_atoms(seq, db_name=tmp_db_name, owner_id=owner_id)
        except Exception as e:
            return {"ok": False, "stage": "correct_pdb_atoms", "error": str(e)}

        # --- Stage: Molecule ---
        try:
            from pypeptdb.core.molecule import Molecule

            molecule = Molecule(seq, depiction="local")
            molecule.get_molecule(fmt="ROMol")  # forces full build
        except Exception as e:
            return {"ok": False, "stage": "molecule", "error": str(e)}

        return {"ok": True, "stage": None, "error": None}

    finally:
        if db is not None:
            try:
                db.client.drop_database(tmp_db_name)
                logger.debug("Dropped temporary database %s", tmp_db_name)
            except Exception as exc:
                logger.warning("Failed to drop temporary database %s: %s", tmp_db_name, exc)


def functional_check_monomer_sdf_batch(
    sdf_text: str,
    per_record_results: list[dict],
    *,
    owner_id: str | None = None,
) -> list[dict[str, Any]]:
    """Optimised batch functional check: ingest **once**, check each symbol.

    Parameters
    ----------
    sdf_text : str
        The full multi-record SDF payload (will be ingested as-is).
    per_record_results : list[dict]
        The ``records`` list from :func:`validate_sdf`.  Used to extract each
        record's ``symbol`` and skip records that already failed static checks.
    owner_id : str | None
        Scope for ingestion.

    Returns
    -------
    list[dict]
        Same length as *per_record_results*.  Each element is
        ``{ok, stage, error}`` (same shape as :func:`functional_check_monomer_sdf`).
    """
    from pypeptdb.database.utils.db_connection import get_db
    from app.services.monomers_service import add_monomers_from_sdf

    n = len(per_record_results)
    fc_results: list[dict[str, Any]] = [
        {"ok": False, "stage": "skipped", "error": "Not yet evaluated."}
    ] * n  # replaced below

    # Pre-fill skipped entries for statically-invalid records
    fc_results = []
    for rec in per_record_results:
        if not rec["valid"]:
            fc_results.append({
                "ok": False,
                "stage": "skipped",
                "error": "Functional check skipped because static validation failed.",
            })
        else:
            fc_results.append(None)  # placeholder – will be filled below

    # If no records passed static validation, nothing to do
    if all(r is not None for r in fc_results):
        return fc_results

    # Build an SDF payload containing only valid records so that
    # invalid records don't pollute the temp DB and cause downstream
    # crashes (e.g. pypeptdb SystemExit on missing keys).
    raw_parts = [r for r in sdf_text.split("$$$$") if r.strip()]
    valid_parts = []
    for i, rec in enumerate(per_record_results):
        if rec["valid"] and i < len(raw_parts):
            part = raw_parts[i]
            # Normalise leading newline for subsequent records (same
            # logic as validate_sdf).
            if i > 0 and part.startswith("\n"):
                part = part[1:]
            valid_parts.append(part)
    ingest_sdf = "$$$$\n".join(valid_parts) + "$$$$\n" if valid_parts else ""

    tmp_db_name = f"tmp_sdf_validate_{uuid.uuid4().hex[:12]}"
    db = None

    try:
        db = get_db(name=tmp_db_name)
        if db is None:
            for i, r in enumerate(fc_results):
                if r is None:
                    fc_results[i] = {
                        "ok": False,
                        "stage": "db_connection",
                        "error": "MongoDB is not available; cannot run functional check.",
                    }
            return fc_results

        # Ingest only valid records into the temp DB
        try:
            scope = "user" if owner_id else "public"
            add_monomers_from_sdf(
                db_name=tmp_db_name,
                sdf_content=ingest_sdf,
                scope=scope,
                owner_id=owner_id,
                write_mode="upsert",
                backfill_canonic=True,
            )
        except Exception as e:
            for i, r in enumerate(fc_results):
                if r is None:
                    fc_results[i] = {"ok": False, "stage": "ingest", "error": str(e)}
            return fc_results

        # Now check each valid record's symbol against the temp DB
        from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
        from pypeptdb.core.molecule import Molecule

        for i, rec in enumerate(per_record_results):
            if fc_results[i] is not None:
                continue  # already skipped

            tags = rec.get("parsed_tags") or {}
            symbol = tags.get("symbol", "").strip()
            if not symbol:
                fc_results[i] = {
                    "ok": False,
                    "stage": "static_validation",
                    "error": "Cannot run functional check: <symbol> tag is missing or empty.",
                }
                continue

            # Sequence
            try:
                seq = Sequence(symbol, db_name=tmp_db_name, owner_id=owner_id)
            except (Exception, SystemExit) as e:
                fc_results[i] = {"ok": False, "stage": "sequence", "error": str(e)}
                continue

            # correct_pdb_atoms
            try:
                seq = correct_pdb_atoms(seq, db_name=tmp_db_name, owner_id=owner_id)
            except (Exception, SystemExit) as e:
                fc_results[i] = {"ok": False, "stage": "correct_pdb_atoms", "error": str(e)}
                continue

            # Molecule
            try:
                molecule = Molecule(seq, depiction="local")
                molecule.get_molecule(fmt="ROMol")
            except (Exception, SystemExit) as e:
                fc_results[i] = {"ok": False, "stage": "molecule", "error": str(e)}
                continue

            fc_results[i] = {"ok": True, "stage": None, "error": None}

        return fc_results

    finally:
        if db is not None:
            try:
                db.client.drop_database(tmp_db_name)
                logger.debug("Dropped temporary database %s", tmp_db_name)
            except Exception as exc:
                logger.warning("Failed to drop temporary database %s: %s", tmp_db_name, exc)
