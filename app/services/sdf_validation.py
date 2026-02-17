"""Monomer SDF validation utilities.

Provides ``validate_sdf`` (static format + tag checks) and
``functional_check_monomer_sdf`` (temporary DB ingest + pypeptdb build).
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
_TAG_HEADER_RE = re.compile(r"^>\s+<([^>]+)>\s*$")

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


# ---------------------------------------------------------------------------
# Public API – static validation
# ---------------------------------------------------------------------------

def validate_sdf(sdf_text: str, *, strict: bool = True) -> dict[str, Any]:
    """Validate a single-record monomer SDF string.

    Parameters
    ----------
    sdf_text : str
        Raw SDF text (should contain exactly one ``$$$$`` record).
    strict : bool
        When *True* (default), enforce the full set of required monomer tags
        and perform R-group consistency checks.

    Returns
    -------
    dict with keys:
        valid      – bool
        errors     – list[dict]   (blocking problems)
        warnings   – list[dict]   (non-blocking concerns)
        parsed_tags – dict[str, str] | None  (extracted SD tags if parsing succeeded)
    """
    errors: list[dict] = []
    warnings_list: list[dict] = []
    parsed_tags: dict[str, str] | None = None
    mol: Chem.Mol | None = None

    if not sdf_text or not isinstance(sdf_text, str) or not sdf_text.strip():
        errors.append({"code": "empty_sdf", "message": "SDF content is empty."})
        return {"valid": False, "errors": errors, "warnings": warnings_list, "parsed_tags": None}

    # ---- 1. Record count (single-record enforcement) ----
    # Split on $$$$ delimiters; ignore trailing empties
    raw_records = [r for r in sdf_text.split("$$$$") if r.strip()]
    if len(raw_records) == 0:
        errors.append({"code": "no_records", "message": "No SDF records found (missing $$$$?)."})
        return {"valid": False, "errors": errors, "warnings": warnings_list, "parsed_tags": None}
    if len(raw_records) > 1:
        errors.append({
            "code": "multiple_records",
            "message": f"Expected 1 SDF record but found {len(raw_records)}. Only single-monomer validation is supported.",
        })
        return {"valid": False, "errors": errors, "warnings": warnings_list, "parsed_tags": None}

    record = raw_records[0]
    all_lines = record.splitlines()

    # ---- 2. M  END presence ----
    m_end_idx: int | None = None
    for i, line in enumerate(all_lines):
        if line.strip() == "M  END":
            m_end_idx = i
            break

    if m_end_idx is None:
        errors.append({"code": "missing_m_end", "message": "Molblock is missing 'M  END' line."})
        # Can still attempt tag parsing from whatever follows
    else:
        # ---- 3. Parse molblock with RDKit ----
        molblock_lines = all_lines[: m_end_idx + 1]
        molblock_text = "\n".join(molblock_lines)
        try:
            mol = Chem.MolFromMolBlock(molblock_text, sanitize=False, removeHs=False)
            if mol is None:
                errors.append({"code": "rdkit_parse_failed", "message": "RDKit could not parse the molblock."})
            else:
                # Try sanitization
                try:
                    Chem.SanitizeMol(mol)
                except Exception as e:
                    warnings_list.append({
                        "code": "rdkit_sanitize_warning",
                        "message": f"RDKit sanitization issue (may still be usable): {e}",
                    })
        except Exception as e:
            errors.append({"code": "rdkit_parse_failed", "message": f"RDKit molblock parse error: {e}"})

    # ---- 4. SD tag extraction + header validation ----
    tag_start = (m_end_idx + 1) if m_end_idx is not None else 0
    tag_lines = all_lines[tag_start:]
    parsed_tags, tag_errors = _parse_sd_tags(tag_lines)
    errors.extend(tag_errors)

    # ---- 5. Required tags (strict mode) ----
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

    # ---- 6. List tag format ----
    if strict:
        for tag in LIST_TAGS_4:
            if tag in parsed_tags:
                errors.extend(_check_list_tag(tag, parsed_tags[tag], expected_tokens=4))
                if tag in ("m_RgroupIdx", "m_attachmentPointIdx"):
                    errors.extend(_check_index_tokens(tag, parsed_tags[tag]))

    # ---- 7. Cross-check R-group indices against molecule ----
    if strict and mol is not None:
        rg_val = parsed_tags.get("m_RgroupIdx", "")
        at_val = parsed_tags.get("m_attachmentPointIdx", "")
        if rg_val and at_val:
            warnings_list.extend(_cross_check_rgroup_indices(mol, rg_val, at_val))

    # ---- 8. symbol == m_abbr consistency ----
    if strict:
        sym = parsed_tags.get("symbol", "").strip()
        abbr = parsed_tags.get("m_abbr", "").strip()
        if sym and abbr and sym != abbr:
            warnings_list.append({
                "code": "symbol_abbr_mismatch",
                "message": f"<symbol> ('{sym}') and <m_abbr> ('{abbr}') should match.",
                "tag": "symbol",
            })

    valid = len(errors) == 0
    return {
        "valid": valid,
        "errors": errors,
        "warnings": warnings_list,
        "parsed_tags": parsed_tags,
    }


# ---------------------------------------------------------------------------
# Public API – functional check (opt-in, requires Mongo)
# ---------------------------------------------------------------------------

def functional_check_monomer_sdf(
    sdf_text: str,
    *,
    owner_id: str | None = None,
) -> dict[str, Any]:
    """Temporarily ingest a monomer SDF and try to build a pypeptdb Sequence/Molecule.

    This is an expensive, opt-in check that verifies the monomer is actually
    usable by the pypeptdb core pipeline.

    Parameters
    ----------
    sdf_text : str
        Full SDF text for a **single** monomer (including ``$$$$``).
    owner_id : str | None
        If provided, the monomer is ingested into user scope.

    Returns
    -------
    dict with keys:
        ok      – bool   (True if the full pipeline succeeded)
        stage   – str | None  (which step failed, if any)
        error   – str | None  (human-readable error message)
    """
    # Lazy imports so the module loads even when Mongo/pypeptdb aren't available
    from pypeptdb.database.utils.db_connection import get_db

    from app.services.monomers_service import add_monomers_from_sdf

    # First, extract symbol from SD tags so we know the BILN token
    result = validate_sdf(sdf_text, strict=False)
    if not result["valid"]:
        return {
            "ok": False,
            "stage": "static_validation",
            "error": "; ".join(e["message"] for e in result["errors"]),
        }

    symbol = (result.get("parsed_tags") or {}).get("symbol", "").strip()
    if not symbol:
        return {
            "ok": False,
            "stage": "static_validation",
            "error": "Cannot run functional check: <symbol> tag is missing or empty.",
        }

    # Generate a unique temporary DB name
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
        # Always clean up the temporary database
        if db is not None:
            try:
                db.client.drop_database(tmp_db_name)
                logger.debug("Dropped temporary database %s", tmp_db_name)
            except Exception as exc:
                logger.warning("Failed to drop temporary database %s: %s", tmp_db_name, exc)
