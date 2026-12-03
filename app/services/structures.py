from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path
import io
import re
import uuid
import warnings as py_warnings
from datetime import timezone
from typing import Any, Iterable, List, Dict, Set, Tuple, Optional
import gemmi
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


def _filter_pdb_backbone_only(
    pdb_text: str,
    polymer_keys: Optional[Set[ResidueKey]] = None,
) -> Tuple[str, List[str]]:
    """Filter a PDB down to backbone atoms only.

    Keeps:
    - ATOM lines whose atom name is in _BACKBONE_ATOMS
    - HETATM lines of polymer residues (``polymer_keys``, e.g. MSE/AIB) whose
      atom name is in _BACKBONE_ATOMS
    - MODEL/ENDMDL, TER, and header-ish records (REMARK, HEADER, etc.)

    Drops:
    - other HETATM, CONECT, ANISOU (to avoid dangling connectivity/anisotropic records)

    Returns (filtered_text, warnings)
    """
    warnings: List[str] = []
    if not isinstance(pdb_text, str) or not pdb_text.strip():
        return pdb_text, ["Cannot filter empty PDB content."]

    polymer_keys = polymer_keys or set()
    kept_lines: List[str] = []
    total_atom = 0
    kept_atom = 0

    for line in pdb_text.splitlines():
        if not line:
            continue
        record = line[:6].strip().upper()  # short records ("END", "TER ") are valid

        if record == "ATOM":
            total_atom += 1
            atom_name = (line[12:16].strip() if len(line) >= 16 else "")
            if atom_name in _BACKBONE_ATOMS:
                kept_lines.append(line)
                kept_atom += 1
            continue

        if record == "HETATM" and polymer_keys and len(line) >= 27:
            try:
                key = (_chain_id(line[21:22]), int(line[22:26]), line[26:27].strip())
            except ValueError:
                key = None
            if key in polymer_keys:
                total_atom += 1
                if line[12:16].strip() in _BACKBONE_ATOMS:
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

        record = line[:6].strip().upper()  # short records ("END", "TER ") are valid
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

def _looks_like_mmcif(text: str) -> bool:
    if not isinstance(text, str):
        return False
    return text.lstrip().startswith("data_") or "_atom_site." in text


def _mmcif_to_pdb(text: str) -> str:
    """Convert mmCIF text to PDB text with gemmi, keeping SEQRES/LINK records and
    writing REMARK 465 from ``_pdbx_unobs_or_zero_occ_residues`` so unresolved
    residues are handled exactly as for PDB uploads.

    Raises ValueError when the structure cannot be represented in PDB format.
    """
    try:
        block = gemmi.cif.read_string(text).sole_block()
        st = gemmi.make_structure_from_block(block)
    except Exception as exc:
        raise ValueError(f"Failed to read mmCIF: {exc}") from exc
    if len(st) == 0:
        raise ValueError("mmCIF contains no model.")

    st.setup_entities()
    st.merge_chain_parts()
    model = st[0]
    long_names = sorted({ch.name for ch in model if len(ch.name) > 1})
    if long_names:
        raise ValueError(
            "mmCIF chain identifiers longer than one character cannot be represented in PDB format "
            f"({', '.join(long_names[:5])}{'…' if len(long_names) > 5 else ''}). "
            "Please extract the chains of interest before uploading."
        )
    if model.count_atom_sites() > 99999:
        raise ValueError("Structure too large for PDB format (more than 99,999 atoms).")

    pdb_text = st.make_pdb_string()

    first_model = str(model.num)
    remark465: List[str] = []
    table = block.find(
        "_pdbx_unobs_or_zero_occ_residues.",
        ["PDB_model_num", "polymer_flag", "occupancy_flag", "auth_asym_id",
         "auth_comp_id", "auth_seq_id", "?PDB_ins_code"],
    )
    for row in table:
        if row.str(0) != first_model or row.str(1) != "Y" or row.str(2) != "1":
            continue
        icode = row.str(6) if row.has(6) else ""
        icode = "" if icode in ("?", ".") else icode
        remark465.append(
            f"REMARK 465     {row.str(4):>3} {row.str(3)} {row.str(5):>5}{icode[:1]}"
        )
    if remark465:
        header = ["REMARK 465 MISSING RESIDUES", "REMARK 465   M RES C SSSEQI"] + remark465
        pdb_text = "\n".join(header) + "\n" + pdb_text
    return pdb_text


def _load_pdb_text(file_storage, pdb_id: str | None) -> Tuple[str, str]:
    """Return ``(text, input_format)`` where input_format is "pdb" or "mmcif"."""
    if file_storage:
        raw = file_storage.read()
        text = raw.decode("utf-8", errors="ignore")
    elif pdb_id:
        pdb_id = pdb_id.strip().upper()
        resp = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=15)
        if resp.status_code == 404:
            # Large entries are only distributed as mmCIF.
            resp = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=30)
        resp.raise_for_status()
        text = resp.text
    else:
        raise ValueError("No file or pdb_id provided.")

    if _looks_like_mmcif(text):
        return _mmcif_to_pdb(text), "mmcif"
    return text, "pdb"

# ---------------------------------------------------------------------------
# Template residue model
#
# A template chain is exposed as an ordered list of residue "slots". The same
# list drives the frontend mapping UI (start/end/manual_masks) and the backend
# threading, so both sides must enumerate residues identically:
#   - observed amino-acid-like polymer residues (ATOM or HETATM, e.g. MSE/AIB/DPN)
#   - unresolved residues (REMARK 465, or inferred from a numbering jump that
#     coincides with a backbone break) as slots with ``observed: False``
# Caps (ACE, NH2...), waters, ions and free ligands never become slots.
# ---------------------------------------------------------------------------

TEMPLATE_SCHEMA_VERSION = 2

ResidueKey = Tuple[str, int, str]  # (chain_id, resseq, icode)

_STANDARD_AA: Set[str] = set(protein_letters_3to1)
_WATER_NAMES: Set[str] = {"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"}
_O_ALIASES: Tuple[str, ...] = ("O", "OT1", "O1", "OC1")

# Max C(i)-N(i+1) distance (Å) still considered a peptide bond.
_PEPTIDE_BOND_MAX = 2.0
# Accepted backbone bond length ranges (Å): ideal N-CA 1.46, CA-C 1.52, C=O 1.23.
_BACKBONE_BOND_RANGES: Dict[Tuple[str, str], Tuple[float, float]] = {
    ("N", "CA"): (1.21, 1.71),
    ("CA", "C"): (1.27, 1.77),
    ("C", "O"): (0.98, 1.48),
}
# Do not invent placeholder slots for numbering jumps larger than this.
_MAX_INFERRED_GAP = 100

_REMARK465_RE = re.compile(
    r"^REMARK 465\s+(?:(\d+)\s+)?([A-Za-z0-9]{1,3})\s+(\S)\s+(-?\d+)([A-Za-z]?)\s*$"
)


def _read_structure(pdb_text: str) -> gemmi.Structure:
    try:
        return gemmi.read_pdb_string(pdb_text)
    except Exception as exc:
        raise ValueError(f"Failed to read PDB structure: {exc}") from exc


def _chain_id(name: str) -> str:
    return (name or "").strip() or "_"


def _icode(res: gemmi.Residue) -> str:
    return res.seqid.icode.strip()


def _res_key(chain_name: str, res: gemmi.Residue) -> ResidueKey:
    return (_chain_id(chain_name), int(res.seqid.num), _icode(res))


def _is_water(res: gemmi.Residue) -> bool:
    if res.name.upper() in _WATER_NAMES:
        return True
    return res.is_water()


def _pick_atom(res: gemmi.Residue, names: Iterable[str], element: str) -> Optional[gemmi.Atom]:
    """Return the best atom matching one of ``names`` (in priority order) with
    the expected element. Among altlocs, the highest-occupancy atom wins."""
    for name in names:
        best = None
        for atom in res:
            if atom.name.strip() != name:
                continue
            el = atom.element.name.upper()
            # Some files omit the element column; gemmi then infers it from the name.
            if el and el != element.upper():
                continue
            if best is None or atom.occ > best.occ:
                best = atom
        if best is not None:
            return best
    return None


def _is_amino_acid_like(res: gemmi.Residue) -> bool:
    info = gemmi.find_tabulated_residue(res.name)
    if info is not None and info.is_amino_acid():
        return True
    # Unknown/unlisted residue: accept when it carries an alpha carbon.
    return _pick_atom(res, ("CA",), "C") is not None


def _peptide_linked_by_distance(prev: gemmi.Residue, nxt: gemmi.Residue) -> bool:
    c = _pick_atom(prev, ("C",), "C")
    n = _pick_atom(nxt, ("N",), "N")
    if c is None or n is None:
        return False
    return c.pos.dist(n.pos) <= _PEPTIDE_BOND_MAX


def _seqres_by_chain(st: gemmi.Structure) -> Dict[str, Set[str]]:
    # Before setup_entities(), gemmi creates one entity per SEQRES chain named after it.
    out: Dict[str, Set[str]] = {}
    for ent in st.entities:
        if not ent.full_sequence:
            continue
        names: Set[str] = set()
        for item in ent.full_sequence:
            names.update(p.strip().upper() for p in str(item).split(",") if p.strip())
        out.setdefault(_chain_id(ent.name), set()).update(names)
    return out


CLASH_DISTANCE = 1.6     # Å: non-bonded heavy atoms closer than this cannot coexist
MAX_STORED_CLASHES = 200
MAX_REPORTED_CLASHES = 3
_CHAIN_LINK_ATOMS = ({"C", "N"}, {"O3'", "P"})
AtomKey = Tuple[ResidueKey, str]


def _declared_atom_links(st: gemmi.Structure) -> Set[frozenset]:
    """Inter-atom bonds declared by CONECT or LINK records, as ``{(residue key, atom name), ...}`` pairs."""
    model = st[0]
    by_serial: Dict[int, AtomKey] = {
        atom.serial: (_res_key(chain.name, res), atom.name.strip())
        for chain in model for res in chain for atom in res
    }
    links: Set[frozenset] = set()
    for serial, partners in st.conect_map.items():
        for other in partners:
            if serial in by_serial and other in by_serial:
                links.add(frozenset((by_serial[serial], by_serial[other])))
    for conn in st.connections:
        ends = []
        for p in (conn.partner1, conn.partner2):
            key = (_chain_id(p.chain_name), int(p.res_id.seqid.num), p.res_id.seqid.icode.strip())
            ends.append((key, p.atom_name.strip()))
        links.add(frozenset(ends))
    return links


def _is_hydrogen(atom: gemmi.Atom) -> bool:
    return atom.element.name in ("H", "D")


def find_atom_clashes(pdb_text: str, *, declared_links: Optional[Set[frozenset]] = None,
                      cutoff: float = CLASH_DISTANCE) -> List[Dict[str, Any]]:
    """Pairs of heavy atoms of different residues closer than ``cutoff`` that are not bonded.

    Bonded pairs are the peptide C–N and nucleic O3'–P links within a chain and the CONECT/LINK pairs
    (``declared_links``, read from the original upload: standardization drops those records).
    Atoms of different alternate locations are never paired. First model only. Sorted by
    distance; each atom is ``{"chain", "resid", "icode", "resname", "name"}``.
    """
    st = _read_structure(pdb_text)
    if len(st) == 0:
        return []
    model = st[0]
    declared = declared_links if declared_links is not None else _declared_atom_links(st)
    ns = gemmi.NeighborSearch(model, gemmi.UnitCell(), 5).populate(include_h=False)
    seen: Set[frozenset] = set()
    out: List[Dict[str, Any]] = []
    for chain in model:
        for res in chain:
            k1 = _res_key(chain.name, res)
            for atom in res:
                if _is_hydrogen(atom):
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=cutoff):
                    cra = mark.to_cra(model)
                    other = cra.atom
                    k2 = _res_key(cra.chain.name, cra.residue)
                    if k2 == k1 or _is_hydrogen(other):
                        continue
                    if atom.altloc != "\0" and other.altloc != "\0" and atom.altloc != other.altloc:
                        continue
                    a1, a2 = (k1, atom.name.strip()), (k2, other.name.strip())
                    pair = frozenset((a1, a2))
                    if pair in seen:
                        continue
                    seen.add(pair)
                    if pair in declared:
                        continue
                    if k1[0] == k2[0] and {a1[1], a2[1]} in _CHAIN_LINK_ATOMS:
                        continue  # peptide / phosphodiester bond (also a head-to-tail closure)
                    d = atom.pos.dist(other.pos)
                    if d >= cutoff:
                        continue
                    out.append({
                        "distance": round(d, 2),
                        "atoms": [
                            {"chain": k1[0], "resid": k1[1], "icode": k1[2], "resname": res.name, "name": a1[1]},
                            {"chain": k2[0], "resid": k2[1], "icode": k2[2], "resname": cra.residue.name,
                             "name": a2[1]},
                        ],
                    })
    out.sort(key=lambda c: c["distance"])
    return out


def clash_label(clash: Dict[str, Any]) -> str:
    """``GLU19 P:CB – LYS34 A:NZ (0.37 Å)``."""
    a, b = clash["atoms"]
    fmt = lambda x: f"{x['resname']}{x['resid']}{x.get('icode') or ''} {x['chain']}:{x['name']}"  # noqa: E731
    return f"{fmt(a)} – {fmt(b)} ({clash['distance']:.2f} Å)"


def _clash_warnings(clashes: List[Dict[str, Any]], cutoff: float = CLASH_DISTANCE) -> List[str]:
    if not clashes:
        return []
    groups: Dict[str, int] = {}
    for c in clashes:
        chains = sorted({c["atoms"][0]["chain"], c["atoms"][1]["chain"]})
        label = f"inside chain {chains[0]}" if len(chains) == 1 else f"between chains {chains[0]} and {chains[1]}"
        groups[label] = groups.get(label, 0) + 1
    worst = "; ".join(clash_label(c) for c in clashes[:MAX_REPORTED_CLASHES])
    return [
        f"Atom clashes: {len(clashes)} pair(s) of non-bonded heavy atoms closer than {cutoff} Å "
        f"({', '.join(f'{label}: {n}' for label, n in groups.items())}). Worst: {worst}. "
        "Clashes between a mapped region and the rest of the template do not affect the conformer; "
        "clashes inside a mapped region are copied into it (minimisation pushes them apart, or the job "
        "fails its clash check). Covalent links without a LINK/CONECT record are counted as clashes."
    ]


def _covalent_backbone_links(st: gemmi.Structure) -> Set[Tuple[ResidueKey, ResidueKey]]:
    """Inter-residue C/N links declared by CONECT or LINK records."""
    model = st[0]
    serial_info: Dict[int, Tuple[ResidueKey, str]] = {}
    for chain in model:
        for res in chain:
            key = _res_key(chain.name, res)
            for atom in res:
                serial_info[atom.serial] = (key, atom.name.strip())

    links: Set[Tuple[ResidueKey, ResidueKey]] = set()

    def _add(k1: ResidueKey, a1: str, k2: ResidueKey, a2: str) -> None:
        if k1 == k2:
            return
        if a1 in ("C", "N") and a2 in ("C", "N"):
            links.add((k1, k2))
            links.add((k2, k1))

    for serial, partners in st.conect_map.items():
        if serial not in serial_info:
            continue
        k1, a1 = serial_info[serial]
        for other in partners:
            if other in serial_info:
                k2, a2 = serial_info[other]
                _add(k1, a1, k2, a2)

    for conn in st.connections:
        p1, p2 = conn.partner1, conn.partner2
        k1 = (_chain_id(p1.chain_name), int(p1.res_id.seqid.num), p1.res_id.seqid.icode.strip())
        k2 = (_chain_id(p2.chain_name), int(p2.res_id.seqid.num), p2.res_id.seqid.icode.strip())
        _add(k1, p1.atom_name.strip(), k2, p2.atom_name.strip())

    return links


def _classify_polymer_residues(
    pdb_text: str,
    *,
    structure: Optional[gemmi.Structure] = None,
) -> Set[ResidueKey]:
    """Return the (chain, resseq, icode) keys of polymer residues (first model).

    Evidence, in order:
      - ATOM records (non-water)
      - HETATM residues declared by MODRES, or whose name appears in the chain SEQRES
      - HETATM residues covalently chained to an already-polymer residue through a
        backbone C/N link (CONECT/LINK records, or C(i)-N(i+1) peptide-bond distance)
    Waters, ions and free ligands (no backbone C/N link) are excluded.
    """
    st = structure if structure is not None else _read_structure(pdb_text)
    if len(st) == 0:
        return set()
    model = st[0]

    seqres = _seqres_by_chain(st)
    modres = {
        (_chain_id(m.chain_name), int(m.res_id.seqid.num), m.res_id.seqid.icode.strip())
        for m in st.mod_residues
    }
    declared_links = _covalent_backbone_links(st)

    polymer: Set[ResidueKey] = set()
    candidates: Dict[ResidueKey, gemmi.Residue] = {}
    neighbours: Dict[ResidueKey, Set[ResidueKey]] = {}

    for chain in model:
        prev_key: Optional[ResidueKey] = None
        prev_res: Optional[gemmi.Residue] = None
        for res in chain:
            if _is_water(res):
                prev_key, prev_res = None, None
                continue
            key = _res_key(chain.name, res)
            candidates[key] = res
            if res.het_flag != "H":
                polymer.add(key)
            elif key in modres:
                polymer.add(key)
            elif res.name.upper() in seqres.get(_chain_id(chain.name), set()) and (
                _pick_atom(res, ("CA",), "C") or _pick_atom(res, ("N",), "N") or _pick_atom(res, ("C",), "C")
            ):
                polymer.add(key)

            if prev_key is not None and prev_res is not None and _peptide_linked_by_distance(prev_res, res):
                neighbours.setdefault(prev_key, set()).add(key)
                neighbours.setdefault(key, set()).add(prev_key)
            prev_key, prev_res = key, res

    for k1, k2 in declared_links:
        if k1 in candidates and k2 in candidates:
            neighbours.setdefault(k1, set()).add(k2)

    # Propagate polymer membership along backbone links.
    frontier = list(polymer)
    while frontier:
        key = frontier.pop()
        for other in neighbours.get(key, ()):
            if other not in polymer:
                polymer.add(other)
                frontier.append(other)

    return polymer


def _parse_missing_residues(pdb_text: str) -> Dict[str, List[Tuple[int, str, str]]]:
    """Parse REMARK 465 (unresolved residues) -> {chain: [(resseq, icode, resname)]}.

    Must be called on the original upload: Bio.PDB standardization drops REMARK records.
    """
    out: Dict[str, List[Tuple[int, str, str]]] = {}
    if not isinstance(pdb_text, str):
        return out
    first_model: Optional[int] = None
    for line in pdb_text.splitlines():
        if not line.startswith("REMARK 465"):
            continue
        m = _REMARK465_RE.match(line.rstrip())
        if not m:
            continue
        model, resname, chain, resseq, icode = m.groups()
        if model is not None:
            model_num = int(model)
            if first_model is None:
                first_model = model_num
            if model_num != first_model:
                continue
        out.setdefault(chain, []).append((int(resseq), (icode or "").strip(), resname.upper()))
    return out


def _slot(
    *,
    resid: int,
    icode: str,
    resname: str,
    observed: bool,
    is_het: bool = False,
    missing_source: Optional[str] = None,
) -> Dict[str, Any]:
    name3 = (resname or "").strip().upper()
    return {
        "resid": int(resid),
        "icode": icode or "",
        "resname": name3,
        "resn": protein_letters_3to1.get(name3, "X"),
        "is_modified": bool(name3) and name3 not in _STANDARD_AA and name3 != "UNK",
        "is_het": bool(is_het),
        "observed": bool(observed),
        "missing_source": missing_source,
        "break_before": False,
    }


def _slot_sort_key(slot: Dict[str, Any]) -> Tuple[int, str]:
    return (int(slot["resid"]), slot.get("icode") or "")


def _chains_from_pdb(
    text: str,
    *,
    polymer_keys: Optional[Set[ResidueKey]] = None,
    missing_residues: Optional[Dict[str, List[Tuple[int, str, str]]]] = None,
) -> List[Dict]:
    """Build the template residue-slot model for each protein chain.

    ``polymer_keys`` / ``missing_residues`` may be computed on the original upload
    (before standardization strips CONECT/MODRES/SEQRES/REMARK records) and applied
    to the standardized text; residue identifiers are preserved by Bio.PDB.PDBIO.
    """
    st = _read_structure(text)
    if len(st) == 0:
        return []
    model = st[0]
    if polymer_keys is None:
        polymer_keys = _classify_polymer_residues(text, structure=st)
    if missing_residues is None:
        missing_residues = _parse_missing_residues(text)
    declared_links = _covalent_backbone_links(st)
    has_remark465 = any(missing_residues.values())

    # Group observed amino-acid-like polymer residues by chain id (preserving file order).
    observed_by_chain: Dict[str, List[Tuple[Dict[str, Any], gemmi.Residue]]] = {}
    chain_order: List[str] = []
    for chain in model:
        for res in chain:
            key = _res_key(chain.name, res)
            if key not in polymer_keys or not _is_amino_acid_like(res):
                continue
            cid = key[0]
            if cid not in observed_by_chain:
                observed_by_chain[cid] = []
                chain_order.append(cid)
            observed_by_chain[cid].append(
                (
                    _slot(
                        resid=key[1], icode=key[2], resname=res.name,
                        observed=True, is_het=res.het_flag == "H",
                    ),
                    res,
                )
            )

    chains_out: List[Dict] = []
    for chain_id in chain_order:
        observed = observed_by_chain[chain_id]
        slots: List[Dict[str, Any]] = [s for s, _ in observed]
        residue_of = {id(s): r for s, r in observed}

        # Insert REMARK 465 residues when author numbering is monotonic (merge is unambiguous).
        monotonic = all(
            _slot_sort_key(a) <= _slot_sort_key(b) for a, b in zip(slots, slots[1:])
        )
        chain_missing = missing_residues.get(chain_id, [])
        if chain_missing and monotonic:
            present = {_slot_sort_key(s) for s in slots}
            extra = [
                _slot(resid=n, icode=i, resname=name, observed=False, missing_source="remark465")
                for (n, i, name) in chain_missing
                if (n, i) not in present
            ]
            slots = sorted(slots + extra, key=_slot_sort_key)
        elif chain_missing:
            logger.warning(
                "Chain %s: non-monotonic residue numbering; REMARK 465 residues not inserted.",
                chain_id,
            )

        # Flag backbone breaks between consecutive observed residues.
        final: List[Dict[str, Any]] = []
        for slot in slots:
            prev = final[-1] if final else None
            if prev is not None and prev["observed"] and slot["observed"]:
                r_prev, r_cur = residue_of[id(prev)], residue_of[id(slot)]
                k_prev = (chain_id, prev["resid"], prev["icode"])
                k_cur = (chain_id, slot["resid"], slot["icode"])
                linked = (
                    _peptide_linked_by_distance(r_prev, r_cur)
                    or (k_prev, k_cur) in declared_links
                )
                c = _pick_atom(r_prev, ("C",), "C")
                n = _pick_atom(r_cur, ("N",), "N")
                if not linked and c is not None and n is not None:
                    jump = slot["resid"] - prev["resid"]
                    if (
                        not has_remark465
                        and monotonic
                        and not prev["icode"]
                        and not slot["icode"]
                        and 1 < jump <= _MAX_INFERRED_GAP
                    ):
                        final.extend(
                            _slot(resid=n_, icode="", resname="UNK", observed=False, missing_source="inferred")
                            for n_ in range(prev["resid"] + 1, slot["resid"])
                        )
                    else:
                        slot["break_before"] = True
            final.append(slot)

        chains_out.append(
            {
                "id": chain_id,
                "length": len(final),
                "observed_length": sum(1 for s in final if s["observed"]),
                "sequence": "".join(s["resn"] if s["observed"] else "-" for s in final),
                "residues": final,
            }
        )
    return chains_out


def _format_resids(slots: List[Dict[str, Any]]) -> str:
    labels = [f"{s['resid']}{s.get('icode') or ''}" for s in slots]
    return ", ".join(labels) if len(labels) <= 8 else ", ".join(labels[:8]) + f", … (+{len(labels) - 8})"


def _template_chain_warnings(chains: List[Dict]) -> List[str]:
    """Human-readable summary of unresolved / non-standard residues and breaks."""
    out: List[str] = []
    for chain in chains:
        cid = chain.get("id")
        residues = chain.get("residues") or []
        missing = [r for r in residues if not r.get("observed", True)]
        if missing:
            inferred = any(r.get("missing_source") == "inferred" for r in missing)
            out.append(
                f"Chain {cid}: {len(missing)} unresolved residue(s) without coordinates "
                f"({_format_resids(missing)})"
                + (" inferred from a numbering jump at a backbone break" if inferred else "")
                + ". They are kept as unmapped slots: designed residues placed there are sampled freely."
            )
        modified = [r for r in residues if r.get("observed", True) and r.get("is_modified")]
        if modified:
            names = sorted({r["resname"] for r in modified})
            out.append(
                f"Chain {cid}: {len(modified)} non-standard residue(s) ({', '.join(names)}) "
                "included; only their backbone N/CA/C/O coordinates are used for threading."
            )
        breaks = [r for r in residues if r.get("break_before")]
        if breaks:
            out.append(
                f"Chain {cid}: backbone break(s) before residue(s) {_format_resids(breaks)} "
                "(no peptide bond in the template). Avoid mapping consecutive designed residues across them."
            )
    return out


def _residue_index(st: gemmi.Structure) -> Dict[ResidueKey, gemmi.Residue]:
    index: Dict[ResidueKey, gemmi.Residue] = {}
    if len(st) == 0:
        return index
    for chain in st[0]:
        for res in chain:
            index.setdefault(_res_key(chain.name, res), res)
    return index


def resolve_slot_slice(
    residues: List[Dict[str, Any]],
    start: Optional[int],
    end: Optional[int],
    *,
    start_icode: Optional[str] = None,
    end_icode: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Select template slots between author residue numbers ``start`` and ``end``.

    Mirrors ``resolveTemplateSlice`` in the pp-editor frontend (useScaffoldMappings.js):
    start/end are clamped to the chain; a boundary with an insertion code resolves to
    that exact slot, otherwise the start resolves to the first slot with that number and
    the end to the last one, or to the closest lower slot.
    """
    if not residues:
        return []
    first, last = residues[0]["resid"], residues[-1]["resid"]
    s = first if start is None else int(start)
    s = min(max(s, first), last)
    e = last if end is None else int(end)
    e = min(max(e, s), last)

    def _resolve(target: int, *, prefer_last: bool, icode: Optional[str]) -> int:
        if icode is not None:
            ic = str(icode).strip()
            for i, r in enumerate(residues):
                if r["resid"] == target and (r.get("icode") or "") == ic:
                    return i
        exact = [i for i, r in enumerate(residues) if r["resid"] == target]
        if exact:
            return exact[-1] if prefer_last else exact[0]
        for i in range(len(residues) - 1, -1, -1):
            if residues[i]["resid"] <= target:
                return i
        return 0

    i0 = _resolve(s, prefer_last=False, icode=start_icode)
    i1 = _resolve(e, prefer_last=True, icode=end_icode)
    if i1 < i0:
        return []
    return residues[i0:i1 + 1]


def _template_chirality(res: gemmi.Residue) -> Optional[str]:
    """Handedness of a template residue from its coordinates: "L", "D", "achiral"
    or None (undetermined). Positive (N-CA).((C-CA)x(CB-CA)) is L."""
    n = _pick_atom(res, ("N",), "N")
    ca = _pick_atom(res, ("CA",), "C")
    c = _pick_atom(res, ("C",), "C")
    cb = _pick_atom(res, ("CB",), "C")
    if ca is None:
        return None
    if cb is None:
        # Glycine, or alpha,alpha-disubstituted residues such as AIB (CB1/CB2).
        if res.name.upper() == "GLY" or (
            _pick_atom(res, ("CB1",), "C") and _pick_atom(res, ("CB2",), "C")
        ):
            return "achiral"
        return None
    if n is None or c is None:
        return None
    v1 = n.pos - ca.pos
    v2 = c.pos - ca.pos
    v3 = cb.pos - ca.pos
    volume = v1.dot(v2.cross(v3))
    if abs(volume) < 0.5:
        return None
    return "L" if volume > 0 else "D"


def _issue(code: str, severity: str, message: str) -> Dict[str, str]:
    return {"code": code, "severity": severity, "message": message}


def extract_slot_backbones(
    pdb_text: str,
    chain_id: str,
    slots: List[Dict[str, Any]],
) -> Tuple[List[Dict[str, Any]], List[str]]:
    """Read validated backbone coordinates for each template slot.

    Atoms are located by PDB atom name and element (N, CA, C and O or its terminal
    aliases), the highest-occupancy altloc is used, and bond lengths are checked
    against ideal backbone geometry. Atoms failing a check are dropped and reported;
    unresolved slots carry no atoms.

    Returns ``(backbones, warnings)``. Each backbone is ``{"resid", "icode",
    "resname", "observed", "break_before", "chirality", "atoms": {name: (x, y, z)},
    "issues": [{"code", "severity", "message"}]}``; ``warnings`` lists the messages
    of warning-level issues.
    """
    st = _read_structure(pdb_text)
    index = _residue_index(st)
    chain_key = _chain_id(chain_id)
    out: List[Dict[str, Any]] = []

    for slot in slots:
        label = f"{chain_id}:{slot.get('resname', '?')}{slot['resid']}{slot.get('icode') or ''}"
        issues: List[Dict[str, str]] = []
        entry = {
            "resid": slot["resid"],
            "icode": slot.get("icode") or "",
            "resname": slot.get("resname"),
            "observed": bool(slot.get("observed", True)),
            "break_before": bool(slot.get("break_before")),
            "chirality": None,
            "atoms": {},
            "issues": issues,
        }
        out.append(entry)
        if not slot.get("observed", True):
            issues.append(_issue(
                "unresolved", "info",
                f"{label}: unresolved in the template (no coordinates); the designed residue is sampled freely.",
            ))
            continue
        res = index.get((chain_key, int(slot["resid"]), slot.get("icode") or ""))
        if res is None:
            issues.append(_issue(
                "residue_not_found", "warning",
                f"{label}: residue not found in template coordinates; left unmapped.",
            ))
            continue

        entry["chirality"] = _template_chirality(res)
        atoms = {
            "N": _pick_atom(res, ("N",), "N"),
            "CA": _pick_atom(res, ("CA",), "C"),
            "C": _pick_atom(res, ("C",), "C"),
            "O": _pick_atom(res, _O_ALIASES, "O"),
        }
        if atoms["CA"] is None:
            issues.append(_issue("no_alpha_carbon", "warning", f"{label}: no alpha carbon (CA); left unmapped."))
            continue

        kept = {"CA": atoms["CA"]}
        for (a1, a2), (lo, hi) in _BACKBONE_BOND_RANGES.items():
            anchor_name, other_name = (a1, a2) if a1 in kept else (a2, a1)
            anchor, other = kept.get(anchor_name), atoms.get(other_name)
            if anchor is None or other is None:
                if other is None and other_name not in kept:
                    issues.append(_issue(
                        "missing_atom", "warning",
                        f"{label}: missing backbone atom {other_name}; not constrained.",
                    ))
                continue
            d = anchor.pos.dist(other.pos)
            if lo <= d <= hi:
                kept[other_name] = other
            else:
                issues.append(_issue(
                    "bond_length", "warning",
                    f"{label}: {a1}-{a2} distance {d:.2f} Å outside [{lo:.2f}, {hi:.2f}]; "
                    f"atom {other_name} not constrained.",
                ))

        entry["atoms"] = {
            name: (float(a.pos.x), float(a.pos.y), float(a.pos.z)) for name, a in kept.items()
        }

    warnings = [i["message"] for e in out for i in e["issues"] if i["severity"] != "info"]
    return out, warnings

def handle_template_upload(
    pdb_text: str,
    chains: List[Dict],
    source: dict,
    *,
    warnings: Optional[List[str]] = None,
    clashes: Optional[List[Dict[str, Any]]] = None,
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
            "schema_version": TEMPLATE_SCHEMA_VERSION,
            "source": source,
            "pdb_path": str(pdb_path),
            "chains": chains,
            "warnings": list(warnings or []),
            "clashes": list(clashes or []),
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
) -> Dict:
    pdb_text, input_format = _load_pdb_text(file_storage, pdb_id)
    logger.debug(f"Loaded PDB text ({len(pdb_text)} chars) for pdb_id={pdb_id or 'uploaded_file'}")

    warnings, errors = _validate_pdb_text(pdb_text)
    if errors:
        raise ValueError("Invalid PDB format: " + "; ".join(errors))

    biopython_warnings = _collect_biopython_strict_warnings(pdb_text)
    if biopython_warnings:
        warnings = list(warnings) + biopython_warnings

    # Polymer membership and unresolved residues rely on records (CONECT, MODRES,
    # SEQRES, REMARK 465) that Bio.PDB standardization drops: derive them first.
    polymer_keys = _classify_polymer_residues(pdb_text)
    missing_residues = _parse_missing_residues(pdb_text)
    declared_links = _declared_atom_links(_read_structure(pdb_text))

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
        backbone_text, bb_warnings = _filter_pdb_backbone_only(pdb_text, polymer_keys)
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

    # Impossible geometry (atoms on top of each other) is reported, not rejected: only the mapped
    # residues' coordinates reach a conformer, and the mapping report flags clashes among them.
    clashes = find_atom_clashes(pdb_text, declared_links=declared_links)
    warnings = list(warnings) + _clash_warnings(clashes)

    chains = _chains_from_pdb(
        text=pdb_text,
        polymer_keys=polymer_keys,
        missing_residues=missing_residues,
    )
    warnings = list(warnings) + _template_chain_warnings(chains)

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
        "input_format": input_format,
    }
    if did_standardize:
        source = {**source, "standardizer": "biopython_pdbio"}

    template_doc = handle_template_upload(pdb_text=pdb_text, chains=chains, source=source, warnings=warnings,
                                          clashes=clashes[:MAX_STORED_CLASHES])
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


def get_template_chains(template_id: str) -> Tuple[str, List[Dict], dict]:
    """Return ``(pdb_text, chains, doc)`` using the stored residue-slot model.

    Templates stored before TEMPLATE_SCHEMA_VERSION 2 only listed ATOM residues;
    their chains are rebuilt from the stored (standardized) PDB so that the mapping
    UI and threading enumerate the same slots. REMARK 465 is not available for
    those files, so unresolved residues can only be inferred from backbone breaks.
    """
    pdb_text, doc = get_template_by_id(
        template_id, properties={"pdb_path": 1, "chains": 1, "schema_version": 1, "clashes": 1}
    )
    chains = doc.get("chains")
    if doc.get("schema_version") != TEMPLATE_SCHEMA_VERSION or not isinstance(chains, list):
        chains = _chains_from_pdb(pdb_text)
    return pdb_text, chains, doc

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

