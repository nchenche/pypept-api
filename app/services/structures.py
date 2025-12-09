from datetime import datetime, timedelta
from pathlib import Path
import io
import uuid
from typing import List, Dict
import requests
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1

from app.config import Config
from pypeptdb.database.utils.db_connection import get_db

from pypeptdb.log import get_logger
logger = get_logger(__name__)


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

def handle_template_upload(pdb_text: str, chains: List[Dict], source: dict) -> dict:
    try:
        db = get_db()
        templates_col = db.scaffolds

        template_id, pdb_path = allocate_template_path()
        pdb_path.parent.mkdir(parents=True, exist_ok=True)
        pdb_path.write_text(pdb_text)

        doc = {
            "_id": template_id,
            "source": source,
            "pdb_path": str(pdb_path),
            "chains": chains,
            "created_at": datetime.now(),
            "expires_at": datetime.now() + timedelta(days=2)
        }
        templates_col.insert_one(doc)
        return doc
    except Exception as e:
        raise RuntimeError("Database connection error.") from e

def parse_pdb_file(file_storage=None, pdb_id: str = None) -> List[Dict]:
    pdb_text = _load_pdb_text(file_storage, pdb_id)
    chains = _chains_from_pdb(text=pdb_text)

    source = {
        "type": "upload" if file_storage else "pdb_id" if pdb_id else "unknown",
        "pdb_id": pdb_id.strip().upper() if pdb_id else file_storage.filename if file_storage else None,
    }

    template_doc = handle_template_upload(pdb_text=pdb_text, chains=chains, source=source)
    return template_doc

def get_template_by_id(template_id: str, properties: dict = {}) -> tuple[str, dict]:
    db = get_db()
    templates_col = db.scaffolds
    properties = properties or {}
    doc = templates_col.find_one({"_id": template_id}, properties)
    if not doc:
        raise ValueError("Unknown template_id")
    # pdb_text = Path(doc["pdb_path"]).read_text()
    return doc

def delete_expired_templates():
    db = get_db()
    templates_col = db.scaffolds
    now = datetime.now()
    # find and delete expired templates
    expired_docs = templates_col.find({"expires_at": {"$lt": now}})

    # delete associated PDB files
    for doc in expired_docs:
        pdb_path = Path(doc["pdb_path"])
        if pdb_path.exists():
            pdb_path.unlink()

    # delete from database
    result = templates_col.delete_many({"expires_at": {"$lt": now}})
    return result.deleted_count

def delete_template_by_id(template_id: str) -> bool:
    db = get_db()
    templates_col = db.scaffolds
    doc = templates_col.find_one({"_id": template_id})
    if not doc:
        return False
    pdb_path = Path(doc["pdb_path"])
    if pdb_path.exists():
        pdb_path.unlink()
        logger.info(f"Successfully deleted PDB file at {pdb_path}")
    result = templates_col.delete_one({"_id": template_id})
    if result.deleted_count == 1:
        logger.info(f"Successfully deleted template from database with ID {template_id}")

    # also delete expired templates
    count = delete_expired_templates()
    logger.info(f"Additionally deleted {count} expired templates.")
    return result.deleted_count == 1

