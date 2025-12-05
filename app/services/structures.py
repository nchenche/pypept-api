import io
from typing import List, Dict
import requests
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1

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
            residues.append({"resSeq": int(resseq), "icode": icode, "name": name3})
            try:
                seq_chars.append(protein_letters_3to1[name3])
            except KeyError:
                seq_chars.append("X")
        chains_out.append(
            {
                "id": chain.id.strip() or "_",
                "length": len(seq_chars),
                "sequence": "".join(seq_chars),
                "residues": residues,
            }
        )
    return chains_out

def parse_pdb_file(file_storage=None, pdb_id: str = None) -> List[Dict]:
    text = _load_pdb_text(file_storage, pdb_id)
    chains = _chains_from_pdb(text)
    return chains


# pdb_id = "1TUP"
# chains = parse_pdb_file(pdb_id=pdb_id)