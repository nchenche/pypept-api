from __future__ import annotations
from contextlib import contextmanager
from typing import IO, Iterable, Tuple, List, Dict, Union
from io import StringIO
from pathlib import Path


from Bio.PDB import PDBParser, PDBIO, Select, Structure, Atom
from rdkit import Chem
from rdkit.Chem import AllChem

ResidueKey = Tuple[str, int, str]  # (chain_id, resseq, icode)


def _is_filelike(obj) -> bool:
    return hasattr(obj, "read") and callable(obj.read)

def _as_text_io(pdb_source: Union[str, bytes, Path, IO[str]]) -> IO[str]:
    """
    Normalize PDB source into a text IO handle.
    - If a path exists on disk -> open it
    - If it's a str/bytes containing PDB text -> wrap with StringIO
    - If it's already a file-like -> return as-is
    """
    if _is_filelike(pdb_source):
        return pdb_source  # assume text mode
    # Path-like existing file
    try:
        p = Path(pdb_source)  # may raise
        if p.exists():
            return open(p, "r", encoding="utf-8")
    except Exception:
        pass

    # Raw PDB text (str/bytes)
    if isinstance(pdb_source, bytes):
        pdb_source = pdb_source.decode("utf-8", errors="replace")
    if isinstance(pdb_source, str):
        return StringIO(pdb_source)

    raise ValueError("Unsupported pdb_source: expected path, PDB text, or file-like object")


class _ChainResidueSelect(Select):
    """
    Biopython Select subclass to keep only:
      - the target chain
      - HETATM excluded by default (keep only standard residues: hetflag == ' ')
      - residues in a given set (chain, resseq, icode)
      - atoms with altloc ' ' or 'A' (prefers main altlocs)
    """
    def __init__(self, chain_id: str, keep_residues: set[ResidueKey], keep_hetatm: bool = False):
        super().__init__()
        self.chain_id = chain_id
        self.keep_residues = keep_residues
        self.keep_hetatm = keep_hetatm

    def accept_chain(self, chain):
        return 1 if chain.id == self.chain_id else 0

    def accept_residue(self, residue):
        hetflag, resseq, icode = residue.id  # e.g. (' ', 42, ' ')
        if not self.keep_hetatm and hetflag.strip() != '':
            return 0
        key = (residue.get_parent().id, resseq, icode if icode != ' ' else '')
        return 1 if key in self.keep_residues else 0

    def accept_atom(self, atom: Atom.Atom):
        altloc = atom.get_altloc()
        # Keep primary conformer: blank ' ' or 'A'
        return 1 if (altloc in (' ', 'A', '')) else 0


def _normalize_res_selection(
    chain_id: str,
    residues: Union[str, Iterable[int], Iterable[Tuple[int, str]]],
    structure
) -> set[ResidueKey]:
    """
    Normalize user input to a set of (chain, resseq, icode) tuples that actually exist in the structure.
    Supported 'residues' inputs:
      - "5-27" (inclusive)
      - [5, 6, 7, ...]
      - [(10,'A'), (11,''), ...] where icode can be '' or a letter
    We only keep residue IDs that exist in the provided chain.
    """
    model = next(structure.get_models())  # first model
    chain = model[chain_id]  # raises KeyError if not found (let it raise for clarity)

    # Build a lookup of available residues keyed by (resseq, icode->'')
    available = set()
    for res in chain.get_residues():
        hetflag, resseq, icode = res.id
        if hetflag.strip() != '':  # skip HET by default
            continue
        available.add((resseq, '' if icode == ' ' else icode))

    # Expand user-provided selection
    target = set()
    if isinstance(residues, str) and '-' in residues:
        start, end = residues.split('-', 1)
        rng = range(int(start), int(end) + 1)
        target = {(r, '') for r in rng}
    elif isinstance(residues, Iterable):
        tmp = set()
        for item in residues:
            if isinstance(item, tuple):
                resseq, icode = item
                tmp.add((int(resseq), icode or ''))
            else:
                tmp.add((int(item), ''))
        target = tmp
    else:
        raise ValueError("Unsupported residue selection format")

    # Intersect with available to avoid surprises
    keep = {(chain_id, r, i) for (r, i) in target if (r, i) in available}
    if not keep:
        raise ValueError("No matching residues found in chain for the provided selection.")
    return keep


def extract_pdb_block(
    pdb_source: Union[str, bytes, Path, IO[str]],
    chain_id: str,
    residues: Union[str, Iterable[int], Iterable[Tuple[int, str]]],
    keep_hetatm: bool = False,
    permissive: bool = True,
) -> str:
    """
    Parse a PDB and return a PDB block containing only the requested chain+residues.
    Accepts:
      - path to a .pdb
      - raw PDB text (str/bytes)
      - a file-like object (text mode)
    """
    parser = PDBParser(QUIET=True, PERMISSIVE=permissive)
    fh = _as_text_io(pdb_source)
    try:
        structure = parser.get_structure("tmpl", fh)
    finally:
        # Close only if we opened it (not for external file-like)
        try:
            if isinstance(fh, StringIO) or (hasattr(fh, "name") and hasattr(fh, "close")):
                fh.close()
        except Exception:
            pass

    keep_res = _normalize_res_selection(chain_id, residues, structure)

    io = PDBIO()
    io.set_structure(structure)
    sel = _ChainResidueSelect(chain_id=chain_id, keep_residues=keep_res, keep_hetatm=keep_hetatm)

    buf = StringIO()
    io.save(buf, select=sel)
    pdb_block = buf.getvalue()
    if not pdb_block.strip():
        raise ValueError("Selection produced an empty PDB block (check chain/residue inputs).")
    return pdb_block


def rdkit_from_pdb_block(
    pdb_block: str,
    sanitize: bool = True,
    remove_hs: bool = False,
) -> Chem.Mol:
    """
    Create an RDKit molecule from a PDB block. Coordinates preserved.
    """
    mol = Chem.MolFromPDBBlock(pdb_block, removeHs=remove_hs, sanitize=sanitize, proximityBonding=True)
    if mol is None:
        # Try a second pass without sanitize, then sanitize manually.
        mol = Chem.MolFromPDBBlock(pdb_block, removeHs=remove_hs, sanitize=False, proximityBonding=True)
        if mol is None:
            raise ValueError("RDKit failed to parse the PDB selection.")
        Chem.SanitizeMol(mol)
    return mol


def pdb_atom_index_map(mol: Chem.Mol) -> List[Dict[str, Union[int, str]]]:
    """
    Build a mapping of RDKit atom indices -> PDB residue/atom metadata.
    Useful for threading/matching: you get (chain, resseq, icode, resname, atom_name).
    """
    mapping = []
    for a in mol.GetAtoms():
        info = a.GetPDBResidueInfo()
        if info is None:
            mapping.append({"atom_idx": a.GetIdx()})
            continue
        mapping.append({
            "atom_idx": a.GetIdx(),
            "chain_id": info.GetChainId().strip(),
            "resseq": info.GetResidueNumber(),
            "icode": info.GetInsertionCode().strip(),
            "resname": info.GetResidueName().strip(),
            "atom_name": info.GetName().strip(),
            "is_hydrogen": info.GetIsHeteroAtom(),  # name is confusing: True for HETATM
        })
    return mapping


def load_template_fragment_as_rdkit(
    pdb_source: str,
    chain_id: str,
    residues: Union[str, Iterable[int], Iterable[Tuple[int, str]]],
    *,
    keep_hetatm: bool = False,
    sanitize: bool = True,
    remove_hs: bool = False,
) -> Tuple[Chem.Mol, List[Dict[str, Union[int, str]]], str]:
    """
    High-level helper: PDB -> (RDKit mol for the requested fragment, atom mapping, PDB block).
    """
    block = extract_pdb_block(
        pdb_source=pdb_source,
        chain_id=chain_id,
        residues=residues,
        keep_hetatm=keep_hetatm,
    )
    mol = rdkit_from_pdb_block(block, sanitize=sanitize, remove_hs=remove_hs)
    amap = pdb_atom_index_map(mol)
    return mol, amap, block


if __name__ == "__main__":
    import requests
    from app.prototypes import ROOT_PATH
    path2data = ROOT_PATH / "data"

    pdb_id = "1CRN"
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_source = requests.get(url).text
    # or mmCIF format:
    # url = f"https://files.rcsb.org/download/{pdb_id}.cif"

    # # write 1crn pdb file in ROOT / data 1crn.pdb
    # with open(path2data / "1crn.pdb", "w") as f:
    #     f.write(pdb_source)

    pdb_source = path2data / "1crn.pdb"
    chain = "A"
    res_sel = "23-30"

    mol, amap, block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id=chain,
        residues=res_sel,
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )

    print("Extracted PDB Block:")
    print(block)
    print("RDKit Molecule:")
    print(mol)
    print("Atom Mapping:")
    for entry in amap:
        print(entry)    