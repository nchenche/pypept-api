import json

from pathlib import Path
from typing import Callable, List, Dict, Tuple, Optional
from collections import defaultdict
import re
import warnings


from app.prototypes import ROOT_PATH

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor

# RDKit modules
from rdkit import Chem
from rdkit.Chem import MolToPDBBlock, AllChem
from rdkit.Chem.rdchem import Mol
from rdkit.Geometry import Point3D

from app.prototypes.lib import dssp

def get_molecule(biln: str) -> Mol:
    seq = Sequence(biln, db_name="pepedit", owner_id=None)
    seq = correct_pdb_atoms(seq, db_name="pepedit", owner_id=None)
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")
    romol = Chem.AddHs(romol)
    return romol


def translate_fragment_inplace(mol, frag_idx, translation):
    conf = mol.GetConformer()
    for atom_idx in frag_idx:
        pos = conf.GetAtomPosition(atom_idx)
        conf.SetAtomPosition(atom_idx, Point3D(pos.x + translation[0],
                                               pos.y + translation[1],
                                               pos.z + translation[2]))

biln_unlinked = "dA-C-R-G-R-T-E.I-C-G-M-P-K-L-V-F"
seq = Sequence(biln_unlinked, db_name="pepedit", owner_id=None)
seq = correct_pdb_atoms(seq, db_name="pepedit", owner_id=None)
mol = Molecule(seq)

mol.bondlist
mol.bonds

a0=mol.monomers[0]['m_romol']
# list atoms in a0
atoms = [i for i in a0.GetAtoms()]
at = atoms[0]

[i.GetPDBResidueInfo().GetName() for i in mol.monomers[0]['m_romol'].GetAtoms()]

romol_unlinked = get_molecule(biln_unlinked)
AllChem.EmbedMolecule(romol_unlinked)
frags_unlinked = Chem.GetMolFrags(romol_unlinked, asMols=False, sanitizeFrags=False)


translate_fragment_inplace(romol_unlinked, frags_unlinked[1], (0.0, 10.0, 0.0))
pdb_unlinked = MolToPDBBlock(romol_unlinked)



pdb_ref = ROOT_PATH / "data"
with open(pdb_ref / "frags_unlinked.pdb", "w") as f:
    f.write(pdb_unlinked)



