from pathlib import Path
from typing import Callable, List, Dict, Tuple, Optional
from collections import defaultdict
import re
import warnings

from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, rdDistGeom
from rdkit.Chem import MolToPDBBlock

from app.services.monomers_service import list_monomers
from app.prototypes import ROOT_PATH

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor


biln = "A-C-G-I-E-N"
sequence = Sequence(biln)
sequence = correct_pdb_atoms(sequence)
molecule = Molecule(sequence)
# molecule <pypeptdb.core.molecule.Molecule object at 0x7da13a2c96c0>


for atom in molecule.mol.GetAtoms():
    pdb_info = atom.GetPDBResidueInfo()
    atom_name = pdb_info.GetName() if pdb_info else "Unknown"
    resname = pdb_info.GetResidueName() if pdb_info else "Unknown"
    resid = pdb_info.GetResidueNumber() if pdb_info else "Unknown"
    print(f"Atom: {atom_name}, Residue Name: {resname}, Residue ID: {resid}")

