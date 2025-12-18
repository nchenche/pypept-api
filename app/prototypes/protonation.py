import json
from typing import Callable, Dict, Optional, Tuple

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor

# dimorphite module
from dimorphite_dl import protonate_smiles

# RDKit modules
from rdkit import Chem
from rdkit.Chem import MolToPDBBlock, rdDepictor, AllChem
from rdkit.Chem.rdchem import Mol
from rdkit.Chem.Draw import rdMolDraw2D, MolsToGridImage

from app.services.utils import modify_svg
from app.prototypes import ROOT_PATH
pdb_ref = ROOT_PATH / "data"


def write_pdb(mol, filename):
    pdb_string = Chem.MolToPDBBlock(mol)
    with open(filename, "w") as f:
        f.write(pdb_string)

class FakeMolecule:
    mol = None


# Generate the RDKit object
mode = 'local'
sequence = Sequence('A-L-H-R-E-V', db_name="pepedit", owner_id=None)
sequence = correct_pdb_atoms(sequence, db_name="pepedit", owner_id=None)

molecule = Molecule(sequence=sequence, depiction=mode)
romol = molecule.get_molecule(fmt="ROMol")

smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

# Protonate the molecule using Dimorphite-DL
protonated_smiles = protonate_smiles(smiles, ph_min=7.4, ph_max=7.4, precision=0.0)
protonated_smiles = protonated_smiles[0] if protonated_smiles else smiles

# Protonated molecule for drawing
protonated_romol = Chem.MolFromSmiles(protonated_smiles)

fake_mol = FakeMolecule()
fake_mol.mol = protonated_romol

# Compute 2D coordinates
if mode == 'rdkit':
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(protonated_romol, clearConfs=True)

if mode =='local':
    AllChem.Compute2DCoords(protonated_romol, clearConfs=True)
    Chem.AssignAtomChiralTagsFromStructure(protonated_romol)
    Molecule._Molecule__fixDihedrals(fake_mol)

# Map atom indices from original to protonated molecule
orig_noH = Chem.RemoveHs(romol)
prot_noH = Chem.RemoveHs(protonated_romol)

match = prot_noH.GetSubstructMatch(orig_noH)  # tuple of indices in prot_noH
if not match:
    raise ValueError("Could not map original molecule to protonated molecule")

# Map original heavy-atom index -> protonated heavy-atom index
orig_to_prot = {orig_idx: prot_idx for orig_idx, prot_idx in enumerate(match)}

# Mapping of atom indices to residue names
residue_from_atom = {}
for atom in romol.GetAtoms():
    idx = atom.GetIdx()
    if atom.HasProp("resname"):
        res = atom.GetProp("resname")
        residue_from_atom[idx] = res


# First, heavy atoms (direct mapping)
residue_from_atom_prot = {}
for orig_idx, prot_idx in orig_to_prot.items():
    if orig_idx in residue_from_atom:
        residue_from_atom_prot[prot_idx] = residue_from_atom[orig_idx]

# Then, hydrogens: assign residue of their heavy-atom neighbor
for atom in protonated_romol.GetAtoms():
    if atom.GetAtomicNum() == 1:  # hydrogen
        neighbors = [n for n in atom.GetNeighbors() if n.GetAtomicNum() != 1]
        if not neighbors:
            continue
        heavy = neighbors[0]
        heavy_idx = heavy.GetIdx()
        if heavy_idx in residue_from_atom_prot:
            residue_from_atom_prot[atom.GetIdx()] = residue_from_atom_prot[heavy_idx]


attachment_idx_prot = {}
for key, idx in molecule.attachment_idx.items():    
    if int(idx) in orig_to_prot:
        new_idx = str(orig_to_prot[int(idx)])
    attachment_idx_prot[key] = new_idx


# Draw molecule in svg format using rdkit rdMolDraw2D
drawer = rdMolDraw2D.MolDraw2DSVG(400, 400)
drawer_options = drawer.drawOptions()
drawer_options.addAtomIndices = False
drawer_options.addBondIndices = False
drawer_options.comicMode = False

svg = MolsToGridImage(
    [protonated_romol],
    useSVG=True,
    molsPerRow=1,
    subImgSize=(400, 400),
    drawOptions=drawer_options,
)

with open( pdb_ref / "protonated_molecule.svg", "w") as f:
    f.write(svg)


svg = modify_svg(
    svg_content=svg,
    residue_from_atom=residue_from_atom_prot,
    all_attachment_atom_indices=attachment_idx_prot,
    bounds_data=molecule.bonds,
)

with open( pdb_ref / "protonated_molecule_labeled.svg", "w") as f:
    f.write(svg)
