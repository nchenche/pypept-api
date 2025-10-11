from pathlib import Path
from typing import List, Dict, Tuple, Optional
from collections import defaultdict
import re
import warnings

from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS
from rdkit.Chem import MolToPDBBlock

from app.services.monomers_service import list_monomers
from app.prototypes import ROOT_PATH

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor


def generate_conformer(
    romol,
    pdb_ref: str | Path,
):
    """
    Generate a conformer for a modified peptide (BILN input) with coordinates based on a reference
    canonical peptide (PDB input, e.g. generated with AlphaFold).

    This function aligns a modified peptide structure to a reference canonical peptide
    by finding common substructures and transferring coordinates.

    :param romol: RDKit molecular object from pypept BILN sequence
    :type romol: pyPept.molecule
    :param pdb_ref: Path to the reference PDB file for the canonical peptide
    :type pdb_ref: str|Path
    :param generate_pdb: Flag to generate or not a PDB file
    :param generatePDB: bool
    :param output_name: Name of the PDB file generated. A default value is provided
    :type output_name: str

    :return: RDKit mol object with the conformer following SS restraints and correct atom names
    """

    # Add explicit hydrogens to BILN related Molecule instance
    romol = Chem.AddHs(romol)
    Conformer.fix_hydrogen_atom_names(romol)

    # Create a copy of the molecule to avoid modifying the original
    romol_copy = romol

    # Generate 3D coordinates with a fixed random seed for reproducibility and UFF optimization
    AllChem.EmbedMolecule(romol_copy, randomSeed=0xF00D)
    AllChem.UFFOptimizeMolecule(romol_copy)

    # Generate molecule instance from reference PDB file
    # This will be used to extract coordinates for the common substructure
    mol_from_pdb = Chem.MolFromPDBFile(pdb_ref, removeHs=False, sanitize=True)
    # Add hydrogens while preserving existing coordinates
    mol_from_pdb = Chem.AddHs(mol_from_pdb, addCoords=True)
    # Fix hydrogen naming to match conventions
    Conformer.fix_hydrogen_atom_names(mol_from_pdb)

    # This finds the largest shared structural pattern between both molecules
    mcs_match = rdFMCS.FindMCS(
        [romol_copy, mol_from_pdb],
        completeRingsOnly=True,  # Only match complete ring systems
        ringMatchesRingOnly=True,  # Rings can only match other rings
        matchValences=True,  # Atoms must have same valence
        matchChiralTag=False,  # Atoms must have same chirality
        timeout=10,  # 10 second timeout
    )

    # Convert the MCS result to a searchable pattern
    pattern_matched = Chem.MolFromSmarts(mcs_match.smartsString)

    # Get which atoms in each molecule match the common substructure
    match_in_romol = romol_copy.GetSubstructMatch(
        pattern_matched
    )  # Modified peptide atoms
    match_in_pdb = mol_from_pdb.GetSubstructMatch(
        pattern_matched
    )  # Reference peptide atoms

    # Build a dictionary mapping atom indices from romol to pdb reference structure
    cmap = {
        match_in_romol[i]: mol_from_pdb.GetConformer().GetAtomPosition(match_in_pdb[i])
        for i in range(len(match_in_pdb))
    }
    print(len(cmap), "atoms mapped between modified and canonical peptide")

    # This says: "atom i in romol should be at the same position as
    # the corresponding atom in the reference structure"

    # Generate final conformer with constrained coordinates from reference
    try:
        # Re-embed the molecule using the coordinate constraints from reference
        AllChem.EmbedMolecule(
            romol_copy,
            randomSeed=0xF00D,  # Same random seed for reproducibility
            coordMap=cmap,  # Use reference coordinates for matched atoms
            useRandomCoords=True,  # Use random coords for non-matched atoms
        )
        pdb_mol = Chem.MolToPDBBlock(romol_copy)
    except FileExistsError:
        warnings.warn("Failed to generate the conformer in RDKit")
        exit(1)

    return pdb_mol, cmap


def map_biln_to_pdb(
    romol,
    pdb_ref: str | Path,
    *,
    method: str = "constrained",  # "constrained" or "embed"
    use_tethers: bool = True,
    local_it: int = 200,
    random_seed: int = 0xF00D,
):
    """
    Generate a conformer for a modified peptide with coordinates based on a reference PDB.

    method:
      - "constrained": use AllChem.ConstrainedEmbed with a core (reference) mapping
      - "embed":       use ETKDG + coordMap into AllChem.EmbedMolecule
    """
    # ETKDG base params
    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    params.useRandomCoords = True
    params.pruneRmsThresh = -1.0
    params.numThreads = 0
    params.enforceChirality = True
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True

    # Add explicit hydrogens to BILN related Molecule instance
    romol = Chem.AddHs(romol)
    Conformer.fix_hydrogen_atom_names(romol)

    # Work on a copy
    romol_copy = Chem.Mol(romol)

    # Initial quick 3D (useful for fallback/coordMap method)
    AllChem.EmbedMolecule(romol_copy, params)
    AllChem.UFFOptimizeMolecule(romol_copy)

    # Load reference (core) with coords
    mol_from_pdb = Chem.MolFromPDBFile(pdb_ref, removeHs=False, sanitize=True)
    mol_from_pdb = Chem.AddHs(mol_from_pdb, addCoords=True)
    Conformer.fix_hydrogen_atom_names(mol_from_pdb)

    # MCS to get shared core
    mcs_match = rdFMCS.FindMCS(
        [romol_copy, mol_from_pdb],
        completeRingsOnly=True,
        ringMatchesRingOnly=True,
        matchValences=True,
        matchChiralTag=True,
        timeout=10,
    )
    if not mcs_match or not mcs_match.smartsString:
        warnings.warn("No MCS found; falling back to plain ETKDG")
        # plain ETKDG already done; return as-is
        return Chem.MolToPDBBlock(romol_copy), {}

    pattern_matched = Chem.MolFromSmarts(mcs_match.smartsString)
    match_in_romol = romol_copy.GetSubstructMatch(pattern_matched)
    match_in_pdb = mol_from_pdb.GetSubstructMatch(pattern_matched)

    if not match_in_romol or not match_in_pdb:
        warnings.warn("No substructure matches; falling back to plain ETKDG")
        return Chem.MolToPDBBlock(romol_copy), {}

    # coordMap for EmbedMolecule route
    cmap = {
        match_in_romol[i]: mol_from_pdb.GetConformer().GetAtomPosition(match_in_pdb[i])
        for i in range(len(match_in_pdb))
    }

    # atomMap for ConstrainedEmbed: list of (molIdx, coreIdx) pairs
    atom_map_pairs = [
        (match_in_romol[i], match_in_pdb[i]) for i in range(len(match_in_pdb))
    ]

    conf_ids = AllChem.EmbedMultipleConfs(romol_copy, numConfs=1, coordMap=cmap)

    try:
        if method.lower() == "constrained" and atom_map_pairs:
            # Constrained embedding against the reference core
            AllChem.ConstrainedEmbed(
                romol_copy,
                mol_from_pdb,
                atomMap=atom_map_pairs,
                # randomseed=random_seed,
                # useTethers=use_tethers,
                coreConfId=0,
                # localItCount=local_it,
                # maxAttempts=30,                   # enable if you see occasional failures
                # ignoreSmoothingFailures=True,     # enable to be more permissive
            )
            # Optionally a very light minimization (keeps tethers influence):
            # AllChem.UFFOptimizeMolecule(romol_copy, maxIters=200)
        else:
            # Use ETKDG + coordMap constraints
            params.SetCoordMap(cmap)
            AllChem.EmbedMolecule(romol_copy, params)
            AllChem.UFFOptimizeMolecule(romol_copy)
    except (ValueError, RuntimeError) as e:
        warnings.warn(
            f"Embedding failed with method '{method}', falling back to ETKDG coordMap. Reason: {e}"
        )
        try:
            params.SetCoordMap(cmap)
            AllChem.EmbedMolecule(romol_copy, params)
            AllChem.UFFOptimizeMolecule(romol_copy)
        except (ValueError, RuntimeError) as e2:
            warnings.warn(
                f"Fallback embedding failed, returning initial ETKDG result. Reason: {e2}"
            )

    pdb_mol = Chem.MolToPDBBlock(romol_copy)
    return pdb_mol, cmap


def main(biln: str, pdb_ref: str) -> Tuple[str, Dict]:
    """
    Main function to generate a conformer for a modified peptide (BILN input) with coordinates based on a reference
    canonical peptide.

    :param biln: BILN sequence of the modified peptide
    :type biln: str
    :param pdb_ref: Path to the reference PDB file for the canonical peptide
    :type pdb_ref: str

    :return: Tuple with the PDB string of the modified peptide and a dictionary with the mapping of residues
             between the modified and canonical peptide
    :rtype: Tuple[str, Dict]
    """
    seq = Sequence(biln)
    seq = correct_pdb_atoms(seq)

    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")

    return map_biln_to_pdb(romol=romol, pdb_ref=pdb_ref)


if __name__ == "__main__":
    pdb_ref = ROOT_PATH / "data" / "cluster_1_6be7.pdb"
    pdb_ref = ROOT_PATH / "data" / "6be7_from_pepedit.pdb"

    # Example BILN sequence with modifications
    biln = "D(1,1)-D-P-T-dP-dR-Q-dQ(1,2)"
    biln = "D-D-P-T-dP-dR-Q-dQ"
    biln = "T"



    # pdb_string, mapping = main(biln=biln, pdb_ref=pdb_ref)

    seq = Sequence(biln)
    seq = correct_pdb_atoms(seq)

    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")
    
    # Add explicit hydrogens to BILN related Molecule instance
    romol = Chem.AddHs(romol)
    Conformer.fix_hydrogen_atom_names(romol)
    smarts = Chem.MolToSmarts(romol)

    # Create a copy of the molecule to avoid modifying the original
    romol_copy = romol

    # Generate 3D coordinates with a fixed random seed for reproducibility and UFF optimization
    AllChem.EmbedMolecule(romol_copy, randomSeed=0xF00D)

    # Generate molecule instance from reference PDB file
    # This will be used to extract coordinates for the common substructure
    mol_from_pdb = Chem.MolFromPDBFile(pdb_ref, removeHs=False, sanitize=True)
    # Add hydrogens while preserving existing coordinates
    mol_from_pdb = Chem.AddHs(mol_from_pdb, addCoords=True)
    # Fix hydrogen naming to match conventions
    Conformer.fix_hydrogen_atom_names(mol_from_pdb)

    # This finds the largest shared structural pattern between both molecules
    mcs_match = rdFMCS.FindMCS(
        [romol_copy, mol_from_pdb],
        # completeRingsOnly=True,  # Only match complete ring systems
        # ringMatchesRingOnly=True,  # Rings can only match other rings
        # matchValences=False,  # Atoms must have same valence
        # matchChiralTag=True,  # Atoms must have same chirality
        # timeout=10,  # 10 second timeout
        # maximizeBonds=True,
        seedSmarts=smarts
    )

    # Convert the MCS result to a searchable pattern
    pattern_matched = Chem.MolFromSmarts(mcs_match.smartsString)

    # Get which atoms in each molecule match the common substructure
    match_in_romol = romol_copy.GetSubstructMatch(
        pattern_matched
    )  # Modified peptide atoms
    match_in_pdb = mol_from_pdb.GetSubstructMatch(
        pattern_matched
    )  # Reference peptide atoms

    # Build a dictionary mapping atom indices from romol to pdb reference structure
    cmap = {
        match_in_romol[i]: mol_from_pdb.GetConformer().GetAtomPosition(match_in_pdb[i])
        for i in range(len(match_in_pdb))
    }

    # atomMap for ConstrainedEmbed: list of (molIdx, coreIdx) pairs
    atom_map_pairs = [ (match_in_romol[i], match_in_pdb[i]) for i in range(len(match_in_pdb)) ]
    cleaned_atom_map_pairs = [ pair for pair in atom_map_pairs if pair[1] <= 68 ]  # 68 is last atom index in 6be7

    cleaned_cmap = { k:v for k,v in cmap.items() if k in [ p[0] for p in cleaned_atom_map_pairs ] }

    print(len(cmap), "atoms mapped between modified and canonical peptide")
    print(len(cleaned_cmap), "atoms mapped between modified and canonical peptide after cleaning")


    for mol_id, atom_pdb in cmap.items():
        print(mol_id, (atom_pdb.x, atom_pdb.y, atom_pdb.z))

    for mol_id, atom_pdb in cleaned_cmap.items():
        print(mol_id, (atom_pdb.x, atom_pdb.y, atom_pdb.z))


    mol_from_pdb = Chem.MolFromPDBFile(pdb_ref, removeHs=False, sanitize=True)
    mol_from_pdb = Chem.AddHs(mol_from_pdb, addCoords=True)
    Conformer.fix_hydrogen_atom_names(mol_from_pdb)

    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    params.useRandomCoords = True  
    params.pruneRmsThresh = -1.0
    params.numThreads = 0
    params.enforceChirality = True
    params.SetCoordMap(cleaned_cmap)
    AllChem.EmbedMolecule(romol_copy, params)
    AllChem.UFFOptimizeMolecule(romol_copy)

    pdb_mol = Chem.MolToPDBBlock(romol_copy)

    with open(ROOT_PATH / "data" / "test_output.pdb", "w") as f:
        f.write(pdb_mol)
