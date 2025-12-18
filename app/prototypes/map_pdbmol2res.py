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


def print_failure_causes(counts):
    for i,k in enumerate(rdDistGeom.EmbedFailureCauses.names):
        print(k, counts[i])
    # in v2022.03.1 two names are missing from `rdDistGeom.EmbedFailureCauses`:
    
    # print('LINEAR_DOUBLE_BOND',counts[i+1])  # wrong count index    
    # print('BAD_DOUBLE_BOND_STEREO',counts[i+2])    

def get_rms(mol, mol_ref, match_mol, match_ref):
    import math
    delta2 = 0.0
    for mi,newmi in zip(match_mol,match_ref):
        d = (mol.GetConformer().GetAtomPosition(mi) - mol_ref.GetConformer().GetAtomPosition(newmi)).LengthSq()
        delta2 += d
    print('aligned core RMSD:',math.sqrt(delta2/len(match_mol)))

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
    seq = Sequence(biln, db_name="pepedit", owner_id=None)
    seq = correct_pdb_atoms(seq, db_name="pepedit", owner_id=None)

    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")

    return map_biln_to_pdb(romol=romol, pdb_ref=pdb_ref)


def constrained_embed_from_core(
    romol_copy: Chem.Mol,
    core_with_coords: Chem.Mol,
    atom_map_pairs: List[Tuple[int, int]],
    random_seed: int = 0xF00D,
    coord_map: Dict[int, Chem.rdGeometry.Point3D] = None
) -> Chem.Mol:
    """
    Try constrained embedding against a cyclic (or linear) core.
    Falls back to ETKDG+coordMap if needed.
    """
    # 1) Preferred: ConstrainedEmbed with soft tethers
    try:
        res = AllChem.ConstrainedEmbed(
            romol_copy,
            core_with_coords,
            # atomMap=atom_map_pairs,
            coordMap=coord_map,
            # useTethers=True,
            randomseed=random_seed,
            coreConfId=0,
            localItCount=200,
            ignoreSmoothingFailures=True,
        )
        # Light relax to remove minor clashes
        AllChem.UFFOptimizeMolecule(res, maxIters=200)
        return res
    except Exception as e:
        warnings.warn(f"ConstrainedEmbed failed, falling back to coordMap. Reason: {e}")

    # 2) Fallback: ETKDG + coordMap
    cmap = {mol_idx: core_with_coords.GetConformer().GetAtomPosition(core_idx)
            for mol_idx, core_idx in atom_map_pairs}
    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    params.useRandomCoords = True
    params.pruneRmsThresh = -1.0
    params.numThreads = 0
    params.enforceChirality = True
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.SetCoordMap(cmap)

    cid = AllChem.EmbedMolecule(romol_copy, params)
    if cid >= 0:
        AllChem.UFFOptimizeMolecule(romol_copy, maxIters=500)
        return romol_copy

    # 3) Last resort: directly set mapped coordinates and add a conformer
    warnings.warn("ETKDG+coordMap failed; setting mapped coords directly.")
    conf = Chem.Conformer(romol_copy.GetNumAtoms())
    # initialize to origin
    for i in range(romol_copy.GetNumAtoms()):
        conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(0.0, 0.0, 0.0))
    # fill mapped atoms
    core_conf = core_with_coords.GetConformer()
    for mol_idx, core_idx in atom_map_pairs:
        conf.SetAtomPosition(mol_idx, core_conf.GetAtomPosition(core_idx))
    romol_copy.RemoveAllConformers()
    romol_copy.AddConformer(conf, assignId=True)
    # try:
    #     AllChem.UFFOptimizeMolecule(romol_copy, maxIters=500)
    # except Exception:
    #     pass
    
    # Rigid alignment onto the core using the mapped atoms
    try:
        if romol_copy.GetNumConformers() and core_with_coords.GetNumConformers():
            rms = AllChem.AlignMol(romol_copy, core_with_coords, atomMap=atom_map_pairs)
            print(f"Rigid alignment RMS (last-resort): {rms:.3f}")
    except Exception as e:
        warnings.warn(f"AlignMol failed after last-resort placement: {e}")

    return romol_copy


def prepare_molecules(biln: str, pdb_ref: str) -> Tuple[Chem.Mol, Chem.Mol, str]:
    seq = Sequence(biln, db_name="pepedit", owner_id=None)
    seq = correct_pdb_atoms(seq, db_name="pepedit", owner_id=None)

    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")        
    romol = Chem.RemoveHs(romol)
    smarts = Chem.MolToSmarts(romol)

    # Create a copy of the molecule to avoid modifying the original
    romol_copy = romol

    # Generate 3D coordinates with a fixed random seed for reproducibility and UFF optimization
    AllChem.EmbedMolecule(romol_copy, randomSeed=0xF00D)

    # Generate molecule instance from reference PDB file
    mol_from_pdb = Chem.MolFromPDBFile(pdb_ref, removeHs=True, sanitize=True, proximityBonding=True)
    mol_from_pdb = Chem.RemoveHs(mol_from_pdb)
    
    return romol_copy, mol_from_pdb, smarts


def compute_mcs_match(romol_copy: Chem.Mol, mol_from_pdb: Chem.Mol, smarts: str):
    # This finds the largest shared structural pattern between both molecules
    mcs_match = rdFMCS.FindMCS(
        [romol_copy, mol_from_pdb],
        # completeRingsOnly=True,  # Only match complete ring systems
        # ringMatchesRingOnly=True,  # Rings can only match other rings
        # matchValences=True,  # Atoms must have same valence
        # matchChiralTag=True,  # Atoms must have same chirality
        # # timeout=10,  # 10 second timeout
        maximizeBonds=False,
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
    # cleaned_atom_map_pairs = [ pair for pair in atom_map_pairs if pair[1] <= 68 ]  # 68 is last atom index in 6be7
    # cleaned_cmap = { k:v for k,v in cmap.items() if k in [ p[0] for p in cleaned_atom_map_pairs ] }
    
    return cmap, match_in_romol, match_in_pdb, atom_map_pairs #, cleaned_cmap, cleaned_atom_map_pairs


def generate_constrained_conformer(
    romol_copy: Chem.Mol,
    cmap: Dict[int, Chem.rdGeometry.Point3D],
    algorithm: Callable = AllChem.ETKDGv3,
):
    params = algorithm()
    params.randomSeed = 0xF00D
    params.useRandomCoords = True  
    params.pruneRmsThresh = -1.0
    params.numThreads = 0
    params.enforceChirality = True
    params.SetCoordMap(cmap)
    # params.optimizerForceTol = 1.0
    # params.boundsMatForceScaling = 10.0
    params.trackFailures = True
    params.verbose = True
    # params.useMacrocycle14config = True
    params.useMacrocycleTorsions = True
    cid = AllChem.EmbedMolecule(romol_copy, params)
    if cid < 0:
        print("Embedding failed")
        print_failure_causes(params.GetFailureCounts())
    else:
        print("Embedding succeeded")
        # AllChem.UFFOptimizeMolecule(romol_copy)        
    
    return romol_copy


# def count_atoms(mol: Chem.Mol) -> Dict[str, int]:
#     atom_counts = defaultdict(int)
#     for atom in mol.GetAtoms():
#         atom_counts[atom.GetSymbol()] += 1
#     return dict(atom_counts)


if __name__ == "__main__":
    pdb_ref = ROOT_PATH / "data" / "cluster_1_6be7.pdb"
    # pdb_ref = ROOT_PATH / "data" / "6be7_from_pepedit.pdb"
    
    

    # Example BILN sequence with modifications
    biln = "D(1,1)-D-P-T-dP-dR-Q-dQ(1,2)"
    # biln = "D-D-P-T-dP-dR-Q-dQ"
    # biln = "D-P-T-dP-dR-Q-dQ"

    # Generate conformer using the main function
    romol_copy, mol_from_pdb, smarts = prepare_molecules(biln=biln, pdb_ref=pdb_ref)
    atoms_in_biln = romol_copy.GetNumAtoms()
    atoms_in_pdb = mol_from_pdb.GetNumAtoms()
    print("BILN molecule atom counts:", atoms_in_biln)
    print("PDB molecule atom counts:", atoms_in_pdb)

    # Compute MCS match and mappings
    cmap, match_in_romol, match_in_pdb, atom_map_pairs = compute_mcs_match(romol_copy, mol_from_pdb, smarts)
    print(f"{len(cmap)} / {atoms_in_pdb} atoms mapped between molecule and reference template")

    # for mol_id, atom_pdb in cmap.items():
    #     print(f"{mol_id}: {atom_pdb.x}, {atom_pdb.y}, {atom_pdb.z}")

    # Use constrained embedding with tethers and robust fallbacks
    romol_constrained = constrained_embed_from_core(romol_copy, mol_from_pdb, atom_map_pairs, coord_map=cmap)

    # Guarded RMS computation
    if romol_constrained.GetNumConformers() and mol_from_pdb.GetNumConformers():
        get_rms(romol_constrained, mol_from_pdb, match_in_romol, match_in_pdb)
    else:
        warnings.warn("No conformer present after embedding; skipping RMS.")

    pdb_mol = Chem.MolToPDBBlock(romol_constrained)
    with open(ROOT_PATH / "data" / "test_output.pdb", "w") as f:
        f.write(pdb_mol)


    # # Generate final conformer with constrained coordinates from reference
    # romol_constrained = generate_constrained_conformer(romol_copy, cmap, algorithm=AllChem.KDG)        
    # get_rms(romol_constrained, mol_from_pdb, match_in_romol, match_in_pdb)

    # pdb_mol = Chem.MolToPDBBlock(romol_constrained)

    # with open(ROOT_PATH / "data" / "test_output.pdb", "w") as f:
    #     f.write(pdb_mol)
