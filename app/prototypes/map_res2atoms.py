from pathlib import Path
from typing import Callable, List, Dict, Tuple, Optional
from collections import defaultdict
import re
import warnings

from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, rdDistGeom
from rdkit.Chem import MolToPDBBlock
from rdkit.Chem.rdchem import AtomPDBResidueInfo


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


# ...existing code...

def _heavy_index_lists(mol: Chem.Mol) -> List[int]:
    # indices of heavy atoms in the original molecule order
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]

def _copy_resinfo_fields(dst_atom: Chem.Atom, src_info: AtomPDBResidueInfo):
    # Create or reuse dst AtomPDBResidueInfo and copy key fields
    info = dst_atom.GetPDBResidueInfo()
    if info is None:
        info = AtomPDBResidueInfo()
    # Copy residue metadata
    info.SetResidueName(src_info.GetResidueName())
    info.SetResidueNumber(src_info.GetResidueNumber())
    info.SetChainId(src_info.GetChainId())
    info.SetInsertionCode(src_info.GetInsertionCode())
    info.SetIsHeteroAtom(src_info.GetIsHeteroAtom())
    # Preserve atom name if present in dst, else copy src name
    if not info.GetName() and src_info.GetName():
        info.SetName(src_info.GetName())
    dst_atom.SetMonomerInfo(info)

def build_heavy_atom_mapping_by_mcs(ref_mol: Chem.Mol, tgt_mol: Chem.Mol) -> List[Tuple[int,int]]:
    """
    Return mapping pairs of (refHeavyIdx, tgtHeavyIdx) using MCS on heavy-only copies.
    """
    # Heavy-only copies
    refH = Chem.RemoveHs(ref_mol)
    tgtH = Chem.RemoveHs(tgt_mol)
    smarts_ref = Chem.MolToSmarts(refH)

    # MCS with strict chemistry; relax if needed
    mcs = rdFMCS.FindMCS(
        [refH, tgtH],
        # ringMatchesRingOnly=True,
        # completeRingsOnly=True,
        # matchValences=True,
        matchChiralTag=False,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrder,
        maximizeBonds=False,
        timeout=10,
        seedSmarts=smarts_ref
    )
    if not mcs or not mcs.smartsString:
        # Relax constraints if needed
        mcs = rdFMCS.FindMCS(
            [refH, tgtH],
            ringMatchesRingOnly=False,
            completeRingsOnly=False,
            matchValences=False,
            matchChiralTag=False,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            timeout=10,
            maximizeBonds=False,
            seedSmarts=smarts_ref
        )
        if not mcs or not mcs.smartsString:
            return []

    patt = Chem.MolFromSmarts(mcs.smartsString)
    ref_match = refH.GetSubstructMatch(patt)
    tgt_match = tgtH.GetSubstructMatch(patt)
    if not ref_match or not tgt_match:
        return []

    # Map pattern atom order -> indices in each mol
    # These are in heavy-atom index space
    pairs = list(zip(ref_match, tgt_match))
    return pairs

def transfer_residues_from_reference(ref_mol: Chem.Mol, tgt_mol: Chem.Mol) -> Chem.Mol:
    """
    Copy residue annotations from ref_mol to tgt_mol using an atom mapping.
    Returns a new molecule with updated AtomPDBResidueInfo.
    """
    out = Chem.Mol(tgt_mol)  # copy
    # Compute mapping in heavy-atom index space
    heavy_pairs = build_heavy_atom_mapping_by_mcs(ref_mol, tgt_mol)
    if not heavy_pairs:
        warnings.warn("Could not compute atom mapping; no residue transfer performed.")
        return out

    # Build lookup: heavy copy index -> original index
    ref_heavy_idx = _heavy_index_lists(ref_mol)
    tgt_heavy_idx = _heavy_index_lists(out)

    # Transfer residue info for mapped heavy atoms
    for refH_idx, tgtH_idx in heavy_pairs:
        if refH_idx >= len(ref_heavy_idx) or tgtH_idx >= len(tgt_heavy_idx):
            continue
        ref_orig_idx = ref_heavy_idx[refH_idx]
        tgt_orig_idx = tgt_heavy_idx[tgtH_idx]

        ref_atom = ref_mol.GetAtomWithIdx(ref_orig_idx)
        tgt_atom = out.GetAtomWithIdx(tgt_orig_idx)
        ref_info = ref_atom.GetPDBResidueInfo()
        if ref_info is None:
            # nothing to copy
            continue
        _copy_resinfo_fields(tgt_atom, ref_info)

    # Propagate residue info to hydrogens in target (from their bonded heavy atom)
    for a in out.GetAtoms():
        if a.GetAtomicNum() == 1:
            if a.GetPDBResidueInfo() is not None:
                continue
            nbrs = [n for n in a.GetNeighbors() if n.GetAtomicNum() != 1]
            if not nbrs:
                continue
            donor = nbrs[0]
            dinfo = donor.GetPDBResidueInfo()
            if dinfo is None:
                continue
            # Copy donor residue info to hydrogen; set atom name if missing
            info = AtomPDBResidueInfo()
            info.SetResidueName(dinfo.GetResidueName())
            info.SetResidueNumber(dinfo.GetResidueNumber())
            info.SetChainId(dinfo.GetChainId())
            info.SetInsertionCode(dinfo.GetInsertionCode())
            info.SetIsHeteroAtom(dinfo.GetIsHeteroAtom())
            if not info.GetName():
                info.SetName(a.GetSymbol().rjust(4))
            a.SetMonomerInfo(info)

    return out

def reannotate_pdb_from_reference(ref_pdb_path: Path | str, tgt_pdb_path: Path | str, out_path: Path | str):
    ref = Chem.MolFromPDBFile(str(ref_pdb_path), removeHs=False, sanitize=True)
    tgt = Chem.MolFromPDBFile(str(tgt_pdb_path), removeHs=False, sanitize=True)
    if ref is None or tgt is None:
        raise ValueError("Failed to read one of the PDB files.")
    # Transfer residue annotations
    tgt_annot = transfer_residues_from_reference(ref, tgt)
    pdb_block = Chem.MolToPDBBlock(tgt_annot)
    with open(out_path, "w") as f:
        f.write(pdb_block)

if __name__ == "__main__":
    # Example usage
    ref_pdb = ROOT_PATH / "data" / "6be7_from_pepedit.pdb"      # has residue info
    tgt_pdb = ROOT_PATH / "data" / "cluster_1_6be7.pdb"          # missing residue info
    out_pdb = ROOT_PATH / "data" / "cluster_1_6be7_annot.pdb"
    reannotate_pdb_from_reference(ref_pdb, tgt_pdb, out_pdb)
    print(f"Wrote: {out_pdb}")
