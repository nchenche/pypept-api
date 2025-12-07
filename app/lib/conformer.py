import click
import matplotlib.pyplot as plt
from pathlib import Path
from dataclasses import dataclass
from datetime import datetime
from typing import List, Dict, Tuple, Optional, Set
import random
from rdkit import Chem, DistanceGeometry
from rdkit.Chem import AllChem, rdMolTransforms, rdFMCS, rdDistGeom
from rdkit.Chem.rdForceFieldHelpers import UFFGetMoleculeForceField
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D
import numpy as np
import math
import time
from copy import deepcopy
import requests
from itertools import chain as chain_ittertools
from itertools import combinations
import string

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.conformer import Conformer
from app.prototypes import ROOT_PATH
from app.prototypes.lib.pdb_template import load_template_fragment_as_rdkit
from app.prototypes.map_pdbmol2res import compute_mcs_match

from dimorphite_dl import protonate_smiles

pdb_ref = ROOT_PATH / "data"


def get_molecule(biln: str) -> Chem.Mol:
    seq = Sequence(biln)
    seq = correct_pdb_atoms(seq)
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")
    # romol = Chem.AddHs(romol)
    Conformer.fix_hydrogen_atom_names(romol)
    return romol, mol, seq

def write_pdb(mol, filename):
    pdb_string = Chem.MolToPDBBlock(mol)
    with open(filename, "w") as f:
        f.write(pdb_string)



# ---- targets (in degrees) ----
PHI_PSI = {
    "H": (-60,  -45),   # helix
    "E": (-135,  135),  # beta
    "L": (-180,  180),  # extended coil
    "-": (None,  None), # coil -> no φ/ψ target
}

OMEGA_TARGET = 180      # trans peptide bond
OMEGA_HALF_WIDTH = 15   # degrees


def _add_torsion_window(ff, i,j,k,l, target_deg, half_width_deg, is_relative=False, force=80.0, use_mmff=False):
    lo = np.deg2rad(target_deg - half_width_deg)
    hi = np.deg2rad(target_deg + half_width_deg)
    if use_mmff:
        ff.MMFFAddTorsionConstraint(int(i),int(j),int(k),int(l), is_relative, lo, hi, force)
    else:
        ff.UFFAddTorsionConstraint (int(i),int(j),int(k),int(l), is_relative, lo, hi, force)

def _add_distance_window(ff, i,j, target, half_width=0.2, is_relative=False, force=150.0, use_mmff=False):
    lo = target - half_width
    hi = target + half_width
    if use_mmff:
        ff.MMFFAddDistanceConstraint(int(i), int(j), is_relative, lo, hi, force)
    else:
        ff.UFFAddDistanceConstraint (int(i), int(j), is_relative, lo, hi, force)

# ---- backbone index collection (customize this for your ROMol) ----
def collect_backbone_map(mol):
    """
    Return a list of per-residue dicts: [{'N':iN,'CA':iCA,'C':iC,'O':iO}, ...]
    You should REPLACE this with a version that uses your residue identifiers,
    e.g. atom.GetPDBResidueInfo().GetResidueNumber() or pyPept props.
    """
    residues = []

    # heuristic: find all CA atoms that have both an attached N and a C(=O)
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C": continue
        if a.GetDegree() < 2: continue
        if a.GetFormalCharge()!=0: continue
        # look for 'CA' by neighbor pattern: one N (peptide N), one C (carbonyl C), one sidechain C/N/O...
        nbr_syms = [n.GetSymbol() for n in a.GetNeighbors()]
        if nbr_syms.count("N")>=1 and nbr_syms.count("C")>=1:
            pdb_info = a.GetPDBResidueInfo()
            # print(f"Atom {pdb_info.GetName()} of Residue {pdb_info.GetResidueName()} {pdb_info.GetResidueNumber()}:")
            # try to identify N and C neighbors
            N_idx = None; C_idx = None; O_idx = None
            for n in a.GetNeighbors():
                if n.GetSymbol()=="N": N_idx = n.GetIdx()
                if n.GetSymbol()=="C":
                    # check if this C has a double-bonded O
                    hasO = any(b.GetOtherAtomIdx(n.GetIdx())==o.GetIdx() and b.GetBondType().name=="DOUBLE"
                                for b in mol.GetAtomWithIdx(n.GetIdx()).GetBonds()
                                for o in mol.GetAtomWithIdx(n.GetIdx()).GetNeighbors() if o.GetSymbol()=="O")
                    if hasO: C_idx = n.GetIdx()
            if N_idx is None or C_idx is None:
                continue
            # find O of C=O
            O_idx = None
            carbonyl = mol.GetAtomWithIdx(C_idx)
            for o in carbonyl.GetNeighbors():
                if o.GetSymbol()=="O":
                    # assume the double-bond O
                    O_idx = o.GetIdx()
                    break

            print(f"Atom {pdb_info.GetName()} - Residue {pdb_info.GetResidueName()} {pdb_info.GetResidueNumber()} - EValence {a.GetExplicitValence()} - IValence {a.GetImplicitValence()} - Degree {a.GetDegree()}")
            residues.append({"N":N_idx, "CA":a.GetIdx(), "C":C_idx, "O":O_idx})

    return residues

def build_constraints_from_dssp(backbone, dssp, is_preset=True):
    torsions, hbonds = [], []
    n = len(backbone)

    # ω: C_i, N_{i+1}, CA_{i+1}, C_{i+1}  (≈180°)
    for i in range(n-1):
        a = backbone[i]; b = backbone[i+1]
        torsions.append((a["C"], b["N"], b["CA"], b["C"], OMEGA_TARGET, OMEGA_HALF_WIDTH))
        if is_preset:
            # preset ω to trans
            pass

    for i, lab in enumerate(dssp):
        phi_tgt, psi_tgt = PHI_PSI.get(lab, (None,None))
        hw = 20 if lab=="H" else 25
        # φ(i): C_{i-1}, N_i, CA_i, C_i
        if phi_tgt is not None and i>0:
            im1 = backbone[i-1]; cur = backbone[i]
            torsions.append((im1["C"], cur["N"], cur["CA"], cur["C"], phi_tgt, hw))
        # ψ(i): N_i, CA_i, C_i, N_{i+1}
        if psi_tgt is not None and i < n-1:
            cur = backbone[i]; ip1 = backbone[i+1]
            torsions.append((cur["N"], cur["CA"], cur["C"], ip1["N"], psi_tgt, hw))

    # i→i+4 O…N for helix
    for i in range(n-4):
        if dssp[i] == "H" and dssp[i+4] == "H":
            hbonds.append((backbone[i]["O"], backbone[i+4]["N"], 5.4, 0.05))
    return {"torsions": torsions, "hbonds": hbonds}


def preset_backbone_dihedrals(mol, backbone, dssp):
    conf = mol.GetConformer()

    n = len(backbone)
    if isinstance(dssp, str):
        dssp = list(dssp)
    assert len(dssp) == n, "backbone and dssp_labels must have the same length"

    # ensure backbone entries have required keys
    if isinstance(backbone[0], list) or isinstance(backbone[0], tuple):
        bb_dicts = []  # convert bb_romol_atoms to list of dicts assuming (N,CA,C,O)
        for bb in backbone:
            bb_dict = {'N': bb[0], 'CA': bb[1], 'C': bb[2], 'O': bb[3]}
            bb_dicts.append(bb_dict)
        backbone = bb_dicts
    
    # Helper to check if a bond is in a ring
    def bond_in_ring(mol, i, j):
        bond = mol.GetBondBetweenAtoms(i, j)
        return bond is not None and bond.IsInRing()
    
    # φ/ψ
    for i, lab in enumerate(dssp):
        phi_tgt, psi_tgt = PHI_PSI.get(lab, (None,None))
        
        # φ(i): C_{i-1}, N_i, CA_i, C_i
        if phi_tgt is not None and i > 0:
            im1, cur = backbone[i-1], backbone[i]
            print(f"Setting φ for residue {i} to {phi_tgt}° - taken from DSSP label '{lab}'")
            # Check if N-CA bond is in a ring (shouldn't be for standard amino acids)
            if not bond_in_ring(mol, cur["N"], cur["CA"]):
                try:
                    rdMolTransforms.SetDihedralDeg(conf, im1["C"], cur["N"], cur["CA"], cur["C"], float(phi_tgt))
                except ValueError as e:
                    print(f"Skipping φ for residue {i}: {e}")
        
        # ψ(i): N_i, CA_i, C_i, N_{i+1} - SKIP FOR PROLINE
        if psi_tgt is not None and i < n-1:
            cur, ip1 = backbone[i], backbone[i+1]
            print(f"Setting ψ for residue {i} to {psi_tgt}° - taken from DSSP label '{lab}'")
            # Check if CA-C bond is in a ring (proline case)
            if not bond_in_ring(mol, cur["CA"], cur["C"]):
                try:
                    rdMolTransforms.SetDihedralDeg(conf, cur["N"], cur["CA"], cur["C"], ip1["N"], float(psi_tgt))
                except ValueError as e:
                    print(f"Skipping ψ for residue {i}: {e}")
            else:
                print(f"Skipping ψ for residue {i} (ring-constrained, likely proline)")
    
    # ω trans everywhere: C_i, N_{i+1}, CA_{i+1}, C_{i+1}
    # for i in range(n-1):
    #     a, b = backbone[i], backbone[i+1]
    #     try:
    #         rdMolTransforms.SetDihedralDeg(conf, a["C"], b["N"], b["CA"], b["C"], float(OMEGA_TARGET))
    #     except ValueError as e:
    #         print(f"Skipping ω for residues {i}-{i+1}: {e}")

def get_backbones(molecule: Molecule, template_offsets: List[int] = None) -> Dict[int, List[Tuple[int,...]]]:
    """ Get backbone atom indices for each chain in the molecule. If template_offsets is provided,
        adjust the backbone atom indices accordingly.
        
        Given a template offset of 2 for chain 0, and backbone residues:
            Chain 0: [res0, res1, res2, res3, res4]
        Then the adjusted backbone for chain 0 will be:
            [res2, res3, res4]

    Args:
        molecule (Molecule): _pypept Molecule object
        template_offsets (List[int], optional): List of residue offsets corresponding to template fragments. Defaults to None.

    Returns:
        Dict[int, List[Tuple[int,...]]]: Dictionary mapping chain IDs to lists of backbone atom index tuples
        
    
    """
    backbone_by_chain = {}
    for monomer in molecule.monomers:
        if monomer['m_type'] != "aa":
            continue
        chain_id = monomer['m_chainID']
        if chain_id not in backbone_by_chain:
            backbone_by_chain[chain_id] = []
        bb_atoms = _find_backbone_indices(monomer['m_romol'], offset=monomer['offset'])
        if bb_atoms:
            backbone_by_chain[chain_id].append(bb_atoms)
        else:
            print(f"Warning: could not find backbone for residue {monomer['m_name']} in chain {chain_id}")
            
    if template_offsets:
        # Adjust backbone_by_chain atoms with offsets from specs
        for i, template_offset in enumerate(template_offsets):
            if template_offset and i in backbone_by_chain:
                backbone_atoms = backbone_by_chain[i]
                if len(backbone_atoms) > template_offset:
                    backbone_by_chain[i] = backbone_atoms[template_offset:]
                else:
                    backbone_by_chain[i] = []
                    
    return backbone_by_chain

def minimize_fragment_with_dssp(mol, dssp_labels, backbone=None, confId=-1, maxIters=2000):
    if mol.GetNumConformers()==0:
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())

    backbone = backbone or collect_backbone_map(mol)
    dssp = list(dssp_labels) if isinstance(dssp_labels, str) else dssp_labels
    assert len(backbone) == len(dssp), "Backbone length and DSSP labels length must match"

    # # 1) coarse steer
    preset_backbone_dihedrals(mol, backbone, dssp)

    # 2) constraints
    cons = build_constraints_from_dssp(backbone, dssp)

    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    use_mmff = props is not None
    ff = AllChem.MMFFGetMoleculeForceField(mol, props) if use_mmff else AllChem.UFFGetMoleculeForceField(mol)

    # Optionally freeze side chains so backbone can form helix more easily
    # bb_atoms = {x for r in backbone for x in (r["N"], r["CA"], r["C"], r.get("O")) if x is not None}
    # for idx in range(mol.GetNumAtoms()):
    #     if idx not in bb_atoms:
    #         ff.AddFixedPoint(int(idx))

    # for (i,j,k,l,target,hw) in cons["torsions"]:
    #     _add_torsion_window(ff, i,j,k,l, target, hw, force=50, use_mmff=use_mmff, is_relative=False)
    # for (a,b,tgt,hw) in cons["hbonds"]:
    #     _add_distance_window(ff, a,b, tgt, half_width=hw, force=120, use_mmff=use_mmff, is_relative=False)

    # AllChem.MMFFOptimizeMolecule(mol, maxIters=maxIters) if use_mmff else AllChem.UFFOptimizeMolecule(mol, maxIters=maxIters)

    # ff.Initialize()
    # ff.Minimize(maxIts=maxIters)
    
    AllChem.MMFFOptimizeMolecule(mol, maxIters=maxIters) if use_mmff else AllChem.UFFOptimizeMolecule(mol, maxIters=maxIters)
    return mol, backbone, cons


def set_constraints_to_bounds(bounds: np.ndarray, constraints: List[Dict[str, float]]):
    """
    Apply distance-only constraints to an RDKit bounds matrix.
    """
    def _set_band(mat: np.ndarray, ia: int, ja: int, d: float, eps: float):
        lo = max(0.0, d - eps)
        hi = d + eps
        if ia == ja:
            return
        i, j = (ia, ja) if ia < ja else (ja, ia)
        mat[i, j] = hi  # UB (upper)
        mat[j, i] = lo  # LB (lower)

    for c in constraints:
        _set_band(bounds, c['i'], c['j'], c['d'], c['eps'])


def dist_from_conf(conformer, idx_i, idx_j):
    pos_i = conformer.GetAtomPosition(int(idx_i))
    pos_j = conformer.GetAtomPosition(int(idx_j))
    vec_i = Point3D(pos_i.x, pos_i.y, pos_i.z)
    vec_j = Point3D(pos_j.x, pos_j.y, pos_j.z)
    return (vec_i - vec_j).Length()


def get_dssp_constraints(backbone: List[dict]|List[tuple], dssp_labels: List[str], ref_conf: Chem.Conformer = None) -> List[Dict[str, float]]:
    """
    Build distance-only constraints for RDKit bounds matrix from DSSP labels.
    
    backbone: list of per-residue dicts with keys like {'N': int|None, 'CA': int|None, 'C': int|None, 'O': int|None, 'OXT': int|None}
    dssp_labels: list or string of equal length with 'H', 'E', or '-'
    
    Returns a list of dicts: {'i': ia, 'j': ja, 'd': target_dist_A, 'eps': tolerance_A}
    ready to be applied with your _set_band(bounds, i, j, d, eps).
    """
    
    # Helix biases
    H_Oi_Ni4  = (3.10, 0.10)
    H_CA_i2 = (5.40, 0.10)
    H_CA_i3   = (5.20, 0.10)
    
    # Beta "extendedness" biases (no pairing info, intra-chain only)
    E_CA_i2   = (6.50, 0.10)

    # Beta Sheet Pairing biases (Global - Inter-strand)
    # Glues two strands together.
    SHEET_Oi_Nj = (3.20, 0.10) # Inter-strand H-bond

    # --- 2. Input Normalization ---
    n = len(backbone)
    if isinstance(dssp_labels, str):
        dssp = list(dssp_labels)
    else:
        dssp = dssp_labels
    
    assert len(dssp) == n, "backbone and dssp_labels must have the same length"

    # ensure backbone entries have required keys
    if isinstance(backbone[0], list) or isinstance(backbone[0], tuple):
        bb_dicts = []  # convert bb_romol_atoms to list of dicts assuming (N,CA,C,O)
        for bb in backbone:
            bb_dict = {'N': bb[0], 'CA': bb[1], 'C': bb[2], 'O': bb[3]}
            bb_dicts.append(bb_dict)
        backbone = bb_dicts

    constraints: List[Dict[str, float]] = []
    seen: Set[Tuple[int,int]] = set()

    def add_constraint(ia: Optional[int], ja: Optional[int], d_eps: Tuple[float, float]):
        if ia is None or ja is None:
            return
        if ia == ja:
            return
        i, j = (ia, ja) if ia < ja else (ja, ia)
        key = (i, j)
        if key in seen:
            return
        d, eps = d_eps
        constraints.append({'i': i, 'j': j, 'd': float(d), 'eps': float(eps)})
        seen.add(key)

    # Helix H constraints
    for i, lab in enumerate(dssp):
        if lab != 'H':
            continue

        # O(i) ... N(i+4)
        i4 = i + 4
        if i4 < n and dssp[i4] == 'H':  # only apply when both are helical
            oi = backbone[i].get('O')
            n4 = backbone[i4].get('N')
            add_constraint(oi, n4, H_Oi_Ni4)

        # CA(i) ... CA(i+2)
        i2 = i + 2
        if i2 < n and dssp[i2] == 'H':
            cai  = backbone[i].get('CA')
            cai2 = backbone[i2].get('CA')
            add_constraint(cai, cai2, H_CA_i2)

        # CA(i) ... CA(i+3)
        i3 = i + 3
        if i3 < n and dssp[i3] == 'H':
            cai  = backbone[i].get('CA')
            cai3 = backbone[i3].get('CA')
            add_constraint(cai, cai3, H_CA_i3)

    # Beta E constraints (local extendedness within the same segment)
    for i, lab in enumerate(dssp):
        if lab != 'E':
            continue

        # CA(i) ... CA(i+2)
        i2 = i + 2
        if i2 < n and dssp[i2] == 'E':
            cai  = backbone[i].get('CA')
            cai2 = backbone[i2].get('CA')
            add_constraint(cai, cai2, E_CA_i2)

    # Peptide C(i)-N(i+1): use measured distance if available
    for i, lab in enumerate(dssp):
        if lab != "L":
            continue

        i1 = i + 1
        if i1 < n and dssp[i1] == "L":
            # set all-vs-all distances for each backbone atom type
            for atom_idx in backbone[i].values():
                for other_atom_idx in backbone[i1].values():
                    if atom_idx is None or other_atom_idx is None:
                        continue
                    if ref_conf is not None:
                        print(f"Setting extended distance constraint for atoms {atom_idx}-{other_atom_idx}")
                        d = dist_from_conf(ref_conf, atom_idx, other_atom_idx)
                        print(f"Setting distance: {d:.2f} Å")
                        add_constraint(atom_idx, other_atom_idx, (d, 0.10))

    return constraints


def set_distance_constraints(conformer_template, query_atoms: List[Tuple[int,int,int,int]], target_atoms: List[Tuple[int,int,int,int]],):

    def add_constraint(constraints, i, j, d, eps, label=None):
        constraints.append({'i': int(i), 'j': int(j), 'd': float(d), 'eps': float(eps)})
        if label:
            print(f"{label}: {d:.2f} Å (±{eps:.2f})")

    constraints = []

    confT = conformer_template
    n_res = min(len(query_atoms), len(target_atoms))

    # 1) Intra-residue geometry (tight)
    # eps_intra = 0.08
    # for (rN, rCA, rC, rO), (tN, tCA, tC, tO) in zip(query_atoms, target_atoms):
    #     d = dist_from_conf(confT, tN,  tCA); add_constraint(constraints, rN,  rCA, d, eps_intra, "Template N-CA")
    #     d = dist_from_conf(confT, tCA, tC ); add_constraint(constraints, rCA, rC,  d, eps_intra, "Template CA-C")
    #     d = dist_from_conf(confT, tC,  tO ); add_constraint(constraints, rC,  rO,  d, eps_intra, "Template C-O")

    # 2) Inter-residue peptide link + helpers (a bit looser)
    eps_inter = 0.12  # you used 0.12 for C–N; keep that here
    for i in range(n_res - 1):
        rN0, rCA0, rC0, rO0 = query_atoms[i]
        rN1, rCA1, rC1, rO1 = query_atoms[i+1]
        tN0, tCA0, tC0, tO0 = target_atoms[i]
        tN1, tCA1, tC1, tO1 = target_atoms[i+1]

        # Core peptide bond
        d = dist_from_conf(confT, tC0, tN1)
        add_constraint(constraints, rC0, rN1, d, eps_inter, f"Template C-N (res {i}-{i+1})")

        # Helpful link-angle/spacing constraints
        # d = dist_from_conf(confT, tCA0, tN1)
        # add_constraint(constraints, rCA0, rN1, d, 0.10, "Template CA(i)-N(i+1)")

        # d = dist_from_conf(confT, tC0,  tCA1)
        # add_constraint(constraints, rC0,  rCA1, d, 0.10, "Template C(i)-CA(i+1)")

        # d = dist_from_conf(confT, tCA0, tCA1)
        # add_constraint(constraints, rCA0, rCA1, d, 0.10, "Template CA-CA (i,i+1)")

    return constraints
    

def _find_backbone_indices(mol: Chem.Mol, offset: int=0) -> Dict[str, Optional[int]]:
    """
    Return a dict with backbone atom indices for one residue:
    {'N': iN, 'CA': iCA, 'C': iC, 'O': iO, 'OXT': iOXT or None}
    If residue isn't an amino acid, returns {}.
    """
    # Match N-CA-C(=O) core with labeled atoms
    patt = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    m = mol.GetSubstructMatch(patt)
    if not m:
        return {}

    iN, iCA, iC, iOcarbonyl = m  # mapped order in patt

    # # Identify a terminal OXT if present:
    # iOXT = None
    # c_atom = mol.GetAtomWithIdx(iC)

    # # Check neighbors of the carbonyl carbon
    # has_N_neighbor = False
    # for b in c_atom.GetBonds():
    #     nb = b.GetOtherAtom(c_atom)
    #     # Carbonyl O already known via SMARTS (=O)
    #     if nb.GetIdx() == iOcarbonyl:
    #         continue
    #     # Peptide/amidation link?
    #     if nb.GetAtomicNum() == 7:  # N
    #         has_N_neighbor = True
    #     # Candidate OXT: single-bond O to the carbonyl carbon
    #     if nb.GetAtomicNum() == 8 and b.GetBondType() == Chem.BondType.SINGLE:
    #         # Free carboxyl O if it doesn't connect to any heavy atom besides the carbonyl C
    #         # i.e., degree 1 (just C) or degree 2 where the other is H
    #         heavy_neighbors = [a for a in nb.GetNeighbors() if a.GetAtomicNum() > 1 and a.GetIdx() != iC]
    #         if len(heavy_neighbors) == 0:
    #             iOXT = nb.GetIdx()

    # # If carbonyl C has an N neighbor (peptide/amide/cyclized), we must not name OXT
    # if has_N_neighbor:
    #     iOXT = None

    # return {"N": iN + offset, "CA": iCA + offset, "C": iC + offset, "O": iOcarbonyl + offset, "OXT": iOXT + offset if iOXT is not None else None}
    return {"N": iN + offset, "CA": iCA + offset, "C": iC + offset, "O": iOcarbonyl + offset}


def build_coordmap_for_chain(romol, chain_backbone, atoms: List[str]=[]):
    """
    atoms: "CA" -> only anchor CA's (robust, minimal)
           "NCA" -> N and CA per residue
           "NCACO" -> N, CA, C, O per residue
           "all" -> every backbone atom in `chain_backbone`
    chain_backbone: list of dicts with keys 'N','CA','C','O','OXT'
                    [{'N': 51, 'CA': 50, 'C': 52, 'O': 53, 'OXT': None}, ...]
    Returns: dict[parentAtomIdx] -> Point3D
    """
    default_atoms = ["N","CA","C","O"]
    atoms_to_map = default_atoms or atoms
    conf = romol.GetConformer()

    # ensure backbone entries have required keys
    if isinstance(chain_backbone[0], list) or isinstance(chain_backbone[0], tuple):
        bb_dicts = []  # convert bb_romol_atoms to list of dicts assuming (N,CA,C,O)
        for bb in chain_backbone:
            bb_dict = {'N': bb[0], 'CA': bb[1], 'C': bb[2], 'O': bb[3]}
            bb_dicts.append(bb_dict)
        chain_backbone = bb_dicts

    cmap = {}
    for atom_backbone in chain_backbone:
        for atom in atoms_to_map:
            idx = atom_backbone.get(atom)
            if idx is None: 
                continue
            p = conf.GetAtomPosition(int(idx))
            cmap[int(idx)] = Point3D(p.x, p.y, p.z)
    return cmap

def get_coordmap_for_template_fragment(mol_template: Chem.Mol) -> Dict[int, Point3D]:
    """
    Given a template fragment mol, return a coordmap of backbone atoms.
    """
    backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    backbone_atoms = mol_template.GetSubstructMatches(backbone_smarts)

    cmap = {}
    conf = mol_template.GetConformer()
    for idx in backbone_atoms:
        for atom_idx in idx:
            p = conf.GetAtomPosition(int(atom_idx))
            cmap[int(atom_idx)] = Point3D(p.x, p.y, p.z)
    return cmap


def get_rms(mol, mol_ref, query_indices, target_indices):
    import math
    delta2 = 0.0
    for mi, newmi in zip(query_indices, target_indices):
        d = (mol.GetConformer().GetAtomPosition(mi) - mol_ref.GetConformer().GetAtomPosition(newmi)).LengthSq()
        delta2 += d
    print('aligned core RMSD:',math.sqrt(delta2/len(query_indices)))

def get_distance_constraints(
    query_backbone: List[Tuple[int, int, int, int]],  # list of (N, CA, C, O) index tuples
    target_backbone: List[Tuple[int, int, int, int]],  # list of (N, CA, C, O) index tuples
    target_conformer: Chem.Conformer,
) -> List[Dict[str, float]]:
    """
    Given backbone atom index tuples for query and target fragments,
    derive C(i)-N(i+1) distance constraints from the target conformer.
    
    Returns a list of dicts: {'i': ia, 'j': ja, 'd': target_dist_A, 'eps': tolerance_A}
    ready to be applied with your _set_band(bounds, i, j, d, eps).
    """
    epsilon = 0.12  # Å tolerance for C-N distances
    constraints: List[Dict[str, float]] = []

    match_length = min(len(query_backbone), len(target_backbone))
    query_backbone = query_backbone[:match_length]
    target_backbone = target_backbone[:match_length]

    # for i in range(match_length-1):
    #     ci = query_backbone[i][2]  # C
    #     ni1 = query_backbone[i+1][0]  # N(i+1)
    #     cti = target_backbone[i][2]  # C
    #     nti1 = target_backbone[i+1][0]  # N(i+1)

    #     target_dist = dist_from_conf(target_conformer, cti, nti1)
    #     constraints.append({'i': ci, 'j': ni1, 'd': target_dist, 'eps': epsilon})

    # for i in range(match_length-2):
    #     ci = query_backbone[i][2]  # C
    #     ni1 = query_backbone[i+2][0]  # N(i+1)
    #     cti = target_backbone[i][2]  # C
    #     nti1 = target_backbone[i+2][0]  # N(i+1)

    #     target_dist = dist_from_conf(target_conformer, cti, nti1)
    #     constraints.append({'i': ci, 'j': ni1, 'd': target_dist, 'eps': epsilon})


    for i in range(match_length-3):
        query_ci = query_backbone[i][2]  # C
        query_ni_3 = query_backbone[i+3][0]  # N(i+3)
        target_ci = target_backbone[i][2]  # C
        target_ni_3 = target_backbone[i+3][0]  # N(i+31)

        target_dist = dist_from_conf(target_conformer, target_ci, target_ni_3)
        constraints.append({'i': query_ci, 'j': query_ni_3, 'd': target_dist, 'eps': epsilon})

        # query_ni = query_backbone[i][0]  # N
        # query_ci_3 = query_backbone[i+3][2]  # C(i+3)
        # target_ni = target_backbone[i][0]  # N
        # target_ci_3 = target_backbone[i+3][2]  # C(i+3)

        # target_dist = dist_from_conf(target_conformer, target_ni, target_ci_3)
        # constraints.append({'i': query_ni, 'j': query_ci_3, 'd': target_dist, 'eps': epsilon})

    return constraints


def get_distance_constraints_all_pairs(
    query_backbone: List[Tuple[int, int, int, int]],
    target_backbone: List[Tuple[int, int, int, int]],
    target_conformer,
    *,
    max_span: Optional[int] = None,   # e.g., 2 limits to |i-j| <= 2; None = no limit
    eps_intra: float = 0.08,          # same-residue tolerance
    eps_inter: float = 0.12,          # across-residues tolerance
) -> List[Dict[str, float]]:
    """
    Build distance constraints for *all-vs-all* pairs of backbone atoms
    (N, CA, C, O) across the matched portion of query/target.
    Each constraint is {'i': qi, 'j': qj, 'd': target_dist_A, 'eps': tol_A}.
    """
    def dist_from_conf(conf, a, b):
        pa = conf.GetAtomPosition(int(a))
        pb = conf.GetAtomPosition(int(b))
        dx = pa.x - pb.x; dy = pa.y - pb.y; dz = pa.z - pb.z
        return (dx*dx + dy*dy + dz*dz) ** 0.5

    # align lengths
    L = min(len(query_backbone), len(target_backbone))
    qbb = query_backbone[:L]
    tbb = target_backbone[:L]

    constraints: List[Dict[str, float]] = []
    atom_ids = (0, 1, 2, 3)  # indices within (N, CA, C, O)

    for i in range(L):
        for j in range(L):
            if max_span is not None and abs(i - j) > max_span:
                continue
            same_res = (i == j)
            eps = eps_intra if same_res else eps_inter

            q_iN, q_iCA, q_iC, q_iO = qbb[i]
            t_iN, t_iCA, t_iC, t_iO = tbb[i]
            q_jN, q_jCA, q_jC, q_jO = qbb[j]
            t_jN, t_jCA, t_jC, t_jO = tbb[j]

            q_atoms_i = (q_iN, q_iCA, q_iC, q_iO)
            t_atoms_i = (t_iN, t_iCA, t_iC, t_iO)
            q_atoms_j = (q_jN, q_jCA, q_jC, q_jO)
            t_atoms_j = (t_jN, t_jCA, t_jC, t_jO)

            # all-vs-all across the 4 backbone atoms
            for ai in atom_ids:
                qi = int(q_atoms_i[ai])
                ti = int(t_atoms_i[ai])
                for aj in atom_ids:
                    qj = int(q_atoms_j[aj])
                    tj = int(t_atoms_j[aj])

                    if qi == qj:          # skip zero-distance self pair
                        continue

                    d = dist_from_conf(target_conformer, ti, tj)
                    constraints.append({'i': qi, 'j': qj, 'd': float(d), 'eps': float(eps)})

    return constraints


def rigidly_fix_link_distance(mol, chain2_atom_indices, a_idx, b_idx, target_dist):
    """
    mol: ROMol with current conformer
    chain2_atom_indices: list/set of atom indices belonging to chain 2
    a_idx: link atom on chain 1
    b_idx: link atom on chain 2 (this one will be moved)
    target_dist: desired distance (e.g. 2.05 for S-S, 1.33 for C-N)
    """
    conf = mol.GetConformer()
    pA = conf.GetAtomPosition(int(a_idx))
    pB = conf.GetAtomPosition(int(b_idx))

    vx = pB.x - pA.x
    vy = pB.y - pA.y
    vz = pB.z - pA.z
    d = math.sqrt(vx*vx + vy*vy + vz*vz)
    if d == 0:
        return  # degenerate, nothing to do

    # New target position for B along the same direction A→B but with desired length
    scale = target_dist / d
    pB_new = Point3D(
        pA.x + vx * scale,
        pA.y + vy * scale,
        pA.z + vz * scale,
    )

    # Translation vector applied to all atoms of chain 2
    dx = pB_new.x - pB.x
    dy = pB_new.y - pB.y
    dz = pB_new.z - pB.z

    for idx in chain2_atom_indices:
        p = conf.GetAtomPosition(int(idx))
        conf.SetAtomPosition(int(idx), Point3D(p.x + dx, p.y + dy, p.z + dz))

    def pick_linker_with_backbone(linker_matches: Tuple[Tuple[int,...], ...], bb_dict: Dict[str,int]):
        bb_set = set(bb_dict.values())
        # pick tuple with maximum overlap
        best = max(linker_matches, key=lambda t: sum(x in bb_set for x in t))
        overlap = [x for x in best if x in bb_set]
        return best, overlap


def set_parameters(*args, **kwargs):
    """ Set parameters for embedding
    
    Handles:
        - distance geometry method
        - randomSeed
        - useRandomCoords
        - enforceChirality
        - verbose
        - coordMap if exists
        - bounds matrix if exists
    """
    cmap = kwargs.get('cmap', None)
    bounds = kwargs.get('bounds', None)
    
    parameters = kwargs.get('method', AllChem.ETKDGv3())
    parameters.randomSeed = kwargs.get('randomSeed', 0xF00D)
    parameters.useRandomCoords = kwargs.get('useRandomCoords', True)  # True, False
    parameters.enforceChirality = kwargs.get('enforceChirality', False)
    parameters.verbose = kwargs.get('verbose', False)
    parameters.trackFailures = kwargs.get('trackFailures', False)
    parameters.timeout = kwargs.get('timeout', 10)  # seconds
    if cmap:
        parameters.SetCoordMap(cmap)
    if bounds is not None:
        DistanceGeometry.DoTriangleSmoothing(bounds)
        parameters.SetBoundsMat(bounds)
    return parameters


@dataclass
class TemplateSpec:
    pdb_id: str
    chain_id: str
    residues: str
    offset: int = 0

@dataclass
class Template:
    rdmol: Chem.Mol
    amap: Dict[int, int]
    pdb_block: str
    bb_atoms: Tuple[Tuple[int, ...], ...]
    conformer: Chem.Conformer
    bb_dihedrals: List[float] = None

@dataclass
class AtomMapping:
    position_map: Dict[int, Point3D]
    index_map: List[Tuple[int, int]]

def _parse_template_string(template: str) -> List[TemplateSpec]:
    if not template:
        return []
    specs: List[TemplateSpec] = []
    for chunk in template.split("."):
        chunk = chunk.strip()
        if not chunk:
            continue
        parts = chunk.split("_")
        if len(parts) < 3:
            raise ValueError(f"Invalid template segment '{chunk}'. Expected 'PDB_CHAIN_RES'.")
        pdb_id, chain_id, residues, *extras = parts
        spec = TemplateSpec(pdb_id=pdb_id, chain_id=chain_id, residues=residues)
        if extras:
            spec.offset = int(extras[0])
        specs.append(spec)
    return specs

def parse_template_string_per_chain(template: str, n_chains: int) -> List[Optional[TemplateSpec]]:
    """
    Returns a list of length n_chains with either TemplateSpec or None per chain.

    Rules:
    - If template_str contains '.', segments correspond to chains (0..n_chains-1),
      with 'none' meaning no template for that chain.
    - If there is only one segment and n_chains>1, apply it to chain 0 only.
    """
    if not template:
        return [None] * n_chains

    chunks = template.split(".")
    chunks = [c.strip() for c in chunks]

    specs_by_chain: List[Optional[TemplateSpec]] = []

    if len(chunks) == 1 and n_chains > 1 and chunks[0].lower() != "none":
        # single template for first chain, rest none
        chunk = chunks[0]
        parts = chunk.split("_")
        if len(parts) < 3:
            raise ValueError(f"Invalid template segment '{chunk}'. Expected 'PDB_CHAIN_RES[_OFFSET]'.")
        pdb_id, chain_id, residues, *extras = parts
        spec = TemplateSpec(pdb_id=pdb_id, chain_id=chain_id, residues=residues)
        if extras:
            spec.offset = int(extras[0])
        specs_by_chain.append(spec)
        # pad remaining chains with None
        specs_by_chain.extend([None] * (n_chains - 1))
    else:
        # one chunk per chain (or fewer, pad at end)
        for chunk in chunks:
            if not chunk or chunk.lower() == "none":
                specs_by_chain.append(None)
            else:
                parts = chunk.split("_")
                if len(parts) < 3:
                    raise ValueError(f"Invalid template segment '{chunk}'. Expected 'PDB_CHAIN_RES[_OFFSET]'.")
                pdb_id, chain_id, residues, *extras = parts
                spec = TemplateSpec(pdb_id=pdb_id, chain_id=chain_id, residues=residues)
                if extras:
                    spec.offset = int(extras[0])
                specs_by_chain.append(spec)

        # pad to n_chains if needed
        if len(specs_by_chain) < n_chains:
            specs_by_chain.extend([None] * (n_chains - len(specs_by_chain)))
        # or truncate extras if user provides too many
        if len(specs_by_chain) > n_chains:
            specs_by_chain = specs_by_chain[:n_chains]

    return specs_by_chain

def _preset_dihedral_torsions_from_specs(
    rd_mol: Chem.Mol,
    backbone_by_chain: Dict[int, List[Dict[str, int]]],
    templates: List[Template],
    overlap_match_lengths: List[int],
):
    for i, template in enumerate(templates):
        backbone_chain = backbone_by_chain.get(i, [])
        match_length = overlap_match_lengths[i]
        for j in range(match_length):
            bb_atom = backbone_chain[j]
            # Constrain backbone dihedrals to template values
            d_template = template.bb_dihedrals[j]
            rdMolTransforms.SetDihedralDeg(
                rd_mol.GetConformer(),
                bb_atom['N'],
                bb_atom['CA'],
                bb_atom['C'],
                bb_atom['O'],
                d_template
            )
    return rd_mol

def _minimize_with_torsion_constraints(
    rd_mol: Chem.Mol,
    backbone_by_chain: Dict[int, List[Dict[str, int]]],
    templates: List[Template],
    overlap_match_lengths: List[int],
    maxIters: int = 50,
) -> Chem.Mol:
    rdmol_copy = deepcopy(rd_mol)

    mmff_props = AllChem.MMFFGetMoleculeProperties(rdmol_copy, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(rdmol_copy, mmff_props)

    # Add torsion constraints
    for i, template in enumerate(templates):
        if i == 0:
            continue  # skip first chain (no need to constrain)
        backbone_chain = backbone_by_chain.get(i, [])
        match_length = overlap_match_lengths[i]
        for j in range(match_length):
            bb_atom = backbone_chain[j]
            d_template = template.bb_dihedrals[j]
            ff.MMFFAddTorsionConstraint(
                int(bb_atom['N']),
                int(bb_atom['CA']),
                int(bb_atom['C']),
                int(bb_atom['O']),
                False,
                d_template - 1.0,
                d_template + 1.0,
                10000.0
            )

    # ff.Initialize()
    for i in range(maxIters):
        ff.Minimize()
    return rdmol_copy


def load_templates_from_specs(
    specs: List[TemplateSpec]
) -> List[Template]:
    """Load templates from given specifications.
    
    Args:
        specs (List[TemplateSpec]): List of template specifications.
    
    Returns:
        List[Template]: List of loaded templates.
    """
    backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    templates: List[Template] = []

    for spec in specs:
        url = f"https://files.rcsb.org/download/{spec.pdb_id}.pdb"
        pdb_source = requests.get(url).text
        mol_template, amap, pdb_block = load_template_fragment_as_rdkit(
            pdb_source=pdb_source,
            chain_id=spec.chain_id,
            residues=spec.residues,
            keep_hetatm=False,
            sanitize=True,
            remove_hs=False,
        )
        template = Template(
            rdmol=mol_template,
            amap=amap,
            pdb_block=pdb_block,
            bb_atoms=mol_template.GetSubstructMatches(backbone_smarts),
            conformer=mol_template.GetConformer(),
        )
        template.bb_dihedrals = [
            rdMolTransforms.GetDihedralDeg(template.conformer, *bb_atom)
            for bb_atom in template.bb_atoms
        ]
        templates.append(template)

    return templates

def _set_atom_mapping(
        backbone_chain: List[Dict[str, int]],
        template: Template,
        match_length: int,
    ) -> AtomMapping: 
    cmap: Dict[int, Point3D] = {}
    index_map: List[Tuple[int, int]] = []

    for j in range(match_length):
        bb_atom = backbone_chain[j]
        tgt_bb_atom = template.bb_atoms[j]
        for k, atom_idx in enumerate(bb_atom.values()):  # N, CA, C, O
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[k]
            p = template.conformer.GetAtomPosition(int(tgt_atom_idx))
            cmap[int(atom_idx)] = Point3D(p.x, p.y, p.z)
            index_map.append((int(atom_idx), int(tgt_atom_idx)))
    return AtomMapping(position_map=cmap, index_map=index_map)

def _get_overlap_match_lengths(
    l1: List,
    l2: List,
) -> int:
    match_length = min(len(l1), len(l2))
    return match_length

def collect_linker_atoms(pp_mol, chain_atom_set: Set[int]) -> Set[tuple[int,int]]:
    linkers = []
    for bond in pp_mol.bonds:
        a, b = bond["atoms"]
        in_a = a in chain_atom_set
        in_b = b in chain_atom_set
        if in_a ^ in_b:  # exactly one in chain
            linkers.append((a, b))            
    return set(linkers)

def mark_backbones_to_exclude(backbone_by_chain, linker_atom_pairs: List[Tuple[int,int]]) -> List[Dict[str,int]]:
    exclude = []
    linker_atoms = [ x for pair in linker_atom_pairs for x in pair ]
    for chain_idx, residues in backbone_by_chain.items():
        for bb in residues:
            if any(atom in linker_atoms for atom in bb.values() if atom is not None):
                exclude.append(bb)
    return exclude

def get_backbone_to_exclude(
    backbone_by_chain: Dict[int, List[Dict[str, int]]],
    linker_atom_pairs: List[Tuple[int,int]],
    pp_mol: Molecule,
) -> Set[int]:
    """
    Identify backbone atoms to exclude from distance constraints based on linker regions.
    
    Args:
        backbone_by_chain (Dict[int, List[Dict[str, int]]]): Backbone atoms by chain.
        atom_mappings (List[AtomMapping]): List of atom mappings for each chain.
        pp_mol (Molecule): The pypept molecule.
    Returns:
        Set[int]: Set of backbone atom indices to exclude.
    """
    linker_atom_pairs = set(linker_atom_pairs)
    backbone_to_exclude = mark_backbones_to_exclude(backbone_by_chain, linker_atom_pairs)
    excluded_atoms: Set[int] = {
        atom_idx
        for backbone in backbone_to_exclude
        for atom_idx in backbone.values()
        if atom_idx is not None
    }
    return excluded_atoms


def get_atom_map_for_chain(atom_mapping: AtomMapping):
    """
    Convert AtomMapping.index_map into RDKit's (template_idx, query_idx) format.
    """
    # index_map: List[Tuple[int, int]]  -> (rd_idx, tmpl_idx)
    # AlignMol expects (tmpl_idx, query_idx)
    return [(tmpl_idx, rd_idx) for (rd_idx, tmpl_idx) in atom_mapping.index_map]


def rigid_prefit_chain_on_template(
    rd_mol: Chem.Mol,
    template: Template,
    atom_mapping: AtomMapping,
    chain_atom_indices: set,
    confId: int = -1,
    reflect: bool = False,
    maxIters: int = 50,
):
    """
    Rigid-body fit a single chain onto its template using mapped backbone atoms.

    - rd_mol: full molecule (all chains)
    - template.rdmol: template molecule (single chain)
    - atom_mapping: mapping for this chain only
    - chain_atom_indices: set of atom indices belonging to this chain in rd_mol
    """
    # amap = get_atom_map_for_chain(atom_mapping)  # list[(tmpl_idx, query_idx)]
    amap = atom_mapping.index_map

    # Get the 4x4 transform matrix T that maps rd_mol -> template
    # Note: GetAlignmentTransform(template, query, atomMap) returns (RMSD, T)
    _, T = Chem.rdMolAlign.GetAlignmentTransform(        
        rd_mol,
        template.rdmol,
        atomMap=amap,
        prbCid=confId,
        refCid=0,
        reflect=reflect,
        maxIters=maxIters
        )

    # Apply transform only to atoms of this chain
    conf = rd_mol.GetConformer(confId)
    M = np.array(T).reshape(4, 4)

    for idx in chain_atom_indices:
        p = conf.GetAtomPosition(int(idx))
        v = np.array([p.x, p.y, p.z, 1.0])
        v_new = M.dot(v)
        conf.SetAtomPosition(int(idx), Chem.rdGeometry.Point3D(float(v_new[0]), float(v_new[1]), float(v_new[2])))


def neighbors_within_n_bonds(mol, seeds, n=2, include_seeds=False):
    """
    Get atom indices within n bonds of the seed atoms.

    Args:
        mol (Chem.Mol): RDKit molecule.
        seeds (Iterable[int]): Seed atom indices.
        n (int, optional): Number of bonds. Defaults to 2.
        include_seeds (bool, optional): Whether to include seed atoms in the result. Defaults to False.
    Returns:
        Set[int]: Set of atom indices within n bonds of the seeds.
    """
    allowed = set(seeds)
    frontier = set(seeds)
    for _ in range(n):
        nxt = set()
        for v in frontier:
            for nb in mol.GetAtomWithIdx(v).GetNeighbors():
                j = nb.GetIdx()
                if j not in allowed:
                    nxt.add(j)
        frontier = nxt
        allowed |= frontier

    if not include_seeds:
        allowed -= set(seeds)
    return allowed


# Set internal distance constraints for unmapped backbone atoms
def set_force_field(mol: Chem.Mol, ff_variant: str="MMFF94s", **kwargs) -> AllChem.ForceField.ForceField:
    """Set up MMFF force field for the given molecule.

    Args:
        mol (Chem.Mol): RDKit molecule.
        ff_variant (str, optional): Force field variant to use. Defaults to "MMFF94s".

    Returns:
        AllChem.MMFFForceField: Initialized MMFF force field.
    """
    verbosity = kwargs.get("verbosity", 0)
    non_bonded_thresh = kwargs.get("nonBondedThresh", 6.0)

    mmfp = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=ff_variant, mmffVerbosity=verbosity)
    ff = AllChem.MMFFGetMoleculeForceField(mol, mmfp, nonBondedThresh=non_bonded_thresh)
    return ff

def get_non_bonded_distance_constraints(
    mol: Chem.Mol, 
    atom_indices: Set[int], 
    skip_bonded: bool = True
) -> List[Tuple[int, int, float]]:
    """
    Calculates non-bonded inter-atomic distances for a set of atom indices, 
    used to create rigid domain constraints in a Force Field minimization.

    Args:
        mol (Chem.Mol): The RDKit molecule containing the reference conformation.
        atom_indices (Set[int]): Set of atom indices defining the rigid domain core.
        skip_bonded (bool): If True, skips covalently bonded atom pairs 
                            (highly recommended for MMFF/UFF).

    Returns:
        List[Tuple[int, int, float]]: List of tuples (idx1, idx2, target_distance).
    """
    if not mol.GetNumConformers():
        raise ValueError("Molecule must contain at least one conformer to calculate distances.")
        
    constraints = []
    # Access the conformer ONCE (assuming the first one)
    conformer = mol.GetConformer(0) 

    # Ensure indices are handled correctly regardless of input type
    indices_list = sorted(list(atom_indices))
    
    for idx1, idx2 in combinations(indices_list, 2):
        
        # Check if atoms are covalently bonded (no casting needed if inputs are ints)
        if skip_bonded and mol.GetBondBetweenAtoms(idx1, idx2):
            continue 

        # Calculate the reference distance (distance in the current conformation)
        p1 = conformer.GetAtomPosition(idx1)
        p2 = conformer.GetAtomPosition(idx2)
        target_dist = p1.Distance(p2)

        constraints.append((idx1, idx2, target_dist))

    return constraints

def set_distance_constraints_to_ff(
    ff: AllChem.ForceField.ForceField,
    constraints: List[Tuple[int, int, float]],
    force_constant: float = 1000.0,
    bound_slack: float = 0.05,
):
    for idx1, idx2, target_dist in constraints:
        ff.AddDistanceConstraint(
            int(idx1),
            int(idx2),
            target_dist - bound_slack,
            target_dist + bound_slack,
            force_constant
        )

def set_mapping_distance_constraints(
    ff: AllChem.ForceField.ForceField,
    atom_mappings: List[AtomMapping],
    min_dist: float = 0.0,
    max_dist: float = 0.1,
    force_constant: float = 5000.0
) -> None:
    """ Set distance constraints in the force field based on atom mappings.
    
    Args:
        ff (AllChem.ForceField.ForceField): The force field to set constraints on.
        atom_mappings (List[AtomMapping]): List of atom mappings.
        min_dist (float): Minimum distance for the constraint.
        max_dist (float): Maximum distance for the constraint.
        force_constant (float): Force constant for the constraint.

    """
    for atom_mapping in atom_mappings:
        for atom_idx, position in atom_mapping.position_map.items():
            extra_point = ff.AddExtraPoint(
                position.x,
                position.y,
                position.z,
                fixed=True
            )
            ff.AddDistanceConstraint(
                extra_point-1,
                int(atom_idx),
                min_dist,
                max_dist,
                force_constant
            )

def set_ff_with_distance_constraints(
    rd_mol: Chem.Mol,
    atom_mappings: List[AtomMapping],
    force_constant: float = 1000.0,
    min_distance: float = 0.0,
    max_distance: float = 0.1,
) -> AllChem.ForceField.ForceField:
    ffmp = AllChem.MMFFGetMoleculeProperties(rd_mol, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(rd_mol, ffmp)

    for atom_mapping in atom_mappings:
        for atom_idx, position in atom_mapping.position_map.items():
            extra_point = ff.AddExtraPoint(
                position.x,
                position.y,
                position.z,
                fixed=True
            )
            ff.AddDistanceConstraint(
                extra_point-1,
                int(atom_idx),
                min_distance,
                max_distance,
                force_constant
            )
            
    return ff

def minimize_with_ff(
    ff: AllChem.ForceField.ForceField,
    rd_mol: Chem.Mol,
    n_iters: int = 20,
    steps_per_iter: int = 10,
    energy_tol: float = 1e-4,
    force_tol: float = 1e-3,
):
    ff.Initialize()
    energies = []
    pdb_frames = []

    # Add current pdb frame before minimization
    block = Chem.MolToPDBBlock(rd_mol)
    block = f"MODEL     0\n{block.strip()}\nENDMDL\n"
    pdb_frames.append(block)

    current_iter = 1
    has_not_converged = 1  # ff.Minimize() returns 0 on convergence
    while has_not_converged and current_iter <= n_iters:
        has_not_converged = ff.Minimize(steps_per_iter, energyTol=energy_tol, forceTol=force_tol)
        energy = ff.CalcEnergy()
        energies.append(energy)
        print(f"Minimization iteration {current_iter}, energy: {energy:.2f} kcal/mol")

        block = Chem.MolToPDBBlock(rd_mol)
        block = f"MODEL     {current_iter}\n{block.strip()}\nENDMDL\n"
        pdb_frames.append(block)
        current_iter += 1                
    return energies, pdb_frames


def set_ff_with_internal_distance_constraints(
    rd_mol: Chem.Mol,
    atom_mappings: List[AtomMapping],
    atoms_to_exclude: Set[int],
    force_constant: float = 1000.0,
    bound_slack: float = 0.1,
) -> AllChem.ForceField.ForceField:
    """
    Set up a force field with internal distance constraints excluding specified backbone atoms.
    
    Args:
        rd_mol (Chem.Mol): The RDKit molecule.
        atom_mappings (List[AtomMapping]): List of atom mappings for each chain.
        backbone_to_exclude (Set[int]): Set of atom indices to exclude from constraints.
    
    Returns:
        AllChem.MMFFForceField: The configured force field.
    """
    ffmp = AllChem.MMFFGetMoleculeProperties(rd_mol, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(rd_mol, ffmp)
    conformer = rd_mol.GetConformer()
    
    excluded = set(atoms_to_exclude)  # ensure O(1) lookups
    
    for i, atom_mapping in enumerate(atom_mappings):
        core_indices = [
            idx for idx in atom_mapping.position_map.keys()
            if idx not in excluded
        ]
        
        # --- Apply Constraints ONLY to Non-Bonded Pairs in the Core ---
        for idx1, idx2 in combinations(core_indices, 2): # <-- Using filtered indices!
            
            # Check if atoms are covalently bonded. This prevents conflict with MMFF bond potential.
            if rd_mol.GetBondBetweenAtoms(int(idx1), int(idx2)):
                continue # Skip bonded atoms (let MMFF handle them)
                
            # 1. Calculate the reference distance (from the current geometry, which aligns with template)
            p1 = conformer.GetAtomPosition(int(idx1))
            p2 = conformer.GetAtomPosition(int(idx2))
            target_dist = p1.Distance(p2)
            
            # 2. Add the constraint to enforce rigidity
            ff.AddDistanceConstraint(
                int(idx1),
                int(idx2),
                target_dist - bound_slack,
                target_dist + bound_slack,
                force_constant
            )            
    return ff


# Embedding final structure to relieve any residual strain
def iterative_embedding_with_cmap(
    rd_mol: Chem.Mol,
    coord_maps: List[Dict[int, Point3D]],
    output_path: Path,
    mapping_ratios: List[Tuple[float, int]] = [(0.8, 5), (0.5, 30)],
    method: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
):
    """Iteratively embed the molecule using decreasing mapping ratios.

    Args:
        rd_mol (Chem.Mol): Molecule to embed.
        coord_maps (List[Dict[int, Point3D]]): List of coordinate maps for each chain.
        output_path (Path): Path to save the output PDB file.
        mapping_ratios (List[Tuple[float, int]], optional): List of tuples where each
            tuple contains (mapping_ratio, max_attempts). mapping_ratio is the fraction
            of atoms to use from each mapping (0.0-1.0), and max_attempts is the number
            of embedding attempts for that ratio. Defaults to [(0.8, 5), (0.5, 30)].
    """
    res = -1
    for mapping_ratio, attempts in mapping_ratios:
        if res == 0:
            break
        for attempt in range(attempts):
            # Create combined cmap with selected atoms from each chain
            combined_cmap: Dict[int, Point3D] = {}                
            for cmap in coord_maps:
                n_select = int(len(cmap) * mapping_ratio)
                selected_keys = random.sample(list(cmap.keys()), k=n_select)
                for key in selected_keys:
                    combined_cmap[key] = cmap[key]

            # Set embedding parameters
            parameters = set_parameters(
                method=method,
                useRandomCoords=True,
                cmap=combined_cmap,
                trackFailures=True,
                enforceChirality=False,
                ignoreSmoothingFailures=True,
                timeout=10,
                numThreads=4,
            )
            seed = random.randint(0, 2**16)
            parameters.randomSeed = (attempt + 1) * seed

            # # Embed molecule
            print(f"Embedding attempt {attempt+1} with mapping ratio {mapping_ratio}...")
            res = AllChem.EmbedMolecule(rd_mol, parameters)
            if res == 0:
                print(f"Embedding succeeded.")                
                write_pdb(rd_mol, Path(output_path) / "prefit_final_embedded.pdb")
                break
            else:
                print(f"Embedding failed (seed={parameters.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")
    return res


def embed_with_iterative_coordmap(
    rd_mol: Chem.Mol,
    coord_maps: dict | List[Dict[int, Point3D]],
    *,
    parameters: Chem.rdDistGeom.EmbedParameters | None = None,
    default_params: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
    mapping_ratios: List[Tuple[float, int]] | None = None,
    numConfs: int = 1,
) -> bool:
    """
    Iteratively try to embed `rd_mol` using partial coordMaps.
    When `numConfs > 1`, EmbedMultipleConfs is used and success is determined
    by the number of conformers returned.

    Returns True on the first successful embedding, False otherwise.
    """
    if rd_mol is None:
        raise ValueError("rd_mol is required")

    if coord_maps is None:
        raise ValueError("coord_maps is required")

    # Always treat coord_maps as a list for uniform processing
    if isinstance(coord_maps, dict):
        coord_maps = [coord_maps]

    if not coord_maps or not all(len(cmap) for cmap in coord_maps):
        raise ValueError("coord_maps must contain at least one non-empty mapping")
    
    # Get number of fragments in the molecule
    fragments = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
    n_fragments = len(fragments)

    mapping_ratios = mapping_ratios or [(0.8, 10), (0.6, 10), (0.5, 30)]
    base_params = parameters or default_params

    for mapping_ratio, attempts in mapping_ratios:
        if not (0.0 < mapping_ratio <= 1.0):
            continue

        for attempt in range(attempts):
            combined_cmap: Dict[int, Point3D] = {}
            for cmap in coord_maps:
                n_select = max(1, int(len(cmap) * mapping_ratio))
                selected_keys = random.sample(list(cmap.keys()), k=min(n_select, len(cmap)))
                for key in selected_keys:
                    combined_cmap[key] = cmap[key]

            params = base_params
            params.SetCoordMap(combined_cmap)
            if not hasattr(params, "trackFailures"):
                params.trackFailures = True
            params.randomSeed = random.randrange(1, 2 ** 31)
            params.embedFragmentsSeparately = not (n_fragments > 1)
            
            print(f"Embedding attempt {attempt+1} with mapping ratio {mapping_ratio}...")

            if numConfs > 1:
                conf_ids = list(AllChem.EmbedMultipleConfs(rd_mol, numConfs=numConfs, params=params))
                success = len(conf_ids) >= numConfs
            else:
                success = AllChem.EmbedMolecule(rd_mol, params) == 0

            if success:
                return True
            else:
                print(f"Embedding failed (seed={params.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")

    return False


def update_bounds_matrix_from_templates(rd_mol, atom_mappings_by_chain, templates_by_chain):
    """
    Updates the distance bounds matrix of rd_mol to enforce template geometries
    for mapped regions (1-2 up to 1-5 interactions).
    """
    n_atoms = rd_mol.GetNumAtoms()
    
    # 1. Initialize the bounds matrix from topological distance data
    #    This calculates the default bounds based on connectivity (1-2, 1-3, etc.)
    bounds_mat = AllChem.GetMoleculeBoundsMatrix(rd_mol)
    
    # 2. Iterate through mapped chains
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        template = templates_by_chain[chain_idx]
        template_conf = template.rdmol.GetConformer()
        
        # Get the sorted list of mapped atom indices (query indices)
        # We need them sorted to easily check for 1-2, 1-3 relationships in sequence
        # Assuming mapped atoms are sequential backbone atoms here.
        # If your mapping is not sequential, you need to be careful with the loop below.
        mapped_query_indices = sorted(list(atom_mapping.position_map.keys()))
        
        # We also need a way to map query_idx back to template_idx to get coordinates
        # atom_mapping.index_map is usually [(query_idx, template_idx), ...]
        query_to_temp = dict(atom_mapping.index_map)

        # 3. Apply constraints for 1-k relationships (local geometry)
        max_neighbor_distance = 5 # 1-2, 1-3, 1-4, 1-5
        
        for i in range(len(mapped_query_indices)):
            q_idx_i = mapped_query_indices[i]
            
            # Look ahead up to 5 atoms in the mapped sequence
            for j in range(1, max_neighbor_distance + 1):
                if i + j >= len(mapped_query_indices):
                    break
                    
                q_idx_j = mapped_query_indices[i+j]
                
                # Verify these two atoms are actually mapped to the template
                if q_idx_i in query_to_temp and q_idx_j in query_to_temp:
                    t_idx_i = query_to_temp[q_idx_i]
                    t_idx_j = query_to_temp[q_idx_j]
                    
                    # Get positions from template
                    pos_i = template_conf.GetAtomPosition(t_idx_i)
                    pos_j = template_conf.GetAtomPosition(t_idx_j)
                    
                    # Calculate template distance
                    dist = (pos_i - pos_j).Length()
                    
                    # Update the bounds matrix
                    # bounds_mat[i, j] is the UPPER bound (max distance)
                    # bounds_mat[j, i] is the LOWER bound (min distance)
                    
                    # We allow a small tolerance (slack) so we don't make it impossible
                    slack = [0.2, 0.5]  # Angstroms
                    
                    # Set Lower Bound (j, i)
                    if dist - slack[0] > bounds_mat[q_idx_j, q_idx_i]:
                        bounds_mat[q_idx_j, q_idx_i] = dist - slack[0]
                        
                    # Set Upper Bound (i, j)
                    if dist + slack[1] < bounds_mat[q_idx_i, q_idx_j]:
                        bounds_mat[q_idx_i, q_idx_j] = dist + slack[1]
    return bounds_mat

def plot_bounds_matrix(rd_mol, bounds_matrix, title="Distance Bounds Matrix", max_dist_visual=20.0, output_path: Path | None = None):
    """
    Plots the Distance Bounds Matrix with Residue and Chain annotations.
    
    Args:
        rd_mol: The RDKit molecule (must contain PDBResidueInfo).
        bounds_matrix: The NxN numpy array from AllChem.GetMoleculeBoundsMatrix.
        title: Title of the plot.
        max_dist_visual: Cap the colorbar at this distance (in Angstroms) 
                         to prevent 'infinity' or long-range bounds from washing out details.
    """
    
    # 1. Extract Labels and Chain Boundaries
    atom_labels = []
    tick_locs = []
    tick_labels = []
    chain_boundaries = []
    
    last_chain = None
    last_residue_uid = None # Unique ID to track residue changes
    
    for idx, atom in enumerate(rd_mol.GetAtoms()):
        info = atom.GetPDBResidueInfo()
        
        if info:
            chain = info.GetChainId()
            res_name = info.GetResidueName()
            res_num = info.GetResidueNumber()
            atom_name = info.GetName().strip()
            
            # Create a label for hover or detailed inspection
            label = f"{chain}:{res_name}{res_num}.{atom_name}"
            
            # Track residue changes for Axis Ticks
            res_uid = f"{chain}_{res_num}"
            if res_uid != last_residue_uid:
                tick_locs.append(idx)
                # Label format: "A:ALA12"
                tick_labels.append(f"{chain}:{res_name}{res_num}")
                last_residue_uid = res_uid
            
            # Track chain changes for Grid Lines
            if last_chain is not None and chain != last_chain:
                chain_boundaries.append(idx)
            last_chain = chain
            
        else:
            # Fallback if no PDB info
            label = f"Idx:{idx}"
            if idx % 10 == 0: # Arbitrary ticking for non-PDB mols
                tick_locs.append(idx)
                tick_labels.append(str(idx))
        
        atom_labels.append(label)

    # 2. Prepare Data for Plotting
    # We clip the data for visualization because unconstrained bounds might be 1000.0+
    # This ensures the color scale focuses on the relevant constraints (0 to 20A)
    plot_data = np.clip(bounds_matrix, 0, max_dist_visual)

    # 3. Create Plot
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Plot heatmap
    # cmap='viridis' is good (Dark=0/Low, Yellow=High)
    im = ax.imshow(plot_data, cmap='viridis', origin='upper', interpolation='nearest')
    
    # 4. Configure Axes
    # Only show a subset of ticks to avoid clutter
    # If molecule is huge (>100 residues), sample ticks further
    if len(tick_locs) > 50:
        display_step = len(tick_locs) // 30
        visual_ticks = tick_locs[::display_step]
        visual_labels = tick_labels[::display_step]
    else:
        visual_ticks = tick_locs
        visual_labels = tick_labels

    ax.set_xticks(visual_ticks)
    ax.set_xticklabels(visual_labels, rotation=90, fontsize=8)
    ax.set_yticks(visual_ticks)
    ax.set_yticklabels(visual_labels, fontsize=8)
    
    # 5. Add Grid Lines for Chain Boundaries
    for boundary in chain_boundaries:
        # Horizontal line
        ax.axhline(boundary - 0.5, color='white', linewidth=2, linestyle='--')
        # Vertical line
        ax.axvline(boundary - 0.5, color='white', linewidth=2, linestyle='--')
        # Add text label for the boundary
        ax.text(boundary, 0, "Chain Break", color='white', rotation=90, verticalalignment='bottom')

    # 6. Add Colorbar and Labels
    cbar = plt.colorbar(im)
    cbar.set_label(f'Distance (Å) [Capped at {max_dist_visual}Å]')
    
    ax.set_title(f"{title}\n(Upper Right = Max Bounds | Lower Left = Min Bounds)")
    ax.set_xlabel("Atom Index (Residues)")
    ax.set_ylabel("Atom Index (Residues)")
    
    plt.tight_layout()
    if output_path:
        plt.savefig(output_path)
    else:
        plt.show()






# implement list of tuples type class for click ;[(0.8, 10), (0.6, 10), (0.5, 30)]
class MappingRatioParamType(click.ParamType):
    name = "mapping_ratios"

    def convert(self, value, param, ctx):
        try:
            ratios = []
            for pair_str in value.split(","):
                ratio_str, attempts_str = pair_str.split(":")
                ratios.append((float(ratio_str), int(attempts_str)))
            return ratios
        except Exception as e:
            self.fail(f"Invalid mapping_ratios format: {value}. Expected format: '0.8:10,0.6:10,0.5:30'", param, ctx)


@click.command()
@click.argument("biln")
@click.argument("template_str")
@click.argument("output_path", type=Path)
@click.option("--mapping-ratios", "-M", default="0.8:10,0.6:10,0.5:30", type=MappingRatioParamType(),
              help="Comma-separated list of mapping_ratio:max_attempts pairs. Default: '0.8:10,0.6:10,0.5:30'")
@click.option("--num-confs", "-N", default=1, help="Number of conformers to generate. Default is 1.")
@click.option("--add-hs/--no-add-hs", "-H", default=False, help="Whether to add hydrogens to the molecule. Default is True.")
# @click.option("--default-params", default=None, help="Default embedding parameters to use. Default is ETKDGv3.")
@click.option("--use-random-coords", "-R", is_flag=True, default=False, help="Use random coordinates for embedding. Default is False.")
@click.option("--enforce-chirality", "-C", is_flag=True, default=False, help="Enforce chirality during embedding. Default is False.")
@click.option("--ignore-smoothing-failures", is_flag=True, default=True, help="Ignore smoothing failures during embedding. Default is True.")
@click.option("--timeout", default=10, help="Timeout for embedding in seconds. Default is 10.")
@click.option("--num-threads", default=4, help="Number of threads for embedding. Default is 4.")
@click.option("--use-basic-knowledge", "-K", is_flag=True, default=True, help="Use basic knowledge during embedding. Default is True.")
@click.option("--use-custom-bounds/--no-use-custom-bounds", is_flag=True, default=False, help="Use custom distance bounds from templates. Default is True.")
def embed_from_template(
    biln: str,
    template_str: str,
    output_path: Path,
    *args,
    mapping_ratios: List[Tuple[float, int]] = [(0.8, 10), (0.6, 10), (0.5, 30)],
    num_confs: int = 1,
    add_hs: bool = False,
    default_params: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
    use_random_coords: bool = False,
    enforce_chirality: bool = False,
    ignore_smoothing_failures: bool = True,
    use_basic_knowledge: bool = True,
    timeout: int = 10,
    num_threads: int = 4,
    use_custom_bounds: bool = False,
    **kwargs
):
    """
    Generate a conformer for a molecule given a template structure using backbone atom mapping.
    
    Args:
        biln (str): The biln string representing the molecule.
        template_str (str): The template specification string.
        output_path (Path): The path to save the output PDB file.
    """
    # SETUP ATOM MAPPINGS AND TEMPLATES
    print("Setting up atom mappings and templates...")

    # 1. Build pyPept molecule
    rd_mol, pp_mol, pp_seq = get_molecule(biln)
    write_pdb(rd_mol, Path(output_path) / "prefit_initial.pdb")

    # 2. Number of chains from sequence (or pp_mol)
    n_chains = pp_seq.s_chains['s_nChains']


    # 5. Parse template string per chain (some entries may be None)
    specs_by_chain: List[Optional[TemplateSpec]] = parse_template_string_per_chain(
        template_str, n_chains=n_chains
    )

    # 6. Load only non-None templates, but remember which chain they belong to
    chain_spec_pairs = [(chain_idx, spec)
                        for chain_idx, spec in enumerate(specs_by_chain)
                        if spec is not None]
    templates_list = load_templates_from_specs([spec for _, spec in chain_spec_pairs])

    # Map back to chains
    templates_by_chain: Dict[int, Template] = {}
    for (chain_idx, _), template in zip(chain_spec_pairs, templates_list):
        templates_by_chain[chain_idx] = template
        write_pdb(template.rdmol, Path(output_path) / f"prefit_template_chain_{chain_idx}.pdb")


    # 7. Get backbones per chain from pyPept molecule
    template_offsets = [
        spec.offset if spec is not None else 0 for spec in specs_by_chain
    ]
    backbone_by_chain = get_backbones(
        molecule=pp_mol,
        template_offsets=template_offsets,
    )

    # 8. Determine match lengths only for chains that have templates
    overlap_match_lengths: Dict[int, int] = {}
    for chain_idx, template in templates_by_chain.items():
        bb_chain = backbone_by_chain[chain_idx]
        match_len = _get_overlap_match_lengths(bb_chain, template.bb_atoms)
        overlap_match_lengths[chain_idx] = match_len

    # 9. Build backbone atom mappings only for templated chains
    atom_mappings_by_chain: Dict[int, AtomMapping] = {}
    for chain_idx, bb_chain in backbone_by_chain.items():
        template = templates_by_chain.get(chain_idx)
        if template is None:
            continue  # no template for this chain
        match_length = overlap_match_lengths[chain_idx]
        atom_mapping = _set_atom_mapping(
            backbone_chain=bb_chain,
            template=template,
            match_length=match_length
        )
        atom_mappings_by_chain[chain_idx] = atom_mapping


    # 1. Generate the custom bounds matrix
    if use_custom_bounds:
        print("Updating distance bounds matrix from templates...")
        custom_bounds = update_bounds_matrix_from_templates(
                rd_mol, 
                atom_mappings_by_chain, 
                templates_by_chain
            )
        plot_bounds_matrix(rd_mol, custom_bounds, title="Constraint Matrix: Linker Region Analysis")


    # Set parameters for iterative embedding
    parameters = set_parameters(
        method=default_params,  # ETKDGv3
        useRandomCoords=use_random_coords,
        trackFailures=kwargs.get("trackFailures", True),
        enforceChirality=enforce_chirality,
        ignoreSmoothingFailures=ignore_smoothing_failures,
        useBasicKnowledge=use_basic_knowledge,
        timeout=timeout,
        numThreads=num_threads,
        bounds=custom_bounds if use_custom_bounds else None,
    )
    
    if use_custom_bounds:
        plot_bounds_matrix(rd_mol, custom_bounds, title="Constraint Matrix: Linker Region Analysis", output_path=Path(output_path) / "bounds_matrix.png")


    
    coord_maps = [ mapping.position_map for mapping in atom_mappings_by_chain.values() ]

    # Add hydrogens if specified
    if add_hs:
        rd_mol = Chem.AddHs(rd_mol)
    
    success = embed_with_iterative_coordmap(
        rd_mol,
        coord_maps,
        parameters=parameters,
        mapping_ratios=mapping_ratios,
        numConfs=num_confs,
    )
    
    if not success:
        print("All embedding attempts failed.")
    else:
        print("Embedding succeeded.")
        if parameters.useRandomCoords is False:
            # Align first chain of molecule to its template using index map
            chain_id = list(templates_by_chain.keys())[0]
            index_map = atom_mappings_by_chain[chain_id].index_map
            template = templates_by_chain[chain_id]
            # Aign molecule to template for each possible conformer
            for conf_id in range(rd_mol.GetNumConformers()):
                rms = AllChem.AlignMol(
                    rd_mol,
                    template.rdmol,
                    atomMap=index_map,
                    prbCid=conf_id,
                    refCid=0,
                )
                print(f"RMSD after alignment (confId={conf_id}): {rms:.3f} Å")

        # Write embedded structure
        write_pdb(rd_mol, Path(output_path) / "prefit_final_embedded.pdb")


if __name__ == "__main__":
    embed_from_template()


    """    TEST CASES
    ###############################
python conformer.py "M-A-A-A-G-A-K-D-R-G-E-T-A" "9rv6_A_1-30_0" "../prototypes/data/" --num-confs 2 --use-random-coords
python conformer.py "P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C" "1crn_A_5-20_0.none" "../prototypes/data/" --num-confs 3 --use-random-coords
python conformer.py "P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C" "none.1crn_A_5-20_0" "../prototypes/data/" --num-confs 3 --use-random-coords
python conformer.py "P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C" "1crn_A_5-20_0.1crn_A_21-40_0" "../prototypes/data/" --num-confs 2 -R"

python conformer.py "P-A-A-A-G-A-C(1,3)-D-R-G-E-T-A.S-N-F-N-V-C(1,3)-R-L-P-G-A-F-H-N-I-L-A" "9rv6_A_18-30_0.9rv6_A_96-110_0" "../prototypes/data/"  @FAILURE
python conformer.py "P-A-A-A-G-A-C(1,3)-D-R-G-E-T-A.S-N-F-N-V-C(1,3)-R-L-P-G-A-F-H-N-I-L-A" "1crn_A_5-20_0.9rv6_A_96-110_0" "../prototypes/data/"   @FAILURE

python conformer.py "P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).S(1,1)-N-F-N-V-K-R-L-P-G-A-F-H-N-I-L-A" "9rv6_A_18-30_0.none" "../prototypes/data/" -R
python conformer.py "P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).S(1,1)-N-F-N-V-K-R-L-P-G-A-F-H-N-I-L-A" "none.9rv6_A_18-30_0" "../prototypes/data/" -R
python conformer.py "P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).G(1,1)-G-G-G-G(2,2).R(2,1)-L-P-G-A-F-H-N-I-L-A" "9rv6_A_18-30_0.none.9rv6_A_55-69_0" "../prototypes/data/" -R

python conformer.py "P-S-I-V-A-R-S-N-F-V-C-R-L-P-G.P-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C" "1crn_A_5-20_0.none" "../prototypes/data/" -R


biln = "P-S-I-V-A-R-S-N-F-V-C-R-L-P-G.P-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C"
template_str = "1crn_A_5-20_0.none"
output_path = pdb_ref

    """