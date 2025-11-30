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
    parameters = kwargs.get('method', AllChem.ETKDGv3())
    parameters.randomSeed = kwargs.get('randomSeed', 0xF00D)
    parameters.useRandomCoords = kwargs.get('useRandomCoords', True)  # True, False
    parameters.enforceChirality = kwargs.get('enforceChirality', False)
    parameters.verbose = kwargs.get('verbose', False)
    parameters.trackFailures = kwargs.get('trackFailures', False)
    parameters.timeout = kwargs.get('timeout', 10)  # seconds
    if 'cmap' in kwargs and kwargs['cmap']:
        parameters.SetCoordMap(kwargs['cmap'])
    if 'bounds' in kwargs and kwargs['bounds']:
        DistanceGeometry.DoTriangleSmoothing(kwargs['bounds'])
        parameters.SetBoundsMat(kwargs['bounds'])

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


if __name__ == "__main__":
    # frag1: A-G-A-T, DSSP: H-H-H-H
    dssp = "HHHHHHHHHH"
    # dssp = "EEEEEEEEEE"
    frag, molecule, seq = get_molecule("A-G-A-P-A-A-G-A-G-A")

    mol = molecule.mol
    frag, bb, cons = minimize_fragment_with_dssp(mol, dssp_labels=dssp, maxIters=1000)

    AllChem.MMFFOptimizeMolecule(frag, maxIters=2000)
    pdb_string = Chem.MolToPDBBlock(frag)


    pdb_ref = ROOT_PATH / "data"
    with open(pdb_ref / "frag_dssp.pdb", "w") as f:
        f.write(pdb_string)

# --------------------------------------------------------------------------
# -------------- Testing backbone map from unlinked fragments --------------
# --------------------------------------------------------------------------

    romol, molecule, seq = get_molecule("P-A-K(1,3)-A-A-G-A-D.A(1,1)-G-A-H-E")
    bounds = Chem.rdDistGeom.GetMoleculeBoundsMatrix(romol)
    dssp = ["HHHHHHHH", "LLLLL"]  # by chain "LLLLL", "EEEEE", "HHHHH"
    backbone_smiles = Chem.MolFromSmiles("NCC(=O)")
    backbone_atoms = romol.GetSubstructMatches(backbone_smiles)

    fragments = Chem.GetMolFrags(romol, asMols=False, sanitizeFrags=False)
    print(len(fragments), "fragments found")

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

    cmap = None
    for i, chain in enumerate(backbone_by_chain.values()):
        print(f"Chain {i}, length {len(chain)}")
        if 'L' in dssp[i]:
            preset_backbone_dihedrals(romol, chain, dssp[i])
            conf = romol.GetConformer()
            cmap = build_coordmap_for_chain(romol, chain, atoms=["CA","N","C","O"])
        else:
            conf = None
        constraints = get_dssp_constraints(backbone=chain, dssp_labels=dssp[i], ref_conf=conf)
        set_constraints_to_bounds(bounds, constraints)

    # Generate 3D conformation with constraints
    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = 0xF00D
    parameters.useRandomCoords = True
    parameters.enforceChirality = True
    DistanceGeometry.DoTriangleSmoothing(bounds)
    parameters.SetBoundsMat(bounds)
    if cmap:
        parameters.SetCoordMap(cmap)

    AllChem.EmbedMolecule(romol, parameters)
    pdb_string = Chem.MolToPDBBlock(romol)
    pdb_ref = ROOT_PATH / "data"
    with open(pdb_ref / "peptide_dssp_by_chain.pdb", "w") as f:
        f.write(pdb_string)

    # Write mpdb with all conformers
    conf_ids = AllChem.EmbedMultipleConfs(romol, numConfs=10, params=parameters)
    pdb_string = Chem.MolToPDBBlock(romol, confId=-1)
    with open(pdb_ref / "peptide_dssp_by_chain_multiple.pdb", "w") as f:
        f.write(pdb_string)

# --------------------------------------------------------------------------
# ----------- Testing backbone map to 3D template for one chain ------------
# --------------------------------------------------------------------------

    backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    # backbone_smiles = Chem.MolFromSmiles("NCC(=O)")

    offset = 6
    # get pypept molecule
    romol, molecule, seq = get_molecule("dT-dT-dC-C-P-S-I-V-A-R-S-N-A-A-A-A-A-A")
    romol, molecule, seq = get_molecule("G(1,1)-A-F-V-G-Q-P-C(1,3)-A-V-N-P-L-G-R-E-I-Q-G")

    dssp = ["LLLLLLLLLLLLLLLLLL", "EEEEE"]  # by chain 'EEEEEEEEEEEEEEEEEE', "HHHHHHHHHHHHHHHHHH", "LLLLLLLLLLLLLLLLLL", "------------------

    # get backbone atoms from molecule
    bb_romol_atoms = romol.GetSubstructMatches(backbone_smarts)
    if offset > 0 and len(bb_romol_atoms) > offset:
        bb_romol_atoms_offset = bb_romol_atoms[offset:]
    else:
        bb_romol_atoms_offset = bb_romol_atoms

    # get template fragment from PDB
    pdb_id = "2LX6"
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_source = requests.get(url).text

    mol_template, amap, pdb_block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id="A",
        residues="1-19",
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )

    # get backbone atoms from molecule
    bb_template_atoms = mol_template.GetSubstructMatches(backbone_smarts)

    # determine match length
    match_length = min(len(bb_romol_atoms_offset), len(bb_template_atoms))    
    
    # use first chain's DSSP and mask dssp overlapping with template later
    dssp_segment = dssp[0]
    dssp_segment_masked = []
    for i, letter in enumerate(dssp_segment):
        if i < offset or i >= offset + match_length:
            dssp_segment_masked.append(letter)
        else:
            dssp_segment_masked.append("-")

    # map pypept bb_atoms to template bb_atoms coordinates
    conformer_template = mol_template.GetConformer()
    cmap = {}
    for i in range(match_length):
        bb_atom = bb_romol_atoms_offset[i]
        tgt_bb_atom = bb_template_atoms[i]
        for j, atom_idx in enumerate(bb_atom):
            tgt_atom_idx = tgt_bb_atom[j]
            p = conformer_template.GetAtomPosition(int(tgt_atom_idx))
            cmap[int(atom_idx)] = Point3D(p.x, p.y, p.z)

    # get pairwise distance bounds matrix
    bounds = Chem.rdDistGeom.GetMoleculeBoundsMatrix(romol)
    
    # derive some constraints from template to help guide embedding
    constraints = get_distance_constraints(
        query_backbone=bb_romol_atoms_offset,
        target_backbone=bb_template_atoms,
        target_conformer=conformer_template,
    )
    set_constraints_to_bounds(bounds, constraints)

    # apply constraints from DSSP to non-matching regions if any
    cmap_dihedrals = {}
    extended_conf = None
    if any(x != '-' for x in dssp_segment_masked):
    #     if 'L' in dssp_segment_masked:
    #         preset_backbone_dihedrals(romol, bb_romol_atoms, dssp_segment_masked)
    #         extended_conf = romol.GetConformer()
    #         # cmap_dihedrals = build_coordmap_for_chain(romol, bb_romol_atoms)
    #     else:
    #         extended_conf = None
        dssp_constraints = get_dssp_constraints(
            backbone=bb_romol_atoms,
            dssp_labels=dssp_segment_masked,
            ref_conf=extended_conf
        )
        set_constraints_to_bounds(bounds, dssp_constraints)

    merged_cmap = {**cmap_dihedrals, **cmap}  # keys from cmap take precedence
    cmap = merged_cmap
    
    # selected_cmap_keys = random.sample(list(cmap.keys()), k=int(len(cmap)*0.4))
    # selected_cmap = {k: cmap[k] for k in selected_cmap_keys}
    
    # parameters = set_parameters(
    #     method=AllChem.ETKDGv3(),
    #     useRandomCoords=True,
    #     cmap=selected_cmap,
    # )
    # AllChem.EmbedMolecule(romol, parameters)
    # write_pdb(romol, ROOT_PATH / "data" / "peptide_pdb-template_preembed.pdb")
    

    # Generate 3D conformation with constraints
    parameters = AllChem.ETKDGv3()  # ETKDGv3, KDG
    parameters.randomSeed = 0xF00D
    parameters.useRandomCoords = True  # True, False
    parameters.enforceChirality = False
    parameters.verbose = False
    if cmap:
        parameters.SetCoordMap(cmap)
    DistanceGeometry.DoTriangleSmoothing(bounds)
    parameters.SetBoundsMat(bounds)


    # embed with time computation duration
    import time
    for i in range(1):
        print(f"Embedding trial {i+1}...")
        start_time = time.time()
        AllChem.EmbedMolecule(romol, parameters)
        end_time = time.time()
        print(f"Embedding completed in {end_time - start_time:.2f} seconds.")
        if any(x != '-' for x in dssp_segment_masked):
            preset_backbone_dihedrals(romol, bb_romol_atoms, dssp_segment_masked)
            
        # align molecule to template
        atom_map_pairs = [
            (q_idx, t_idx)
            for q_tuple, t_tuple in zip(bb_romol_atoms_offset[:match_length], bb_template_atoms)
            for q_idx, t_idx in zip(q_tuple, t_tuple)
            if q_idx is not None and t_idx is not None
        ]
        AllChem.AlignMol(romol, mol_template, atomMap=atom_map_pairs)
        get_rms(
            romol,
            mol_template,
            query_indices=list(chain_ittertools.from_iterable(bb_romol_atoms_offset[:match_length])),
            target_indices=list(chain_ittertools.from_iterable(bb_template_atoms[:match_length]))
        )
        
        # write pdb
        pdb_string = Chem.MolToPDBBlock(romol)
        pdb_ref = ROOT_PATH / "data"
        with open(pdb_ref / "peptide_pdb-template.pdb", "w") as f:
            f.write(pdb_string)
        
    # generate multiple conformers
    conf_ids = AllChem.EmbedMultipleConfs(romol, numConfs=10, params=parameters)
    conf_molecules = []
    for conf_id in conf_ids:
        conformer = romol.GetConformer(conf_id)
        conf_mol = Chem.Mol(romol)
        conf_mol.RemoveAllConformers()
        conf_mol.AddConformer(Chem.Conformer(conformer))
        if any(x != '-' for x in dssp_segment_masked):
            preset_backbone_dihedrals(conf_mol, bb_romol_atoms, dssp_segment_masked)

        # align molecule to template
        atom_map_pairs = [
            (q_idx, t_idx)
            for q_tuple, t_tuple in zip(bb_romol_atoms_offset[:match_length], bb_template_atoms)
            for q_idx, t_idx in zip(q_tuple, t_tuple)
            if q_idx is not None and t_idx is not None
        ]
        AllChem.AlignMol(conf_mol, mol_template, atomMap=atom_map_pairs)
        get_rms(
            conf_mol,
            mol_template,
            query_indices=list(chain_ittertools.from_iterable(bb_romol_atoms_offset[:match_length])),
            target_indices=list(chain_ittertools.from_iterable(bb_template_atoms[:match_length]))
        )
        conf_molecules.append(conf_mol)
        
    # write multiple pdb file ; each model is separated by ENDMDL
    pdb_ref = ROOT_PATH / "data"
    pdb_strings = []
    with open(pdb_ref / "peptide_pdb-template_multiple.pdb", "w") as f:
        for i, conf_mol in enumerate(conf_molecules):
            pdb_string = Chem.MolToPDBBlock(conf_mol, confId=-1)
            pdb_string = f"MODEL     {i+1}\n" + pdb_string.replace("END\n", "") + f"ENDMDL\n"
            pdb_strings.append(pdb_string)
        f.writelines(pdb_strings)


        
    # pdb_string = Chem.MolToPDBBlock(copy_romol, confId=-1)
    # with open(pdb_ref / "peptide_pdb-template_multiple.pdb", "w") as f:
    #     f.write(pdb_string)
            
            

# --------------------------------------------------------------------------
# --------- Testing backbone map to 3D template for multiple chains --------
# --------- STRATEGY 1: EMBEDDING WITH SIMULTANEOUSLY MAPPED CHAINS --------
# --------------------------------------------------------------------------
    backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    # get template fragment from PDB
    pdb_id = "9RV6" # "1CRN"
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_source = requests.get(url).text
    
    mol_template1, amap, pdb_block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id="A",
        residues="4-15",
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )
    
    mol_template2, amap, pdb_block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id="A",
        residues="16-27",
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )

    offset = 0
    # get pypept molecule
    # romol, molecule, seq = get_molecule("P-A-A-A-G-A-K(1,3)-D.S(1,1)-N-F-N-V-C-R-L-P-G")
    romol, molecule, seq = get_molecule("P-A-A-A-G-A-K-D-G-R-E-A(1,2).S(1,1)-N-F-N-V-C-R-L-P-G")
    
    # get backbone atoms by chain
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


    # get backbone atoms from templates
    bb_atoms_template1 = mol_template1.GetSubstructMatches(backbone_smarts)
    bb_atoms_template2 = mol_template2.GetSubstructMatches(backbone_smarts)

    # determine match length
    match_length_1 = min(len(backbone_by_chain.get(0)), len(bb_atoms_template1))
    match_length_2 = min(len(backbone_by_chain.get(1)), len(bb_atoms_template2))
    
    # map pypept bb_atoms to template bb_atoms coordinates
    conformer_template_1 = mol_template1.GetConformer()
    conformer_template_2 = mol_template2.GetConformer()
    
    cmap_1 = {}
    for i in range(match_length_1):
        bb_atom = backbone_by_chain.get(0)[i]
        tgt_bb_atom = bb_atoms_template1[i]
        for j, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[j]
            p = conformer_template_1.GetAtomPosition(int(tgt_atom_idx))
            cmap_1[int(atom_idx)] = Point3D(p.x, p.y, p.z)
            
    cmap_2 = {}
    for i in range(match_length_2):
        bb_atom = backbone_by_chain.get(1)[i]
        tgt_bb_atom = bb_atoms_template2[i]
        for j, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[j]
            p = conformer_template_2.GetAtomPosition(int(tgt_atom_idx))
            cmap_2[int(atom_idx)] = Point3D(p.x, p.y, p.z)

    # align molecule to template
    at_idx_chain_1 = [tuple(x.values()) for x in backbone_by_chain[0][:match_length_1]]
    atom_map_pairs_1 = [
        (q_idx, t_idx)
        for q_tuple, t_tuple in zip(at_idx_chain_1, bb_atoms_template1[:match_length_1])
        for q_idx, t_idx in zip(q_tuple, t_tuple)
        if q_idx is not None and t_idx is not None
    ]

    at_idx_chain_2 = [tuple(x.values()) for x in backbone_by_chain[1][:match_length_2]]
    atom_map_pairs_2 = [
        (q_idx, t_idx)
        for q_tuple, t_tuple in zip(at_idx_chain_2, bb_atoms_template2[:match_length_2])
        for q_idx, t_idx in zip(q_tuple, t_tuple)
        if q_idx is not None and t_idx is not None
    ]


    mapping_ratio = 0.8
    res = -1
    while mapping_ratio >= 0.1 and res == -1:
        max_attempts = 20
        for attempt in range(max_attempts):

            # create cmap from both chains; select random atoms from both cmaps
            selected_cmap_keys_1 = random.sample(list(cmap_1.keys()), k=int(len(cmap_1) * mapping_ratio))
            selected_cmap_keys_2 = random.sample(list(cmap_2.keys()), k=int(len(cmap_2) * mapping_ratio))
            selected_cmap = {}
            for key in selected_cmap_keys_1:
                selected_cmap[key] = cmap_1[key]
            for key in selected_cmap_keys_2:
                selected_cmap[key] = cmap_2[key]
            
            # set parameters with selected cmap
            parameters_1 = set_parameters(
                # clearConfs=True,
                useRandomCoords=True,
                cmap=selected_cmap,
                trackFailures=True,
            )

            seed =  random.randint(0, 2**16)
            parameters_1.randomSeed = (attempt+1) * seed
            start_time = time.time()
            print(f"Embedding attempt {attempt+1}...")
            res = AllChem.EmbedMolecule(romol, parameters_1)
            if res == 0:
                end_time = time.time()
                print(f"Embedding succeeded in {end_time - start_time:.2f} seconds.")

                # align molecule to template if useRandomCoords=False
                if parameters_1.useRandomCoords == False:
                    AllChem.AlignMol(romol, mol_template1, atomMap=atom_map_pairs_1)
                    get_rms(
                        romol,
                        mol_template1,
                        query_indices=list(chain_ittertools.from_iterable(at_idx_chain_1)),
                        target_indices=list(chain_ittertools.from_iterable(bb_atoms_template1[:match_length_1]))
                    )

                    AllChem.AlignMol(romol, mol_template2, atomMap=atom_map_pairs_2)
                    get_rms(
                        romol,
                        mol_template2,
                        query_indices=list(chain_ittertools.from_iterable(at_idx_chain_2)),
                        target_indices=list(chain_ittertools.from_iterable(bb_atoms_template2[:match_length_2]))
                    )

                pdb_string = Chem.MolToPDBBlock(romol)
                pdb_ref = ROOT_PATH / "data"
                with open(pdb_ref / "peptide_pdb-template_by_chain.pdb", "w") as f:
                    f.write(pdb_string)
                break
            else:
                print(f"Embedding failed (seed={parameters_1.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")
        else:
            print(f"Embedding failed after {max_attempts} attempts. Now reducing mapping ratio to {mapping_ratio - 0.1:.2f} and retrying...")
            mapping_ratio -= 0.1


# --------------------------------------------------------------------------
# --------- Testing backbone map to 3D template for multiple chains --------
# --------- STRATEGY 2: EMBEDDING WITH SEQUENTIAL MAPPING OF CHAINS --------
# --------------------------------------------------------------------------

    # backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    # get template fragment from PDB
    pdb_id = "9RV6" # "1CRN"
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_source = requests.get(url).text
    
    mol_template1, amap, pdb_block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id="A",
        residues="8-19",
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )
    
    mol_template2, amap, pdb_block = load_template_fragment_as_rdkit(
        pdb_source=pdb_source,
        chain_id="A",
        residues="20-31",
        keep_hetatm=False,
        sanitize=True,
        remove_hs=False,
    )


    offset = 0
    # get pypept molecule
    # romol, molecule, seq = get_molecule("P-A-A-A-G-A-K(1,3)-D.S(1,1)-N-F-N-V-C-R-L-P-G")
    romol, molecule, seq = get_molecule("P-A-A-A-G-A-K-D-G-R-E-A(1,2).S(1,1)-N-F-N-V-C-R-L-P-G-A-G-T-E")
    romol, molecule, seq = get_molecule("P-A-A-A-G-A-K(1,3)-D-G-R-E-A.S(1,1)-N-F-N-V-C-R-L-P-G-A-G-T-E")
    romol, molecule, seq = get_molecule("P(1,1)-A-A-A-G-A-K-D-G-R-E-A(2,2).S(2,1)-N-F-N-V-C-R-L-P-G-A-G-T-E(1,2)")


    
    # get backbone atoms by chain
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


    # get backbone atoms from templates
    bb_atoms_template1 = mol_template1.GetSubstructMatches(backbone_smarts)
    bb_atoms_template2 = mol_template2.GetSubstructMatches(backbone_smarts)

    # determine match length
    match_length_1 = min(len(backbone_by_chain.get(0)), len(bb_atoms_template1))
    match_length_2 = min(len(backbone_by_chain.get(1)), len(bb_atoms_template2))
    
    # map pypept bb_atoms to template bb_atoms coordinates
    conformer_template_1 = mol_template1.GetConformer()
    conformer_template_2 = mol_template2.GetConformer()
    
    cmap_1 = {}
    for i in range(match_length_1):
        bb_atom = backbone_by_chain.get(0)[i]
        tgt_bb_atom = bb_atoms_template1[i]
        for j, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[j]
            p = conformer_template_1.GetAtomPosition(int(tgt_atom_idx))
            cmap_1[int(atom_idx)] = Point3D(p.x, p.y, p.z)

    # embed first chain
    parameters = set_parameters(
        clearConfs=True,
        useRandomCoords=True,
        cmap=cmap_1,
        trackFailures=True,
    )
    AllChem.EmbedMolecule(romol, parameters)        
    write_pdb(romol, pdb_ref / "peptide_pdb-template_chain_1.pdb")
        
    
    # align chain 2 to template 2
    at_idx_chain_2 = [tuple(x.values()) for x in backbone_by_chain[1][:match_length_2]]
    atom_map_pairs_2 = [
        (q_idx, t_idx)
        for q_tuple, t_tuple in zip(at_idx_chain_2, bb_atoms_template2[:match_length_2])
        for q_idx, t_idx in zip(q_tuple, t_tuple)
        if q_idx is not None and t_idx is not None
    ]
    
    rms = AllChem.AlignMol(romol, mol_template2, atomMap=atom_map_pairs_2[:5])
    write_pdb(romol, pdb_ref / "peptide_pdb-template_chain_2_aligned.pdb")
    
    # remap chain_1 to its own current positions (since alignment have moved it)
    cmap_1_aligned = {}
    for i in range(match_length_1):
        bb_atom = backbone_by_chain.get(0)[i]
        for j, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            p = romol.GetConformer().GetAtomPosition(int(atom_idx))
            cmap_1_aligned[int(atom_idx)] = Point3D(p.x, p.y, p.z)

    # map pypept bb_atoms to template bb_atoms coordinates for second chain
    cmap_2 = {}
    for i in range(match_length_2):
        bb_atom = backbone_by_chain.get(1)[i]
        tgt_bb_atom = bb_atoms_template2[i]
        for j, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[j]
            p = conformer_template_2.GetAtomPosition(int(tgt_atom_idx))
            cmap_2[int(atom_idx)] = Point3D(p.x, p.y, p.z)


    # create cmap from both chains; select random atoms from both cmaps
    mapping_ratio = 0.5
    selected_cmap_keys_1 = random.sample(list(cmap_1_aligned.keys()), k=int(len(cmap_1_aligned) * mapping_ratio))
    selected_cmap_keys_2 = random.sample(list(cmap_2.keys()), k=int(len(cmap_2) * mapping_ratio))
    selected_cmap = {}
    for key in selected_cmap_keys_1:
        selected_cmap[key] = cmap_1_aligned[key]
    for key in selected_cmap_keys_2:
        selected_cmap[key] = cmap_2[key]
    
    parameters = set_parameters(
        useRandomCoords=True,
        cmap=selected_cmap,
        trackFailures=True,
        randomSeed=random.randint(0, 2**16),
    )
    AllChem.EmbedMolecule(romol, parameters)
    write_pdb(romol, pdb_ref / "peptide_pdb-template_both_chains.pdb")
    
    AllChem.MMFFOptimizeMolecule(romol)
    write_pdb(romol, pdb_ref / "peptide_pdb-template_both_chains_optimized.pdb")


    # remap atom
"""
pymol cmd lines
set cartoon_transparency, 0.5, 9RV6
create obj4-15, resi 4-15 in 9RV6
create obj71-80, resi 71-80 in 9RV6
load /home/nche/projects/pypept-api/app/prototypes/data/peptide_pdb-
"""


# --------------------------------------------------------------------------
# --------- Implement embedding logic including each constraints -----------
# --------------------------------------------------------------------------


rd_mol, pp_mol, pp_seq = get_molecule("T-T-C-C-P-S-I-V-A-R(1,2).A(1,1)-G-A-H-E-G-R-T")
# rd_mol, pp_mol, pp_seq = get_molecule("T-T-C-C-P-S-I-V-A-R-A-G-A-H-E-G-R-T")
dssp_str = "HHHHHHHH.LLLLL"
template_str =  "1crn_A_1-10_0.1crn_A_22-30_0"  # PDBID_CHAINID_START-END_OFFSET
# template_str =  "1crn_A_1-18_5"  # PDBID_CHAINID_START-END_OFFSET

# write rdmol to pdb for reference
write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_initial.pdb")

n_chains = pp_seq.s_chains['s_nChains']
fragments = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
n_fragments = len(fragments)

if not dssp_str and not template_str:
    parameters = set_parameters(
        method=AllChem.ETKDGv3(),
        useRandomCoords=True,
        enforceChirality=False
    )
    AllChem.EmbedMolecule(rd_mol, parameters)
    write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_no_constraints.pdb")
    # exit(0)


elif dssp_str and not template_str:
    # Split DSSP and template strings by chain and limit to number of chains
    dssp_by_chain = dssp_str.split(".")[:n_chains] if dssp_str else []

    # Ensure DSSP lengths match chain lengths
    for chain_idx in range(n_chains):
        dssp_by_chain[chain_idx] = dssp_by_chain[chain_idx][:len(pp_seq.s_chains['s_monomerIDs'][chain_idx])]

    # Get backbone atoms by chain from pypept molecule
    backbone_by_chain = get_backbones(molecule=pp_mol)

    # Get bounds matrix
    bounds = Chem.rdDistGeom.GetMoleculeBoundsMatrix(rd_mol)

    # Apply DSSP constraints by chain
    for chain_idx in range(n_chains):
        if chain_idx >= len(dssp_by_chain):
            continue
        dssp_chain = dssp_by_chain[chain_idx]
        backbone_chain = backbone_by_chain.get(chain_idx, [])
        if not backbone_chain:
            continue
        dssp_constraints = get_dssp_constraints(
            backbone=backbone_chain,
            dssp_labels=dssp_chain,
            ref_conf=None
        )
        set_constraints_to_bounds(bounds, dssp_constraints)

    # Apply bounds smoothing
    DistanceGeometry.DoTriangleSmoothing(bounds)

    # Set embedding parameters
    parameters = set_parameters(
        method=AllChem.ETKDGv3(),
        useRandomCoords=True,
        enforceChirality=False
    )
    parameters.SetBoundsMat(bounds)

    # Embed molecule
    AllChem.EmbedMolecule(rd_mol, parameters)
    write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_dssp_only.pdb")

elif template_str and not dssp_str:
    # Set template specs
    specs = _parse_template_string(template_str)

    # Get backbone atoms by chain from pypept molecule
    backbone_by_chain = get_backbones(molecule=pp_mol)

    # Load templates
    templates = load_templates_from_specs(specs)

    # Write out loaded templates for verification
    for i, template in enumerate(templates):
        write_pdb(template.rdmol, ROOT_PATH / "data" / f"peptide_template_chain_{i}.pdb")

    # Adjust backbone_by_chain atoms with offsets from specs
    for i, spec in enumerate(specs):
        if spec.offset and i in backbone_by_chain:
            backbone_atoms = backbone_by_chain[i]
            if len(backbone_atoms) > spec.offset:
                backbone_by_chain[i] = backbone_atoms[spec.offset:]
            else:
                backbone_by_chain[i] = []

    # Get minimum match length across all chains
    overlap_match_lengths = []
    for i, spec in enumerate(specs):
        backbone_chain = backbone_by_chain.get(i, [])
        template_backbone = templates[i].bb_atoms
        match_length = min(len(backbone_chain), len(template_backbone))
        overlap_match_lengths.append(match_length)

    # Map query backbone atoms to their respective template coordinates
    atom_mappings: List[AtomMapping] = []
    for i, bb_atoms in enumerate(backbone_by_chain.values()):
        template = templates[i]
        match_length = overlap_match_lengths[i]
        atom_mapping = _set_atom_mapping(
            backbone_chain=bb_atoms,
            template=template,
            match_length=match_length
        )
        atom_mappings.append(atom_mapping)

    # Preset backbone dihedrals from first template as initial guess
    rd_mol = _preset_dihedral_torsions_from_specs(
        rd_mol=rd_mol,
        backbone_by_chain=backbone_by_chain,
        templates=templates,
        overlap_match_lengths=overlap_match_lengths
    )

    # Align each template on its respective backbone chain for better starting pose
    for i, atom_mapping in enumerate(atom_mappings):
        template = templates[i]
        atom_map_pairs = atom_mapping.index_map
        rms = AllChem.AlignMol(template.rdmol, rd_mol, atomMap=[(x[1], x[0]) for x in atom_map_pairs])
        print(f"Initial alignment RMS to template {i}: {rms}")
        # Write pre-aligned structure for verification
        write_pdb(template.rdmol, ROOT_PATH / "data" / f"peptide_template_chain_{i}_prealigned.pdb")

    # rd_mol = _minimize_with_torsion_constraints(
    #     rd_mol=rd_mol,
    #     backbone_by_chain=backbone_by_chain,
    #     templates=templates,  # use first template for preset
    #     overlap_match_lengths=overlap_match_lengths,
    #     maxIters=10
    # )

    rd_mol = Chem.AddHs(rd_mol, addCoords=True, explicitOnly=False)
    # Write preset dihedral structure for verification
    write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_preset_dihedrals.pdb")

    # Try embedding with decreasing mapping ratios
    mapping_ratios = [(0.6, 20), (0.5, 40), (0.4, 30), (0.3, 30)]
    if pp_seq.s_chains['s_nChains'] == 1:
        mapping_ratios.insert(0, (0.8, 10))
    res = -1
    for mapping_ratio, attempts in mapping_ratios:
        if res == 0:
            break
        for attempt in range(attempts):
            # Create combined cmap with selected atoms from each chain
            combined_cmap: Dict[int, Point3D] = {}
            for atom_mapping in atom_mappings:
                n_select = int(len(atom_mapping.position_map) * mapping_ratio)
                selected_keys = random.sample(list(atom_mapping.position_map.keys()), k=n_select)
                for key in selected_keys:
                    combined_cmap[key] = atom_mapping.position_map[key]

            # Set embedding parameters
            parameters = set_parameters(
                useRandomCoords=True,
                cmap=combined_cmap,
                trackFailures=True,
                enforceChirality=False,
                ignoreSmoothingFailures=True,
            )
            seed = random.randint(0, 2**16)
            parameters.randomSeed = (attempt + 1) * seed

            # Embed molecule
            print(f"Embedding attempt {attempt+1} with mapping ratio {mapping_ratio}...")
            res = AllChem.EmbedMolecule(rd_mol, parameters)
            if res == 0:
                print(f"Embedding succeeded.")                
                if parameters.useRandomCoords == False:
                    for i, spec in enumerate(specs):
                        template = templates[i]
                        atom_map_pairs = atom_mappings[i].index_map[:overlap_match_lengths[i]*4]
                        rms = AllChem.AlignMol(rd_mol, template.rdmol, atomMap=atom_map_pairs)
                        print(f"Alignment RMS for chain {i} to {specs[i]}: {rms}")
                write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_template_only.pdb")
                break
            else:
                print(f"Embedding failed (seed={parameters.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")


    rd_mol = _minimize_with_torsion_constraints(
        rd_mol=rd_mol,
        backbone_by_chain=backbone_by_chain,
        templates=templates,  # use first template for preset
        overlap_match_lengths=overlap_match_lengths,
        maxIters=5
    )
    write_pdb(rd_mol, ROOT_PATH / "data" / "peptide_template_only_optimized.pdb")

    # Evaluate deviation from template positions
    for atom_mapping in atom_mappings:
        for atom_idx, position in atom_mapping.position_map.items():
            p = rd_mol.GetConformer().GetAtomPosition(int(atom_idx))
            d = position.Distance(Point3D(p.x, p.y, p.z))
            if d > 0.1:
                print(f"Atom {atom_idx} deviated by {d:.2f} Å from template position.")

    # Minimize with distance constraints to templates from extra points
    # Pre-fitting extra points at template positions and constraining them
    ffmp = AllChem.MMFFGetMoleculeProperties(rd_mol, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(rd_mol, ffmp)

    for i, atom_mapping in enumerate(atom_mappings):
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
                0.0,
                0.1,
                5000.0
            )

    ff.Initialize()

    pdb_frames = []
    for i in range(20):
        res = ff.Minimize(15)
        energy = ff.CalcEnergy()
        print(f"Minimization iteration {i+1}, energy: {energy:.4f} kcal/mol")

        block = Chem.MolToPDBBlock(rd_mol)
        block = f"MODEL     {i+1}\n{block.strip()}\nENDMDL\n"
        pdb_frames.append(block)

    out_path = ROOT_PATH / "data" / "peptide_template_only_optimized_with_extrapoints.pdb"
    with open(out_path, "w") as handle:
        handle.write("".join(pdb_frames))

    
    

    ffmp = AllChem.MMFFGetMoleculeProperties(rd_mol, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(rd_mol, ffmp)
    conformer = rd_mol.GetConformer()

    # Use a common high rigidity constant
    RIGIDITY_K = 1000.0 
    BOUND_SLACK = 0.05 # Tighter bound since we avoid bonded atoms

    for i, atom_mapping in enumerate(atom_mappings):
        
        # Start with all mapped atom indices for the current chain
        all_mapped_indices = list(atom_mapping.position_map.keys())
        
        # 2*4 means 2 residues * 4 backbone atoms (N, CA, C, O)
        
        # --- Filter Logic ---
        if i == 0:
            # Chain 0 (C-terminus linked): Exclude the last 2 residues
            core_indices = all_mapped_indices[:-8] 
        elif i == 1:
            # Chain 1 (N-terminus linked): Exclude the first 2 residues
            core_indices = all_mapped_indices[8:]

        # --- Apply Constraints ONLY to Non-Bonded Pairs in the Core ---
        for idx1, idx2 in combinations(core_indices, 2): # <-- Using filtered indices!
            
            # Check if atoms are covalently bonded. This prevents conflict with MMFF bond potential.
            atom1 = rd_mol.GetAtomWithIdx(int(idx1))
            atom2 = rd_mol.GetAtomWithIdx(int(idx2))
            if rd_mol.GetBondBetweenAtoms(atom1.GetIdx(), atom2.GetIdx()):
                continue # Skip bonded atoms (let MMFF handle them)
                
            # 1. Calculate the reference distance (from the current geometry, which aligns with template)
            p1 = conformer.GetAtomPosition(int(idx1))
            p2 = conformer.GetAtomPosition(int(idx2))
            target_dist = p1.Distance(p2)
            
            # 2. Add the constraint to enforce rigidity
            ff.AddDistanceConstraint(
                int(idx1),
                int(idx2),
                target_dist - BOUND_SLACK,
                target_dist + BOUND_SLACK,
                RIGIDITY_K
            )
    ff.Initialize()

    pdb_frames = []
    for i in range(100):
        res = ff.Minimize(20)
        energy = ff.CalcEnergy()
        print(f"Minimization iteration {i+1}, energy: {energy:.4f} kcal/mol")

        block = Chem.MolToPDBBlock(rd_mol)
        block = f"MODEL     {i+1}\n{block.strip()}\nENDMDL\n"
        pdb_frames.append(block)
    out_path = ROOT_PATH / "data" / "peptide_template_only_optimized_with_intrabackbone.pdb"
    with open(out_path, "w") as handle:
        handle.write("".join(pdb_frames))



def prefit_molecule_to_template(
    biln: str,
    template_str: str,
    output_path: Path,
):
    """
    Pre-fit a molecule to a template structure using backbone atom mapping.
    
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

    # 3. Collect all atom indices by chain from rd_mol
    all_atoms_by_chain = {}
    for chain_idx in range(n_chains):
        all_atoms_by_chain[chain_idx] = []
    for atom in rd_mol.GetAtoms():
        pdb_info = atom.GetPDBResidueInfo()
        chain_id = pdb_info.GetChainId()
        chain_idx = string.ascii_uppercase.index(chain_id)
        all_atoms_by_chain[chain_idx].append(atom.GetIdx())
        # print residue info, atom idx, name
        # print(f"Resname: {pdb_info.GetResidueName()} - Atom {atom.GetIdx()}: | name: {pdb_info.GetName().strip()} | chain: {chain_id}")

    # 4.Identify linker atom pairs bridging chains
    linkers: List[tuple[int,int]] = []
    for chain_idx in range(n_chains - 1):
        linkers += collect_linker_atoms(
            pp_mol=pp_mol,
            chain_atom_set=all_atoms_by_chain.get(chain_idx)
        )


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

    # check backbone_by_chain atoms from rd_mol
    # for chain_idx, bb_atoms in backbone_by_chain.items():
    #     for res_idx, bb_atom in enumerate(bb_atoms):
    #         for atom_name, atom_idx in bb_atom.items():
    #             if atom_idx is None:
    #                 continue
    #             atom = rd_mol.GetAtomWithIdx(int(atom_idx))
    #             pdb_info = atom.GetPDBResidueInfo()
    #             atom_name_check = pdb_info.GetName().strip()
    #             chain_id = pdb_info.GetChainId()
    #             print(f"Resname: {pdb_info.GetResidueName()} - Atom {atom_idx}: | name: {atom_name_check}/{atom_name}")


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
    # For convenience, keep your original list interface if needed:
    atom_mappings = list(atom_mappings_by_chain.values())


    # RIGID PRE-FITTING TO TEMPLATES
    print("Rigid pre-alignment of each chain on its template...")
    # 10. Rigid pre-alignment of each chain on its template
    chain_letters = string.ascii_uppercase  # because PDB chain IDs are letters and our chains are indexed 0,1,2,...
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        template = templates_by_chain[chain_idx]

        # collect all atom indices belonging to this chain in rd_mol
        chain_atom_indices = set()
        for atom in rd_mol.GetAtoms():
            pdb_info = atom.GetPDBResidueInfo()
            if pdb_info.GetChainId() == chain_letters[chain_idx]:
                chain_atom_indices.add(atom.GetIdx())

        rigid_prefit_chain_on_template(
            rd_mol=rd_mol,
            template=template,
            atom_mapping=atom_mapping,
            chain_atom_indices=chain_atom_indices,
            confId=0,
            reflect=False,
            maxIters=100,
        )
    # Write pre-fitted pose for debugging
    write_pdb(rd_mol, Path(output_path) / "prefit_after_rigid_fit.pdb")


    # SNAP BACKBONE ATOMS TO TEMPLATE POSITIONS
    print("Snapping mapped backbone atoms to template positions...")

    # 11. Snap mapped backbone atoms exactly to template positions
    main_conf = rd_mol.GetConformer()
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        template = templates_by_chain[chain_idx]
        tconf = template.conformer  # or template.rdmol.GetConformer()
        for rd_idx, tmpl_idx in atom_mapping.index_map:
            pos = tconf.GetAtomPosition(int(tmpl_idx))
            main_conf.SetAtomPosition(int(rd_idx), pos)
    # Write snapped pose for debugging
    write_pdb(rd_mol, Path(output_path) / "prefit_after_snapping.pdb")


    # SETUP FOR RIGID DOMAINS AND FLEXIBLE LINKERS MINIMIZATION
    """
    At this point, each chain is roughly aligned to its template, and mapped backbone atoms
    are snapped to exact template positions. Now we set up a force field with:
    - High-force-constant distance constraints among all non-bonded atom pairs within each chain
      to maintain the rigid domain structure.
    - Moderate-force-constant distance constraints on linker atom pairs bridging chains
      to bring them closer while allowing some flexibility.
    """
    ################################################################################
    print("Setting up rigid domain minimization with flexible linkers...")

    # 12. Set up force field for rigid domain minimization
    ff = set_force_field(rd_mol, non_bonded_thresh=0.0)

    # 13. Set internal distance constraints for each chain separately
    for chain_idx in range(n_chains):
        constraints = get_non_bonded_distance_constraints(
            mol=rd_mol,
            atom_indices=set(all_atoms_by_chain.get(chain_idx, [])),
            skip_bonded=True
        )
        set_distance_constraints_to_ff(
            ff=ff,
            constraints=constraints,
            force_constant=50000.0,
            bound_slack=0.05
        )

    # 14.Add linker distance constraints with higher force constant
    target_dist = 1.4   # typical C–N distance across a peptide bond
    for atom_idx1, atom_idx2 in linkers:
        ff.AddDistanceConstraint(
            int(atom_idx1),
            int(atom_idx2),
            target_dist - 0.03,
            target_dist + 0.2,
            5000.0
        )

    # 15. Minimize with rigid domain constraints
    energies, pdb_frames = minimize_with_ff(
        ff=ff,
        rd_mol=rd_mol,
        n_iters=5,
        steps_per_iter=250,
        energy_tol=1e-6,
        force_tol=1e-5
    )
    # Write out minimized trajectory
    out_path = Path(output_path) / "prefit_pdb_trajectory_rigid_domains.pdb"
    with open(out_path, "w") as handle:
        handle.write("".join(pdb_frames))


    # SETUP FOR LOCAL GEOMETRY REPAIR AROUND MAPPED BACKBONE ATOMS
    """
    After rigid domain minimization, local geometry around mapped backbone atoms
    may still be distorted. We now set up a local minimization where:
    - Mapped backbone atoms are fixed in space.
    - A shell of neighboring atoms around the mapped backbone atoms is allowed to move
      to repair local geometry.
    """
    ################################################################################
    print("Setting up local geometry repair minimization...")

    # 10. Determine backbone atoms to exclude for local repair minimization
    backbone_to_exclude = get_backbone_to_exclude(
        backbone_by_chain=backbone_by_chain,
        linker_atom_pairs=linkers,
        pp_mol=pp_mol,
    )

    # 11. Set backbone atoms to fix during local repair minimization
    #     i.e., all templated backbone atoms except those in backbone_to_exclude
    fixed_backbone_atoms: set[int] = set()
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        for rd_idx in atom_mapping.position_map.keys():
            if int(rd_idx) not in backbone_to_exclude:
                fixed_backbone_atoms.add(int(rd_idx))

    # Set movable atoms 
    #     i.e., all atoms except fixed_backbone_atoms
    movable = set()
    for chain_idx, bb_atoms in all_atoms_by_chain.items():
        for atom_idx in bb_atoms:
            if atom_idx not in fixed_backbone_atoms:
                movable.add(atom_idx)

    # 11. Define a movable shell around mapped backbone atoms
    #     include_seeds=False => backbone atoms themselves are fixed;
    #     their neighborhood is allowed to move to repair geometry.
    # movable = neighbors_within_n_bonds(
    #     rd_mol,
    #     seeds=mapped_backbone_atoms,
    #     n=3,                # shell size tunable (2–3 is usually enough)
    #     include_seeds=False
    # )

    # Relax the *whole chain(s)* instead of just a shell:
    # for chain_idx in atom_mappings_by_chain:
    #     for rd_mol_atom in rd_mol.GetAtoms():
    #         pdb_info = rd_mol_atom.GetPDBResidueInfo()
    #         if pdb_info.GetChainId() == chain_letters[chain_idx]:
    #             atom_idx = rd_mol_atom.GetIdx()
    #             print(f"Chain {chain_idx} atom idx: {atom_idx} residue {pdb_info.GetResidueNumber()} name {pdb_info.GetName().strip()}")
    #             if atom_idx not in mapped_backbone_atoms:
    #                 movable.add(rd_mol_atom.GetIdx())
    

    # 12. Set up a local FF for repair minimization
    ff = set_force_field(rd_mol, non_bonded_thresh=8.0)  # your helper, e.g. MMFF or UFF

    # Fix all atoms that are NOT in the movable set
    for i in range(rd_mol.GetNumAtoms()):
        if i not in movable:
            ff.AddFixedPoint(int(i))

    energies, pdb_frames = minimize_with_ff(
        ff=ff,
        rd_mol=rd_mol,
        n_iters=4,
        steps_per_iter=200,
        energy_tol=1e-6,
        force_tol=1e-5
    )
    with open(Path(output_path) / "prefit_repair_trajectory.pdb", "w") as handle:
        handle.write("".join(pdb_frames))

    # # Set final cmap with current mapped backbone positions excluding linker atoms
    final_cmap = []
    conformer = rd_mol.GetConformer()
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        cmap = {}
        for atom_idx in atom_mapping.position_map.keys():
            if atom_idx in backbone_to_exclude:
                continue
            cmap[atom_idx] = conformer.GetAtomPosition(int(atom_idx))
        final_cmap.append(cmap)

    # # Final iterative embedding with refined cmap
    iterative_embedding_with_cmap(
        rd_mol=rd_mol,
        coord_maps=final_cmap,
        output_path=Path(output_path),
        mapping_ratios=[(0.8, 10), (0.6, 10), (0.5, 30)],
        method=AllChem.KDG()
    )



# Case 1: Single chain peptide -> OK
prefit_molecule_to_template(
        biln="M-A-A-A-G-A-K-D-R-G-E-T-A",
        template_str="9rv6_A_18-30_0",
        output_path=ROOT_PATH / "data",
    )

# Case ...
prefit_molecule_to_template(
        biln="P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C",
        template_str="1crn_A_5-20_0.none",
        output_path=ROOT_PATH / "data",
    )

# Case ...
prefit_molecule_to_template(
        biln="P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C",
        template_str="none.1crn_A_5-20_0",
        output_path=ROOT_PATH / "data",
    )


# Case ...
prefit_molecule_to_template(
        biln="P-S-I-V-A-R-S-N-F-V-C-R-L-P-G(1,2).P(1,1)-E-A-I-T-Y-T-G-I-I-I-P-Q-A-T-C",
        template_str="1crn_A_5-20_0.1crn_A_21-40_0",
        output_path=ROOT_PATH / "data",
    )


# Case 2: Two chain peptide, two templates -> OK
prefit_molecule_to_template(
        biln="P-A-A-A-G-A-C(1,3)-D-R-G-E-T-A.S-N-F-N-V-C(1,3)-R-L-P-G-A-F-H-N-I-L-A",
        template_str="9rv6_A_18-30_0.9rv6_A_96-110_0",
        output_path=ROOT_PATH / "data",
    )

# Case 2.1: Two chain peptide, two templates from 2 pdbs-> OK
prefit_molecule_to_template(
        biln="P-A-A-A-G-A-C(1,3)-D-R-G-E-T-A.S-N-F-N-V-C(1,3)-R-L-P-G-A-F-H-N-I-L-A",
        template_str="1crn_A_5-20_0.9rv6_A_96-110_0",
        output_path=ROOT_PATH / "data",
    )

# Case 3: Two chain peptide, one template -> TODO
prefit_molecule_to_template(
        biln="P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).S(1,1)-N-F-N-V-K-R-L-P-G-A-F-H-N-I-L-A",
        template_str="9rv6_A_18-30_0.none",
        output_path=ROOT_PATH / "data",
    )

# Case 4: Two chain peptide, one template, only for the second chain -> TODO
prefit_molecule_to_template(
        biln="P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).S(1,1)-N-F-N-V-K-R-L-P-G-A-F-H-N-I-L-A",
        template_str="none.9rv6_A_18-30_0",
        output_path=ROOT_PATH / "data",
    )

# Case 5: Two chain peptide, 2 templates, one for the first chain and another for the 3rd chain -> TODO
prefit_molecule_to_template(
        biln="P-A-A-A-G-A-K-D-R-G-E-T-A(1,2).G(1,1)-G-G-G-G(2,2).R(2,1)-L-P-G-A-F-H-N-I-L-A",
        template_str="9rv6_A_18-30_0.none.9rv6_A_55-69_0",
        output_path=ROOT_PATH / "data",
    )





