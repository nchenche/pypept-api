from dataclasses import dataclass
import itertools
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

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.conformer import Conformer
from app.prototypes import ROOT_PATH

import requests
from itertools import chain as chain_ittertools
from app.prototypes.lib.pdb_template import load_template_fragment_as_rdkit
from app.prototypes.map_pdbmol2res import compute_mcs_match

pdb_ref = ROOT_PATH / "data"


def get_molecule(biln: str) -> Chem.Mol:
    seq = Sequence(biln)
    seq = correct_pdb_atoms(seq)
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")
    romol = Chem.AddHs(romol)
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
    # Tunable targets and tolerances (Å)
    CA_CA_i1 = (3.80, 0.15)   # optional universal soft tether
    
    # Helix biases
    H_Oi_Ni4  = (2.90, 0.30)
    H_CA_i3   = (5.20, 0.30)
    H_CA_i4   = (6.40, 0.30)
    
    # Beta "extendedness" biases (no pairing info, intra-chain only)
    E_CA_i2   = (6.80, 0.35)
    E_CA_i3   = (9.60, 0.45)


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

    # Optional universal CA-CA(i,i+1) tether to keep chain sane
    # for i in range(n - 1):
    #     ca_i  = backbone[i].get('CA')
    #     ca_i1 = backbone[i+1].get('CA')
    #     add_constraint(ca_i, ca_i1, CA_CA_i1)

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

        # CA(i) ... CA(i+3)
        i3 = i + 3
        if i3 < n and dssp[i3] == 'H':
            cai  = backbone[i].get('CA')
            cai3 = backbone[i3].get('CA')
            add_constraint(cai, cai3, H_CA_i3)

        # CA(i) ... CA(i+4)
        if i4 < n and dssp[i4] == 'H':
            cai  = backbone[i].get('CA')
            cai4 = backbone[i4].get('CA')
            add_constraint(cai, cai4, H_CA_i4)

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

        # CA(i) ... CA(i+3)
        i3 = i + 3
        if i3 < n and dssp[i3] == 'E':
            cai  = backbone[i].get('CA')
            cai3 = backbone[i3].get('CA')
            add_constraint(cai, cai3, E_CA_i3)

    # Peptide C(i)-N(i+1): use measured distance if available
    for i, lab in enumerate(dssp):
        if lab != "L":
            continue

        i1 = i + 1
        if i1 < n and dssp[i1] == "L":
            # ci  = backbone[i].get('C')
            # ni1 = backbone[i1].get('N')
            # if ci is None or ni1 is None:
            #     continue
            # if ref_conf is not None:
            #     d = dist_from_conf(ref_conf, ci, ni1)
            #     add_constraint(ci, ni1, (d, 0.07))
            # else:
            #     add_constraint(ci, ni1, (1.33, 0.07))  # canonical peptide bond length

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

    # Identify a terminal OXT if present:
    iOXT = None
    c_atom = mol.GetAtomWithIdx(iC)

    # Check neighbors of the carbonyl carbon
    has_N_neighbor = False
    for b in c_atom.GetBonds():
        nb = b.GetOtherAtom(c_atom)
        # Carbonyl O already known via SMARTS (=O)
        if nb.GetIdx() == iOcarbonyl:
            continue
        # Peptide/amidation link?
        if nb.GetAtomicNum() == 7:  # N
            has_N_neighbor = True
        # Candidate OXT: single-bond O to the carbonyl carbon
        if nb.GetAtomicNum() == 8 and b.GetBondType() == Chem.BondType.SINGLE:
            # Free carboxyl O if it doesn't connect to any heavy atom besides the carbonyl C
            # i.e., degree 1 (just C) or degree 2 where the other is H
            heavy_neighbors = [a for a in nb.GetNeighbors() if a.GetAtomicNum() > 1 and a.GetIdx() != iC]
            if len(heavy_neighbors) == 0:
                iOXT = nb.GetIdx()

    # If carbonyl C has an N neighbor (peptide/amide/cyclized), we must not name OXT
    if has_N_neighbor:
        iOXT = None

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
    if 'cmap' in kwargs and kwargs['cmap']:
        parameters.SetCoordMap(kwargs['cmap'])
    if 'bounds' in kwargs and kwargs['bounds']:
        DistanceGeometry.DoTriangleSmoothing(kwargs['bounds'])
        parameters.SetBoundsMat(kwargs['bounds'])

    return parameters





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
    romol, molecule, seq = get_molecule("P-A-A-A-G-A-K(1,3)-D.S(1,1)-N-F-N-V-C-R-L-P-G")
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
# --------- STRATEGY 2: EMBEDDING WITH SEQUENTIAL MAPPING OF CHAINS --------
# --------------------------------------------------------------------------



query_mol, molecule, seq = get_molecule("P-A-K(1,3)-A-A-G-A-D.A(1,1)-G-A-H-E")
dssp_str = "HHHHHHHH.LLLLL"
template_str =  "1crn_A_1-5_2.1crn_A_20-24_0"  # PDBID_CHAINID_START-END_OFFSET

n_chains = seq.s_chains['s_nChains']
fragments = Chem.GetMolFrags(query_mol, asMols=False, sanitizeFrags=False)
n_fragments = len(fragments)

# Split DSSP and template strings by chain and limit to number of chains
dssp_by_chain = dssp_str.split(".")[:n_chains] if dssp_str else []
template_by_chain = template_str.split(".")[:n_chains] if template_str else []

# Ensure DSSP lengths match chain lengths
for chain_idx in range(n_chains):
    dssp_by_chain[chain_idx] = dssp_by_chain[chain_idx][:len(seq.s_chains['s_monomerIDs'][chain_idx])]

@dataclass
class TemplateSpec:
    pdb_id: str
    chain_id: str
    residues: str
    query_offset: int = 0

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
        for token in extras:
            if token.startswith("chain-"):
                spec.query_chain = int(token.split("-", 1)[1])
            elif token.startswith("off-"):
                spec.query_offset = int(token.split("-", 1)[1])
        specs.append(spec)
    return specs


# Bis-aminodiethoxyacetic acid
# Bae
# X
# BAE

#O=C(O)COCCOCCNC(=O)COCCOCCN
#O=C(O)COCCOCCNC(=O)COCCOCCNC(=O)CCC(C(=O)O)NC(=O)CCCCCCCCCCCCCCCCC(=O)O

from pypeptdb.core.converter import Converter

helm = "PEPTIDE1{P.E.P.T.C.I.D.E}|PEPTIDE2{A.G.V.I.C}$PEPTIDE1,PEPTIDE2,5:R3-5:R3$$$V2.0"
b = Converter(helm=helm)
biln = b.get_biln()