from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Chem.rdForceFieldHelpers import UFFGetMoleculeForceField
import numpy as np

# ---- targets (in degrees) ----
PHI_PSI = {
    "H": (-60,  -45),   # helix
    "E": (-135,  135),  # beta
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
            # Check if N-CA bond is in a ring (shouldn't be for standard amino acids)
            if not bond_in_ring(mol, cur["N"], cur["CA"]):
                try:
                    rdMolTransforms.SetDihedralDeg(conf, im1["C"], cur["N"], cur["CA"], cur["C"], float(phi_tgt))
                except ValueError as e:
                    print(f"Skipping φ for residue {i}: {e}")
        
        # ψ(i): N_i, CA_i, C_i, N_{i+1} - SKIP FOR PROLINE
        if psi_tgt is not None and i < n-1:
            cur, ip1 = backbone[i], backbone[i+1]
            # Check if CA-C bond is in a ring (proline case)
            if not bond_in_ring(mol, cur["CA"], cur["C"]):
                try:
                    rdMolTransforms.SetDihedralDeg(conf, cur["N"], cur["CA"], cur["C"], ip1["N"], float(psi_tgt))
                except ValueError as e:
                    print(f"Skipping ψ for residue {i}: {e}")
            else:
                print(f"Skipping ψ for residue {i} (ring-constrained, likely proline)")
    
    # ω trans everywhere: C_i, N_{i+1}, CA_{i+1}, C_{i+1}
    for i in range(n-1):
        a, b = backbone[i], backbone[i+1]
        try:
            rdMolTransforms.SetDihedralDeg(conf, a["C"], b["N"], b["CA"], b["C"], float(OMEGA_TARGET))
        except ValueError as e:
            print(f"Skipping ω for residues {i}-{i+1}: {e}")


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




from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from app.prototypes import ROOT_PATH

def get_molecule(biln: str) -> Chem.Mol:
    seq = Sequence(biln)
    seq = correct_pdb_atoms(seq)
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")
    romol = Chem.AddHs(romol)
    return romol, mol, seq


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




