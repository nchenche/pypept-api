import logging
import sys
import os

# Suppress loggers
logging.disable(logging.CRITICAL)

from app.services.pypept_service import generate_2d_depiction
from rdkit import Chem

# Suppress RDKit warnings
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

candidates = ['Abu', 'X-Abu', 'N-Abu', 'A-Abu']
for cand in candidates:
    try:
        # Redirect stdout/stderr to devnull to catch chatter from C extensions 
        # but we need to print our results, so we wrap the call
        original_stdout = sys.stdout
        original_stderr = sys.stderr
        sys.stdout = open(os.devnull, 'w')
        sys.stderr = open(os.devnull, 'w')
        
        try:
            mol_f, props_f = generate_2d_depiction(sequence=cand, is_protonated=False)
            mol_t, props_t = generate_2d_depiction(sequence=cand, is_protonated=True)
            success = True
        except:
            success = False
            
        sys.stdout = original_stdout
        sys.stderr = original_stderr

        if success:
            inchi_f = props_f.GetProp('InChI')
            smiles_f = Chem.MolToSmiles(mol_f)
            chiral_f = Chem.FindMolChiralCenters(mol_f, includeUnassigned=True)
            
            inchi_t = props_t.GetProp('InChI')
            smiles_t = Chem.MolToSmiles(mol_t)
            chiral_t = Chem.FindMolChiralCenters(mol_t, includeUnassigned=True)
            
            same_count = mol_f.GetNumAtoms() == mol_t.GetNumAtoms()
            
            print(f"Cand: {cand}")
            print(f"InChI F/T: {inchi_f} / {inchi_t}")
            print(f"SMILES F/T: {smiles_f} / {smiles_t}")
            print(f"Chiral F/T: {chiral_f} / {chiral_t}")
            print(f"Same atom count: {same_count}")
            print("-" * 20)
    except Exception as e:
        pass
