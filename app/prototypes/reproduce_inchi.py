import sys
import os
sys.path.append(os.path.join(os.getcwd(), 'app/services'))
from rdkit import Chem
import pypept_service
from pypeptdb.core.sequence import Sequence

candidates = ['Abu', 'X-Abu', 'N-Abu', 'A-Abu']

for cand in candidates:
    try:
        # Use simple string sequence instead of Sequence object
        # since pypept_service.generate_2d_depiction seems to expect a string
        print(f"Candidate: {cand}")
        for is_prot in [False, True]:
            # pypept_service.generate_2d_depiction returns svg, molecule, mol_with_props
            # so we take the second element
            res = pypept_service.generate_2d_depiction(cand, is_protonated=is_prot)
            mol = res[1]
            inchi = Chem.MolToInchi(mol)
            smiles = Chem.MolToSmiles(mol)
            centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, includeCIP=True)
            print(f"  is_protonated={is_prot}:")
            print(f"    InChI: {inchi}")
            print(f"    SMILES: {smiles}")
            print(f"    Chiral Centers: {centers}")
            for idx, tag in centers:
                atom = mol.GetAtomWithIdx(idx)
                print(f"    Atom {idx} Chiral Tag: {atom.GetChiralTag()}")
        break
    except Exception as e:
        print(f"Candidate {cand} failed: {e}")
