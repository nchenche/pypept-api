import importlib


import gemmi
from pdbeccdutils.core import ccd_reader

import app.lib.ccd_handlers
# importlib.reload(app.lib.ccd_handlers)
from app.lib.ccd_handlers import CCDToPepEdit

from app.config import ROOT_PATH
PATH_TO_CCD = ROOT_PATH / 'sdf_sources' / 'components.cif'



# Step 1: Fast scan — build metadata index with Gemmi
doc = gemmi.cif.read(str(PATH_TO_CCD))
ccd_metadata = {}
for block in doc:
    comp_id = block.find_value('_chem_comp.id')
    ccd_metadata[comp_id] = {
        'type': block.find_value('_chem_comp.type'),
        'parent': block.find_value('_chem_comp.mon_nstd_parent_comp_id'),
        'name': block.find_value('_chem_comp.name'),
        'formula': block.find_value('_chem_comp.formula'),
    }

# Step 2: Identify which CCD IDs you actually need as RDKit mols
# e.g., standard AAs + any modified AAs with a parent
relevant_ids = [
    cid for cid, meta in ccd_metadata.items()
    if 'peptide' in meta['type'].lower()
]

# Step 3: Load only those as full Component objects
components = ccd_reader.read_pdb_components_file(
    str(PATH_TO_CCD),
    sanitize=True,
    include=relevant_ids
)

# Now you have properly annotated RDKit mols with PDB atom names
for comp_id, result in components.items():
    if result.errors:
        print(f"Skipping {comp_id}: {result.errors}")
        continue
    component = result.component
    mol = component.mol  # RDKit Mol with atom names as properties



converter = CCDToPepEdit(str(PATH_TO_CCD))
converter.load_ccd(peptide_only=True)

converter.components.keys()

comp_id = "DLY"
monomer = converter.convert_component(comp_id)

print(monomer.to_sdf_block())



all_monomers = converter.convert_all()
len(all_monomers)
converter.write_sdf_library(all_monomers, ROOT_PATH / 'sdf_sources' / 'ccd_peptide_monomers.sdf')


