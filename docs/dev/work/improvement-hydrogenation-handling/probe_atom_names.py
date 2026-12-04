"""Scan the monomer library for duplicate atom names inside a residue (plan finding #15).

Run from the repository root (needs Mongo `pepedit` and the untracked `sdf_sources/` folder):
    /home/nche/.virtualenvs/pypept-api/bin/python docs/dev/work/improvement-hydrogenation-handling/probe_atom_names.py 2>&1 | grep -v "^\s*$" | tail -20
Baseline 2026-12-04: 330 monomers, 37 build errors (skipped), 7 residues with duplicate names.
After step 2 (finalize_output_mol): 0 duplicates.
"""
import logging; logging.disable(logging.CRITICAL)
from collections import Counter
from rdkit import Chem
from pypeptdb.core.conformer import Conformer
from app.services.pypept_service import get_molecule
from app.lib.hydrogens import finalize_output_mol
s=Chem.SDMolSupplier("sdf_sources/public_monomers_2026-09-16_v4.sdf")
syms=[(m.GetProp("symbol"),m.GetProp("m_type")) for m in s if m is not None]
dups=[]; dups_after=[]; err=0; nobb=0
for sym,typ in syms:
    biln = sym if typ!="cap" else f"{sym}-A"
    try:
        m,_,_=get_molecule(biln, db_name="pepedit")
        m=Chem.AddHs(m); Conformer.fix_hydrogen_atom_names(m)
    except Exception as e:
        err+=1; continue
    fin=finalize_output_mol(Chem.Mol(m), no_hydrogens=False)
    byfin={}
    for a in fin.GetAtoms():
        i=a.GetPDBResidueInfo(); byfin.setdefault((i.GetResidueNumber(),i.GetResidueName()),[]).append(i.GetName().strip())
    dups_after += [(sym,k[1]) for k,names in byfin.items() if len(names)!=len(set(names))]
    byres={}
    for a in m.GetAtoms():
        i=a.GetPDBResidueInfo(); byres.setdefault((i.GetResidueNumber(),i.GetResidueName()),[]).append(i.GetName().strip())
    for k,names in byres.items():
        if not {"N","CA","C"} <= set(names) and k[1]!="ALA": nobb+=1
        c=[n for n,v in Counter(names).items() if v>1]
        if c: dups.append((sym,k[1],c))
print("monomers",len(syms),"errors",err,"residues without N/CA/C",nobb)
print("dup-name residues",len(dups),"after finalize_output_mol",len(dups_after)); [print(" ",d) for d in dups[:15]]
