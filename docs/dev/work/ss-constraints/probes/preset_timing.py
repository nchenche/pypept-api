import sys, time, json, os
# Run from the repository root: python docs/dev/work/ss-constraints/probes/preset_timing.py <enforce 0|1> <seed> <length> <disulfide 0|1>
os.environ.setdefault("PYPEPT_LOG_LEVEL","WARNING")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ss_study import peptide
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from app.lib import conformer as C
from app.lib.molecules import protonate_romol_for_ph
from app.lib.embedding.params import build_embed_params, etkdgv3_defaults
enforce = sys.argv[1] == "1"; seed = int(sys.argv[2]); n = int(sys.argv[3]); ssb = sys.argv[4] == "1"
rd, pp, _ = C.get_molecule(peptide(n, ssb))
rd, _ = protonate_romol_for_ph(rd, ph_value=7.4)
mol = Chem.AddHs(rd)
p = build_embed_params(etkdgv3_defaults(use_random_coords=True, enforce_chirality=enforce), seed=seed)
t = time.monotonic(); cid = rdDistGeom.EmbedMolecule(mol, p); dt = time.monotonic() - t
fc = {k: v for k, v in zip([str(x).split('.')[-1] for x in rdDistGeom.EmbedFailureCauses.values.values()], p.GetFailureCounts()) if v}
print(json.dumps({"n": n, "disulfide": ssb, "enforce_chirality": enforce, "seed": seed, "cid": cid, "s": round(dt, 1), "atoms": mol.GetNumAtoms(), "fails": fc}))
