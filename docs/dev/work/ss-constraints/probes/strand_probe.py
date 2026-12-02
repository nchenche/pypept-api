import sys, os, json, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "..")); os.chdir(REPO); sys.path.insert(0, REPO)
os.environ.setdefault("PYPEPT_LOG_LEVEL", "WARNING")
import ss_proto as P
from ss_study import specs
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from app.lib import conformer as C
from app.lib.molecules import protonate_romol_for_ph
from app.lib.embedding.params import build_embed_params, etkdgv3_defaults
from pypeptdb.core.conformer import Conformer
spec = specs(sys.argv[1])[0]; rnd = sys.argv[2] == "1"; box = float(sys.argv[3])
rd, pp, _ = C.get_molecule(spec["biln"]); rd, _ = protonate_romol_for_ph(rd, ph_value=7.4)
mol = Chem.AddHs(rd); Conformer.fix_hydrogen_atom_names(mol); mol.RemoveAllConformers()
bb = C.get_backbones(pp, add_chirality=True)[0]
segs = P.segments(mol, bb, spec["ss"], C.get_phi_psi); bm, kept, _ = P.segment_bounds(mol, segs, 0.25)
xs = [p.x for p in kept[0]["anchors"].values()]
p = build_embed_params(etkdgv3_defaults(use_random_coords=rnd, box_size_mult=box, timeout_s=600.0), seed=7,
                       bounds_mat=bm, coord_map=kept[0]["anchors"], embed_fragments_separately=False)
t = time.monotonic(); cid = rdDistGeom.EmbedMolecule(mol, p); dt = time.monotonic() - t
names = [str(x).split('.')[-1] for x in rdDistGeom.EmbedFailureCauses.values.values()]
fc = {k: v for k, v in zip(names, p.GetFailureCounts()) if v}
print(json.dumps({"id": spec["id"], "random_coords": rnd, "box": box, "cid": cid, "s": round(dt, 1), "span_x": round(max(xs)-min(xs),1), "fails": fc}))
