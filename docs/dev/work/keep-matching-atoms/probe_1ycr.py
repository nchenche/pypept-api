import logging, random, sys
logging.disable(logging.CRITICAL)
sys.path.insert(0, "/home/nche/projects/pypept-api")
from app.lib.embedding.failures import EmbedLog
from app.services import pypept_service

biln = sys.argv[1] if len(sys.argv) > 1 else "E-T-F"
end = int(sys.argv[2]) if len(sys.argv) > 2 else 22
for seed in (1, 2, 3):
    random.seed(seed)
    log, report = EmbedLog(), {}
    ok, mol = pypept_service.generate_conformer_from_template(
        biln=biln, template_id="b527c552-b684-4bad-979f-d3417d8d797d", is_protonated=True, no_hydrogens=False,
        scaffold_mappings=[{"enabled": True, "chain_id": "B", "start": 17, "end": end, "start_icode": "", "end_icode": "",
                            "offset": 0, "manual_masks": [], "seq_idx": 0}],
        embedding_options=None, embed_log=log, report=report,
    )
    plan = report.get("rebuild_plan") or {}
    fit = report.get("template_fit") or {}
    res = [(r["label"], r["action"], r["reasons"]) for r in plan.get("residues", [])]
    frs = [e for e in log.entries if e.get("type") == "fragment_result"]
    print(f"seed={seed} ok={ok} mode={report.get('pipeline_mode')} residues={res}")
    print("  grafted:", [(f["fragment_id"], f["targets"], f["grafted_atoms"], f["anchors"]) for f in frs])
    for r in fit.get("residues", []):
        print("  fit", r["label"], r["action"], "bb", r["backbone"], "sc", r["side_chain"], "worst", r["worst_atom"])
    print("  kept", fit.get("kept"))
