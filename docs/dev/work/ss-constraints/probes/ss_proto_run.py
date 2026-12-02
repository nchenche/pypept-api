"""Run the seg-bounds prototype on the study specs: python ss_proto_run.py <out.jsonl> [jobs] [wall_s] [filter]"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ss_study import PY, specs  # noqa: E402

PROTO = os.path.join(HERE, "ss_proto.py")


def main(out, jobs=8, wall=900, filt=None):
    todo = [s for f in (filt or "").split(",") for s in specs(f or None)]
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)["id"] for l in open(out) if l.strip()}
    todo = sorted([s for s in todo if s["id"] not in done], key=lambda s: -s["n"])
    print(f"{len(todo)} runs", flush=True)

    def one(s):
        t = time.monotonic()
        try:
            p = subprocess.run([PY, PROTO, "child", json.dumps(s)], capture_output=True, text=True, timeout=wall)
            line = next((l for l in reversed(p.stdout.splitlines()) if l.startswith("{")), None)
            r = json.loads(line) if line else {"id": s["id"], "ok": False, "error": p.stderr[-800:]}
        except subprocess.TimeoutExpired:
            r = {"id": s["id"], "ok": False, "error": "wall_timeout", "wall_s": wall}
        for k in ("n", "disulfide", "pattern", "seed"):
            r.setdefault(k, s[k])
        r["variant"] = os.environ.get("SS_VARIANT", "seg_bounds")
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
        print(f"{s['id']}: ok={r.get('ok')} wall={r.get('wall_s')} ({time.monotonic()-t:.0f}s)", flush=True)

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(one, todo))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 8,
         float(sys.argv[3]) if len(sys.argv) > 3 else 900, sys.argv[4] if len(sys.argv) > 4 else None)
