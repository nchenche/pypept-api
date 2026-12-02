import json, sys, collections, statistics as st
def load(p):
    rows=[json.loads(l) for l in open(p) if l.strip()]
    g=collections.defaultdict(list)
    for r in rows:
        key=(r['n'], 'ss' if r['disulfide'] else 'noss', r['pattern']); g[key].append(r)
    return g
def fmt(rs):
    ok=[r for r in rs if r.get('ok')]
    w=[r.get('wall_s') or 0 for r in rs]
    pre=[r.get('preset_s') for r in rs if r.get('preset_s')]
    hon=[r['helix_on'] for r in ok if r.get('helix_on')]
    hb = f"{sum(h['ok_2.7_3.3'] for h in hon)}/{sum(h['n'] for h in hon)}" if hon else "-"
    pm=[r['phipsi_mae'] for r in ok if r.get('phipsi_mae') is not None]
    cl=[r.get('heavy_clashes') for r in ok if r.get('heavy_clashes') is not None]
    drop=sorted({d for r in rs for d in r.get('segments_dropped',[])})
    return (f"{len(ok)}/{len(rs)} | {max(w):.0f} s" + (f" (preset {max(pre):.0f})" if pre else "") +
            f" | φψ {st.mean(pm):.0f}°" if pm else f"{len(ok)}/{len(rs)} | {max(w):.0f} s" + (f" (preset {max(pre):.0f})" if pre else "") + " | φψ -") + f" | Hb {hb} | clash {max(cl) if cl else '-'}" + (f" | drop {','.join(drop)}" if drop else "")
a=load(sys.argv[1]); b=load(sys.argv[2]) if len(sys.argv)>2 else {}
for k in sorted(set(a)|set(b), key=lambda k:(k[0],k[1],k[2])):
    print(f"L{k[0]} {k[1]:4s} {k[2]:5s} || cur: {fmt(a[k]) if k in a else '…'} || proto: {fmt(b[k]) if k in b else '…'}")
