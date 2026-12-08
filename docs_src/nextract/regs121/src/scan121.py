#!/usr/bin/env python3
"""S121 read-only: per record root, configs (deep_carbon key/default), restarts next to them (organic C:N bulk + L1-L3 from TYPEsoil 1/2), CMT. usage: scan121.py OUT.json ROOT..."""
import sys, os, re, json, glob, numpy as np, netCDF4 as nc
from pathlib import Path
out = sys.argv[1]; R = {}
def jl(p):
    try: return json.loads(re.sub(r"(?m)^\s*//.*$", "", Path(p).read_text()))
    except Exception: return None
def cn(rf):
    try:
        d = nc.Dataset(rf); t = np.asarray(d["TYPEsoil"][:]).reshape(-1, d["TYPEsoil"].shape[-1]); res = []
        C = sum(np.asarray(d[v][:], float).reshape(t.shape) for v in ("rawc", "soma", "sompr", "somcr")); N = np.asarray(d["orgn"][:], float).reshape(t.shape)
        cmt = np.asarray(d["cmttype"][:]).reshape(-1).tolist() if "cmttype" in d.variables else None
        for i in range(t.shape[0]):
            o = np.where((t[i] == 1) | (t[i] == 2))[0]
            if len(o) == 0 or not (N[i, o].sum() > 0): continue
            l = [float(C[i, j] / N[i, j]) if N[i, j] > 0 else None for j in o[:3]]
            res.append(dict(bulk=float(C[i, o].sum() / N[i, o].sum()), L=l, cmt=(cmt[i] if cmt and i < len(cmt) else None)))
        return res
    except Exception as e: return "ERR " + str(e)[:60]
for root in sys.argv[2:]:
    rr = os.path.expanduser(root); cfgs = []
    for dp, dn, fn in os.walk(rr):
        if dp[len(rr):].count(os.sep) > 7: dn[:] = []; continue
        dn[:] = [x for x in dn if x not in ("output_tmp", "_aside", "keepall")]
        if "config.js" in fn: cfgs.append(os.path.join(dp, "config.js"))
        if len(cfgs) >= 400: break
    rec = dict(n_cfg=len(cfgs), dc={}, ms_dc_key_absent=0, restarts=0, cn=[], cmts=set(), examples=[])
    seen = set()
    for c in cfgs:
        j = jl(c)
        if not j: continue
        ms = j.get("model_settings", {}); v = ms.get("deep_carbon", None)
        rec["dc"][str(v)] = rec["dc"].get(str(v), 0) + 1
        od = j.get("IO", {}).get("output_dir", ""); base = Path(c).parent
        cand = []
        for d in {base, base / "output", base.parent / "output", Path(od) if od else base}:
            for nm in ("restart-eq.nc", "restart-sc.nc", "restart-tr.nc", "final.nc", "restart-sp.nc"):
                if (d / nm).exists(): cand.append(d / nm)
        for f in cand[:1]:
            if str(f) in seen: continue
            seen.add(str(f)); x = cn(f); rec["restarts"] += 1
            if isinstance(x, list):
                for y in x: rec["cn"].append((y["bulk"], y["L"], v, str(f))); rec["cmts"].add(str(y["cmt"]))
        if len(rec["examples"]) < 2: rec["examples"].append(c)
    b = [x[0] for x in rec["cn"]]; bdc = [x[0] for x in rec["cn"] if x[2] == 1]
    rec["cn_bulk_min_med_max"] = [round(float(np.min(b)), 1), round(float(np.median(b)), 1), round(float(np.max(b)), 1)] if b else None
    rec["cn_bulk_dc1_min_med_max"] = [round(float(np.min(bdc)), 1), round(float(np.median(bdc)), 1), round(float(np.max(bdc)), 1)] if bdc else None
    rec["n_dc1_cn_gt55"] = sum(1 for x in rec["cn"] if x[2] == 1 and x[0] > 55)
    hi = sorted([x for x in rec["cn"] if x[2] == 1 and x[0] > 55], key=lambda x: -x[0])[:3]; rec["top_dc1_gt55"] = [(round(x[0], 1), [round(l, 1) if l else None for l in x[1]], x[3]) for x in hi]
    med = sorted(rec["cn"], key=lambda x: x[0]); rec["median_example"] = (round(med[len(med)//2][0], 1), [round(l, 1) if l else None for l in med[len(med)//2][1]], med[len(med)//2][3]) if med else None
    rec["cmts"] = sorted(rec["cmts"]); rec.pop("cn")
    R[root] = rec; print(root, json.dumps({k: rec[k] for k in ("n_cfg", "dc", "restarts", "cmts", "cn_bulk_min_med_max", "cn_bulk_dc1_min_med_max", "n_dc1_cn_gt55")}), flush=True)
json.dump(R, open(out, "w"), indent=1)
