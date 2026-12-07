#!/usr/bin/env python3
"""S108 arm score vs gate-3 CK (G3T) and T1 r=0.3 (R03G3), yrs 201-300, pixel 0,0 (read-only)."""
import netCDF4 as nc, numpy as np, glob, json, sys, re
S = "/home/ejafarov/tem-dev/hg_t2/sites2/"; out = {}
def g(s, v):
    f = glob.glob(S + s + "/output/" + v + "_yearly_eq.nc")
    return None if not f else np.array(nc.Dataset(f[0])[v][:], float)
def pix(x): return x[..., 0, 0] if x is not None else None
for s, tag in (("N2_T_R108_X_ARM", "arm"), ("N2_T_R98_G_G3T", "G3T"), ("N2_T_R99_V_R03G3", "R03G3")):
    r = {}; w = slice(200, 300)
    on, av, ty = pix(g(s, "ORGN")), pix(g(s, "AVLN")), pix(g(s, "LAYERTYPE"))
    soiln = on.sum(axis=1) + av.sum(axis=1); y = np.arange(100)
    r["soilN_drift_pct100"] = float(np.polyfit(y, soiln[w], 1)[0] * 100 / soiln[w].mean())
    r["soilN_gain_y1_300"] = float(soiln[299] - soiln[0])
    r["AVLN_org_y201_300"] = float(np.mean([av[i][(ty[i] == 1) | (ty[i] == 2)].sum() for i in range(200, 300)]))
    for v in ("NPP", "GPP", "ALD", "NLOST", "DONLOST", "NINPUT"):
        x = pix(g(s, v))
        if x is not None: r[v] = float((x.sum(axis=tuple(range(1, x.ndim))) if x.ndim > 1 else x)[w].mean())
    c = None
    for p in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"):
        x = pix(g(s, p)); c = x if c is None else (c + x if x is not None else c)
    if c is not None:
        cn = c / np.where(on > 0, on, np.nan); t = ty[299]
        r["CN_L4_6_y300"] = [round(float(v), 1) for v in cn[299, 4:7]]; r["CN_fibric_y300"] = round(float(np.nanmean(cn[299][t == 1])), 1)
        r["CN_humic_y300"] = round(float(np.nanmean(cn[299][t == 2])), 1) if (t == 2).any() else None
        r["CN_L4_6_med_y201_300"] = [round(float(np.nanmedian(cn[200:300, k])), 1) for k in range(4, 7)]
        r["types_y300_L0_9"] = [int(v) for v in t[:10]]
    try:
        lg = open(S + s + "/run.log", errors="ignore").read()
        r["SN_lines"] = len(re.findall(r"(?i)safety", lg)); r["giveup_lines"] = len(re.findall(r"(?i)give.?up|blackhole", lg))
    except Exception: pass
    out[tag] = r
for k in ("NPP", "GPP", "ALD"):
    if k in out["arm"] and k in out["G3T"]: out["arm"][k + "_vs_G3T_pct"] = round(100 * (out["arm"][k] / out["G3T"][k] - 1), 2)
json.dump(out, open(sys.argv[1], "w"), indent=1)
for t, r in out.items(): print(t, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
