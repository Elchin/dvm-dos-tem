import json, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = str(H / "tem-dev/hg_t2/sites2") + "/N2_T_R122_"; D = str(H / "tem-dev/nextract/wt/docs_src/nextract/regs122/data") + "/"
def g(site, v, kind="yearly"):
    a = nc.Dataset(S + site + "/output/%s_%s_sc.nc" % (v, kind))[v][:]; return np.ma.filled(a.astype(float), np.nan)
out = {}
for w in ("150", "300"):
    d = json.load(open(D + "an102_OIvsREF_%s.json" % w)); r = d["N2_T_R122_T_OI"]; f = d["ref"]
    print("== window", w, "gates", r["gates"], r["score8"])
    for k in ("DIN", "DON", "NINPUT", "NLOST", "over", "drain", "gain", "NPP", "GPP", "ALD", "CN_org", "CN_min", "org_ugg", "plant_N_uptake_output_total", "AVLN_mineral", "L0_AVLN", "soilC_drift", "soilN_drift", "closure", "res_max"):
        a, b = r.get(k), f.get(k)
        print("  %-28s OI %-14s REF %-14s" % (k, ("%.5g" % a) if isinstance(a, (int, float)) else str(a)[:30], ("%.5g" % b) if isinstance(b, (int, float)) else str(b)[:30]))
    for k in ("AVLN_layers", "ORGN_layers"):
        print("  ", k, "OI", np.round(np.array(r[k], float)[:9], 3).tolist() if r.get(k) is not None else None, "REF", np.round(np.array(f[k], float)[:9], 3).tolist() if f.get(k) is not None else None)
res = {}
for s in ("REF", "OI"):
    ty = g("T_" + s, "LAYERTYPE").reshape(300, -1); n = g("T_" + s, "ORGN").reshape(300, -1)
    C = sum(g("T_" + s, v).reshape(300, -1) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    org = (ty >= 1) & (ty <= 2); bulk = np.where(org, C, 0).sum(1) / np.where(org, n, 0).sum(1)
    L = [C[:, i] / n[:, i] for i in (1, 2, 3)]
    res[s] = dict(bulk=bulk, L=L, nlost=g("T_" + s, "NLOST").reshape(300), orgn=np.where(org, n, 0).sum(1), ninput=g("T_" + s, "NINPUT").reshape(300), avln=g("T_" + s, "AVLN").reshape(300, -1).sum(1))
b0 = 0
for yr in (1, 2, 5, 10, 25, 50, 100, 150, 200, 300):
    i = yr - 1; print("yr %3d | OI bulk %.2f L1-3 %s | REF bulk %.2f L1-3 %s" % (yr, res["OI"]["bulk"][i], [round(float(l[i]), 1) for l in res["OI"]["L"]], res["REF"]["bulk"][i], [round(float(l[i]), 1) for l in res["REF"]["L"]]))
dn = res["OI"]["nlost"] - res["REF"]["nlost"]; print("NLOST diff (OI-REF) y1-10 mean %.4f, y11-50 %.4f, y51-150 %.4f, y201-300 %.4f; cumulative 300 yr %.2f g/m2 (re-init added 109.15)" % (dn[:10].mean(), dn[10:50].mean(), dn[50:150].mean(), dn[200:].mean(), dn.sum()))
do = res["OI"]["orgn"] - res["REF"]["orgn"]; print("organic ORGN diff OI-REF: y1 %.1f y10 %.1f y100 %.1f y300 %.1f" % (do[0], do[9], do[99], do[299]))
print("AVLN col OI-REF: y1 %.3f y10 %.3f y100 %.3f y300 %.3f; REF AVLN y300 %.3f" % tuple([(res["OI"]["avln"] - res["REF"]["avln"])[i] for i in (0, 9, 99, 299)] + [res["REF"]["avln"][299]]))
json.dump({s: {k: (v.tolist() if not isinstance(v, list) else [x.tolist() for x in v]) for k, v in res[s].items()} for s in res}, open(D + "series122.json", "w"))
