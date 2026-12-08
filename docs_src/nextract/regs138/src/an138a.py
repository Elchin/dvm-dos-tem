# §138a: item 5 continuation, RI vs REF chains to year 600 (y301-600 = N2_T_R138_RI / _REF from the year-300 restarts). usage: an138a.py OUT.json
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx", "N2_T_R138_RI"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300", "N2_T_R138_REF"]}
WIN = {"y101-200": (100, 200), "y201-300": (200, 300), "y301-400": (300, 400), "y401-500": (400, 500), "y501-600": (500, 600), "y551-600": (550, 600), "y591-600": (590, 600)}
def rd(s, v, kind="yearly"):
    a = nc.Dataset(S / s / "output" / f"{v}_{kind}_eq.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, float); a[np.abs(a) > 1e20] = np.nan; return a[..., 0, 0]
def cat(ss, v, kind="yearly"): return np.concatenate([rd(s, v, kind) for s in ss], axis=0)
def ann(ss, v): a = cat(ss, v, "monthly"); a = np.nansum(a.reshape(a.shape[0], -1), axis=1); return a.reshape(-1, 12).sum(1)
def firstdiff_lines(a, b, nmax=200000):
    with open(a) as fa, open(b) as fb:
        fa.readline(); fb.readline()
        for i, (x, y) in enumerate(zip(fa, fb)):
            if x != y: return i
            if i > nmax: return None
    return None
def firstdiff_mon(s1, s2, v):
    a = np.nan_to_num(rd(s1, v, "monthly")); b = np.nan_to_num(rd(s2, v, "monthly")); n = min(len(a), len(b))
    d = np.where(np.any((a[:n] != b[:n]).reshape(n, -1), axis=1))[0]; return int(d[0]) if len(d) else None
V = {}
for arm, ss in CH.items():
    NPP, GPP, RH = ann(ss, "NPP"), ann(ss, "GPP"), ann(ss, "RHSOM"); ALD = cat(ss, "ALD").reshape(-1)
    Tl = cat(ss, "TLAYER", "monthly"); dz = cat(ss, "LAYERDZ"); T = cat(ss, "LAYERTYPE"); n = len(NPP); T5 = []
    for y in range(n):
        z = np.nan_to_num(dz[y], nan=0.0); top = np.concatenate([[0], np.cumsum(z)[:-1]]); mid = top + z / 2; ok = z > 0
        T5.append(np.mean([np.interp(0.05, mid[ok], Tl[y * 12 + m][ok]) for m in (5, 6, 7)]))
    C = sum(np.nan_to_num(cat(ss, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); ON = np.nan_to_num(cat(ss, "ORGN"))
    org = np.isin(np.round(np.nan_to_num(T, nan=-1)), [1, 2]) & (np.nan_to_num(dz) > 0)
    V[arm] = dict(NPP=NPP, GPP=GPP, RH=RH, ALD=ALD, T5=np.array(T5), SHLW_DEEPC=np.nan_to_num(cat(ss, "SHLWC")) + np.nan_to_num(cat(ss, "DEEPC")),
                  SOC_org=np.where(org, C, 0).sum(1), SOC_L13=C[:, 1:4].sum(1), SOC_L46=C[:, 4:7].sum(1), MINEC=np.nan_to_num(cat(ss, "MINEC")),
                  ORGN_org=np.where(org, ON, 0).sum(1), ORGN_L13=ON[:, 1:4].sum(1), ORGN_L46=ON[:, 4:7].sum(1), ORGN_tot=ON.sum(1), VEGC=ann(ss, "VEGC") / 12.0)
out = {"windows": {}, "settle": {}}
KEYS = ["NPP", "GPP", "RH", "ALD", "T5", "SHLW_DEEPC", "SOC_org", "SOC_L13", "SOC_L46", "MINEC", "ORGN_org", "ORGN_L13", "ORGN_L46", "ORGN_tot", "VEGC"]
for k, (a, b) in WIN.items():
    out["windows"][k] = {v: [float(np.nanmean(V["RI"][v][a:b])), float(np.nanmean(V["REF"][v][a:b]))] for v in KEYS}
for v in ("SOC_L46", "SOC_L13", "SOC_org", "ORGN_org", "ORGN_tot", "SHLW_DEEPC"):
    out["windows"].setdefault("y300", {})[v] = [float(V["RI"][v][299]), float(V["REF"][v][299])]; out["windows"].setdefault("y600", {})[v] = [float(V["RI"][v][599]), float(V["REF"][v][599])]
SW = {'y201-300': (200, 300), 'y301-400': (300, 400), 'y401-500': (400, 500), 'y501-600': (500, 600), 'y401-600': (400, 600)}
for v in KEYS:
    d = V["RI"][v] - V["REF"][v]; rel = d / V["REF"][v]; o = {}
    for wn, (a, b) in SW.items():
        t = np.arange(a, b); p, cov = np.polyfit(t, d[a:b], 1, cov=True); pr, covr = np.polyfit(t, rel[a:b], 1, cov=True)
        o[wn] = dict(diff=float(np.nanmean(d[a:b])), rel_pct=float(np.nanmean(rel[a:b]) * 100), slope_diff_per100=float(p[0] * 100), ci95=float(1.96 * np.sqrt(cov[0, 0]) * 100), slope_rel_pct_per100=float(pr[0] * 1e4), ci95_rel=float(1.96 * np.sqrt(covr[0, 0]) * 1e4))
    o["min_rel_pct_year"] = [float(np.min(rel) * 100), int(np.argmin(rel)) + 1]; o["max_rel_pct_year"] = [float(np.max(rel) * 100), int(np.argmax(rel)) + 1]
    out["settle"][v] = o
r0, f0 = CH["RI"][0], CH["REF"][0]
g4 = dict(NPP_month=firstdiff_mon(r0, f0, "NPP"), VEGC_month=firstdiff_mon(r0, f0, "VEGC"), energy_day=firstdiff_lines(S / r0 / "output/energy_daily.csv", S / f0 / "output/energy_daily.csv"),
          water_day=firstdiff_lines(S / r0 / "output/water_daily.csv", S / f0 / "output/water_daily.csv"))
a1, a0 = rd(r0, "ALD").reshape(-1), rd(f0, "ALD").reshape(-1); n = min(len(a1), len(a0)); dd = np.where(a1[:n] != a0[:n])[0]; g4["ALD_year"] = int(dd[0]) if len(dd) else None
tl1, tl0 = rd(r0, "TLAYER", "monthly"), rd(f0, "TLAYER", "monthly"); n = min(len(tl1), len(tl0)); dd = np.where(np.any(np.nan_to_num(tl1[:n]) != np.nan_to_num(tl0[:n]), axis=1))[0]; g4["TLAYER_month"] = int(dd[0]) if len(dd) else None
vm = min([x for x in (g4["NPP_month"], g4["VEGC_month"]) if x is not None], default=None)
g4["veg_first_day"] = None if vm is None else int(vm // 12 * 365 + [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334][vm % 12])
ph = [x for x in (g4["energy_day"], g4["water_day"]) if x is not None]; g4["phys_first_day"] = min(ph) if ph else None
g4["pass"] = g4["phys_first_day"] is None or (g4["veg_first_day"] is not None and g4["phys_first_day"] >= g4["veg_first_day"])
out["G4"] = g4
out["series"] = {arm: {v: [float(x) for x in V[arm][v]] for v in KEYS} for arm in V}
import re, subprocess
ev = {}
for arm in ("N2_T_R138_RI", "N2_T_R138_REF"):
    L = open(S / arm / "run.log", errors="ignore").read()
    ev[arm] = dict(safety=re.findall(r"Integrator safety net summary.*", L)[-1:], nstarve=[x[-140:] for x in re.findall(r"NSTARVE summary.*", L)[-1:]], gave_up_lines=L.count("Soil integrator safety net: gave up"),
                   orgreinit=re.findall(r"ORGREINIT.*", L)[:2], exit=re.findall(r"EXIT=\d+", L))
out["events"] = ev
json.dump(out, open(sys.argv[1], "w"))
for k in ("y201-300", "y301-400", "y401-500", "y501-600", "y591-600", "y300", "y600"):
    w = out["windows"][k]; print(k, {v: (round(w[v][0], 3), round(w[v][1], 3), "%+.2f%%" % ((w[v][0] / w[v][1] - 1) * 100)) for v in w})
for v in KEYS: s = out["settle"][v]; print("settle", v, {w: (round(s[w]["rel_pct"], 2), round(s[w]["slope_rel_pct_per100"], 3), round(s[w]["ci95_rel"], 3)) for w in SW}, "min", [round(x, 2) for x in s["min_rel_pct_year"]], "max", [round(x, 2) for x in s["max_rel_pct_year"]])
print("G4", g4); print("events", json.dumps(ev))
