# §137a: item 5 (C and thermal side intact), RI vs REF at Toolik CMT06, existing output only. usage: an137a.py OUT.json
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
WIN = {"y1-10": (0, 10), "y51-100": (50, 100), "y101-200": (100, 200), "y201-300": (200, 300), "y291-300": (290, 300)}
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
    out["windows"].setdefault("y300", {})[v] = [float(V["RI"][v][299]), float(V["REF"][v][299])]
t = np.arange(200, 300)
for v in KEYS:
    d = V["RI"][v] - V["REF"][v]; rel = d / V["REF"][v]
    p, cov = np.polyfit(t, d[200:300], 1, cov=True); pr, covr = np.polyfit(t, rel[200:300], 1, cov=True)
    out["settle"][v] = dict(diff_y101_200=float(np.nanmean(d[100:200])), diff_y201_300=float(np.nanmean(d[200:300])), diff_y201_250=float(np.nanmean(d[200:250])), diff_y251_300=float(np.nanmean(d[250:300])),
                            slope_diff_per100=float(p[0] * 100), slope_diff_per100_ci95=float(1.96 * np.sqrt(cov[0, 0]) * 100), slope_rel_pct_per100=float(pr[0] * 1e4), slope_rel_ci95_pct=float(1.96 * np.sqrt(covr[0, 0]) * 1e4))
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
json.dump(out, open(sys.argv[1], "w"))
for k in ("y101-200", "y201-300", "y291-300", "y300"):
    w = out["windows"][k]; print(k, {v: (round(w[v][0], 3), round(w[v][1], 3), "%+.2f%%" % ((w[v][0] / w[v][1] - 1) * 100)) for v in w})
for v in KEYS: s = out["settle"][v]; print("settle", v, {kk: round(x, 4) for kk, x in s.items()})
print("G4", g4)
