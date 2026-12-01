#!/usr/bin/env python3
"""Section 78 REGS1 scoring (read-only on the run dirs). usage: an78.py OUT.json A_SITE B_SITE   (site = N2_T_R78_<name>)
R3 closure (C, N, water, energy), R4 gate table off vs on, R5 layer gate, R6 T5/ALD (pass <=0.1 K / 2 cm, REVIEW 0.1-0.5 K / 2-5 cm, fail beyond), R9 runtime.
Stages: eq (1000 yr) and sp (200 yr); the last model year of each stage is excluded from per-year gates."""
import sys, json, numpy as np, netCDF4, os, re
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; T = Path.home() / "tem-dev/hg_t2"
def rd(site, v, kind, stage):
    f = S2 / site / "output" / f"{v}_{kind}_{stage}.nc"
    if not f.exists(): return None
    d = netCDF4.Dataset(f); d.set_auto_mask(False); a = np.array(d.variables[v][:], dtype=float); a[(a < -1e30) | (a > 1e30)] = np.nan; return a
def ysum(site, v, stage):
    """annual total over all non-time dims (yearly file, else monthly summed by 12)"""
    a = rd(site, v, "yearly", stage)
    if a is not None: return np.nansum(a.reshape(a.shape[0], -1), axis=1)
    a = rd(site, v, "monthly", stage); m = np.nansum(a.reshape(a.shape[0], -1), axis=1); return m.reshape(-1, 12).sum(1)
def ymean_pft(site, v, stage):
    a = rd(site, v, "yearly", stage)
    if a is None: a = rd(site, v, "monthly", stage); a = a.reshape(-1, 12, *a.shape[1:]).mean(1)
    return a.reshape(a.shape[0], -1)
def stage_closure(site, stage):
    out = {}
    n = len(ysum(site, "NINPUT", stage))
    Np = sum(ysum(site, v, stage) for v in ("VEGNTOT", "ORGN", "AVLN", "DEADN", "DWDN")); fN = ysum(site, "NINPUT", stage) - ysum(site, "NLOST", stage)
    rN = (Np[1:] - Np[:-1]) - fN[1:]; rN = rN[:-1]  # exclude first (no previous) and last model year
    Cp = sum(ysum(site, v, stage) for v in ("MINEC", "SHLWC", "DEEPC", "VEGC", "DEADC", "DWDC")); fC = ysum(site, "NPP", stage) - ysum(site, "RHSOM", stage) - ysum(site, "RHDWD", stage)
    rC = (Cp[1:] - Cp[:-1]) - fC[1:]; rC = rC[:-1]
    out["years"] = n
    out["N_max_abs_per_yr"] = float(np.nanmax(np.abs(rN))); out["N_mean_per_yr"] = float(np.nanmean(rN)); out["N_cum_sum"] = float(np.nansum(rN))
    out["C_max_abs_per_yr"] = float(np.nanmax(np.abs(rC))); out["C_mean_per_yr"] = float(np.nanmean(rC))
    out["C_last100_max_abs"] = float(np.nanmax(np.abs(rC[-100:]))); out["N_last100_max_abs"] = float(np.nanmax(np.abs(rN[-100:])))
    return out
POOLS = ("orgn", "avln", "strn", "labn", "deadn", "wdebrisn")
def rstore(f):
    r = netCDF4.Dataset(f); r.set_auto_mask(False); s = {}
    for v in POOLS:
        a = np.array(r[v][:], dtype=float); a[(a < -1e30) | (a > 1e30)] = np.nan; s[v] = float(np.nansum(a))
    return s
def eq_cum_N(site):
    o = S2 / site / "output"; pr, eq = rstore(o / "restart-pr.nc"), rstore(o / "restart-eq.nc")
    fl = float(ysum(site, "NINPUT", "eq").sum() - ysum(site, "NLOST", "eq").sum()); dn = sum(eq[v] - pr[v] for v in POOLS)
    return dict(dN=dn, flux=fl, resid=dn - fl, resid_per_1000yr=(dn - fl) / len(ysum(site, "NINPUT", "eq")) * 1000)
def water(site):
    """water closure from water_daily.csv (day index 0 = start of pr): per stage P - EET - qover - qdrain - dS; storage = moss+soil liq/ice + puddle + veg_rwater + veg_snow + swe"""
    import csv
    f = S2 / site / "output" / "water_daily.csv"; rows = []
    hdr = None; col = {}
    with open(f) as fh:
        r = csv.reader(fh); hdr = next(r); col = {h: i for i, h in enumerate(hdr)}
        need = ["rain", "snow", "eet", "qover", "qdrain", "W_moss_liq", "W_moss_ice", "W_soil_liq", "W_soil_ice", "puddle", "veg_rwater", "veg_snow", "swe"]
        idx = [col[k] for k in need]
        for ln in r: rows.append([float(ln[i]) for i in idx])
    a = np.array(rows); k = dict(zip(need, a.T)); P = k["rain"] + k["snow"]; S = sum(k[v] for v in need[5:])
    nd = len(P); res = {}
    for nm, (d0, d1) in {"pr": (0, 36500), "eq": (36500, 36500 + 365000), "sp": (401500 if False else 36500 + 365000, 36500 + 365000 + 73000)}.items():
        if d1 > nd: d1 = nd
        if d1 - d0 < 730: continue
        yrs = (d1 - d0) // 365; ann = []
        for y in range(1, yrs - 1):  # skip first and last year
            s, e = d0 + y * 365, d0 + (y + 1) * 365
            r_ = P[s:e].sum() - k["eet"][s:e].sum() - k["qover"][s:e].sum() - k["qdrain"][s:e].sum() - (S[e - 1] - S[s - 1])
            ann.append(100 * r_ / max(P[s:e].sum(), 1e-9))
        ann = np.array(ann); res[nm] = dict(years=yrs, mean_pctP=float(ann.mean()), max_abs_pctP=float(np.abs(ann).max()), Pmean=float(P[d0:d1].sum() / yrs))
    res["days_total"] = nd; return res
def energy(site):
    import csv
    f = S2 / site / "output" / "energy_daily.csv"
    with open(f) as fh:
        r = csv.reader(fh); h = next(r); col = {x: i for i, x in enumerate(h)}; rows = np.array([[float(ln[col[c]]) for c in ("res", "unattr", "fallbacks", "resday")] for ln in r])
    nd = len(rows); out = {"days": nd, "max_abs_res": float(np.abs(rows[:, 0]).max()), "sum_unattr": float(np.abs(rows[:, 1]).sum()), "max_abs_unattr": float(np.abs(rows[:, 1]).max()), "sum_fallbacks": float(rows[:, 2].sum()), "max_abs_resday": float(np.abs(rows[:, 3]).max())}
    for nm, (d0, d1) in {"pr": (0, 36500), "eq": (36500, 401500), "sp": (401500, 474500)}.items():
        if d0 < nd: seg = rows[d0:min(d1, nd)]; out[nm] = {"max_abs_res": float(np.abs(seg[:, 0]).max()), "unattr_max": float(np.abs(seg[:, 1]).max()), "fallbacks": float(seg[:, 2].sum())}
    return out
def layers(site, stage):
    lt = rd(site, "LAYERTYPE", "yearly", stage); dz = rd(site, "LAYERDZ", "yearly", stage)
    lt = lt.reshape(lt.shape[0], lt.shape[1], -1)[:, :, 0]; dz = dz.reshape(dz.shape[0], dz.shape[1], -1)[:, :, 0]
    cnt = np.sum(np.isfinite(dz) & (dz > 0), axis=1); sig = [tuple(np.nan_to_num(lt[i], nan=-9).astype(int)) for i in range(len(lt))]
    sw_all = int(sum(1 for i in range(1, len(sig)) if sig[i] != sig[i - 1] or cnt[i] != cnt[i - 1])); sw100 = int(sum(1 for i in range(len(sig) - 100, len(sig)) if sig[i] != sig[i - 1] or cnt[i] != cnt[i - 1]))
    return dict(layer_count_min=int(cnt.min()), layer_count_max=int(cnt.max()), switches_all=sw_all, switches_last100=sw100, final_count=int(cnt[-1]))
def thermal(site, stage, y0, y1):
    ald = rd(site, "ALD", "yearly", stage).reshape(-1); dz = rd(site, "LAYERDZ", "yearly", stage); dz = dz.reshape(dz.shape[0], dz.shape[1], -1)[:, :, 0]
    Tl = rd(site, "TLAYER", "monthly", stage); ymon = True
    if Tl is None: Tl = rd(site, "TLAYER", "yearly", stage); ymon = False
    Tl = Tl.reshape(Tl.shape[0], Tl.shape[1], -1)[:, :, 0]
    dzm = np.nanmean(dz[y0:y1], axis=0); dzm = np.nan_to_num(dzm, nan=0.0); top = np.concatenate([[0], np.cumsum(dzm)[:-1]]); mid = top + dzm / 2; ok = dzm > 0
    M = Tl[y0 * 12:y1 * 12].reshape(-1, 12, Tl.shape[1]) if ymon else Tl[y0:y1][:, None, :]
    def at(Mx, d): return float(np.interp(d, mid[ok], Mx[ok]))
    ann = np.nanmean(M, axis=(0, 1)); jja = np.nanmean(M[:, 5:8], axis=(0, 1)); djf = np.nanmean(np.concatenate([M[:, 11:12], M[:, 0:2]], axis=1), axis=(0, 1))
    r = dict(ALD=float(np.nanmean(ald[y0:y1])), ALD_series=[float(x) for x in ald[::max(1, len(ald) // 40)]])
    for d in (0.05, 0.5, 1.0): r[f"T{int(d*100):03d}_ann"] = at(ann, d); r[f"T{int(d*100):03d}_JJA"] = at(jja, d); r[f"T{int(d*100):03d}_DJF"] = at(djf, d)
    r["ald_full"] = [float(x) for x in ald]; return r
def gates(site, stage, y0, y1):
    g = {}
    for v in ("NPP", "GPP", "NETNMIN", "NIMMOB", "NUPTAKEORG", "NUPTAKEST", "NUPTAKELAB", "NINPUT", "NLOST"):
        try: g[v] = float(ysum(site, v, stage)[y0:y1].mean())
        except Exception as e: g[v] = None
    for v in ("VEGC", "VEGNTOT", "ORGN", "AVLN", "DEADN", "DEADC", "DWDC", "LAI"):
        g[v] = float(ysum(site, v, stage)[y0:y1].mean())
    g["SOC"] = sum(float(ysum(site, v, stage)[y0:y1].mean()) for v in ("MINEC", "SHLWC", "DEEPC"))
    if g["NUPTAKEST"] is not None and g["NUPTAKELAB"] is not None: g["org_share"] = g["NUPTAKEORG"] / (g["NUPTAKEST"] + g["NUPTAKELAB"])
    g["soil_CN"] = g["SOC"] / g["ORGN"]
    orgn = ysum(site, "ORGN", stage); g["ORGN_slope_last200_gN_per_yr"] = float(np.polyfit(np.arange(200), orgn[-201:-1], 1)[0]) if len(orgn) >= 201 else None
    v = ymean_pft(site, "VEGC", stage)[y0:y1].mean(0); g["VEGC_by_pft"] = [float(x) for x in v]
    mz = rd(site, "MOSSDZ", "yearly", stage); g["MOSSDZ_cm"] = float(np.nanmean(mz.reshape(mz.shape[0], -1)[y0:y1]) * 100)
    return g
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
def runtime(site):
    nm = site.replace("N2_T_", ""); f = T / "out" / f"N2_T_{nm}.time"; w = None
    if f.exists(): w = float(re.search(r"WALL=(\d+(\.\d+)?)", f.read_text())[1])
    return w
if __name__ == "__main__":
    outf, A, B = sys.argv[1], sys.argv[2], sys.argv[3]; R = {}
    for s in (A, B):
        d = {}
        for st in ("eq", "sp"): d["closure_" + st] = stage_closure(s, st); d["layers_" + st] = layers(s, st)
        d["N_cum_eq_restart"] = eq_cum_N(s); d["water"] = water(s); d["energy"] = energy(s); d["wall_s"] = runtime(s)
        d["gate_eq_900_999"] = gates(s, "eq", 900, 999); d["gate_sp_181_199"] = gates(s, "sp", 180, 199)
        d["therm_sp_21_40"] = thermal(s, "sp", 20, 40); d["therm_sp_181_199"] = thermal(s, "sp", 180, 199); d["therm_eq_900_999"] = thermal(s, "eq", 900, 999)
        R[s] = d
    a, b = R[A], R[B]; sc = {}
    for w in ("therm_eq_900_999", "therm_sp_21_40", "therm_sp_181_199"):
        sc[w] = {}
        for k in ("T005_JJA", "T005_DJF", "T005_ann", "T050_ann", "T100_ann"): dd = b[w][k] - a[w][k]; sc[w][k] = dict(d=dd, verdict=band(dd, 0.1, 0.5))
        dd = (b[w]["ALD"] - a[w]["ALD"]) * 100; sc[w]["ALD_cm"] = dict(d=dd, verdict=band(dd, 2, 5))
        ma = float(np.max(np.abs(np.array(b[w]["ald_full"]) - np.array(a[w]["ald_full"])))) * 100 if len(b[w]["ald_full"]) == len(a[w]["ald_full"]) else None
        sc[w]["ALD_max_abs_yearly_cm"] = ma
    R["score"] = sc; R["runtime_ratio_B_over_A"] = (b["wall_s"] / a["wall_s"]) if a["wall_s"] and b["wall_s"] else None
    json.dump(R, open(outf, "w"), indent=1, default=float)
    print(json.dumps(sc, indent=1, default=float)); print("runtime B/A", R["runtime_ratio_B_over_A"])
