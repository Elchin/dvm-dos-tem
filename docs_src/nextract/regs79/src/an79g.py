#!/usr/bin/env python3
"""§79 gate scoring for one off/on pair, config as written. usage: an79g.py OUT.json A B EQYEARS PYEARS(=100) SPYEARS(0|200) [REC_A REC_B]
Tolerances (REGPLAN_s77 + §78 REVIEW band + §79 float32-aware C): T5 pass<=0.1 K, REVIEW 0.1-0.5, fail >0.5; ALD pass<=2 cm, REVIEW 2-5, fail >5; C per-year max <= 0.015 gC m-2 yr-1; water <= 0.1 %P; N per-year <= 1e-3, cumulative <= 2e-2 g N / 1000 eq yr; energy |res| <= 1e-2, 0 unattributed, 0 fallbacks; layer gate: 0 layer-count switches in last 100 eq yr; NPP +-5 % flag +-10 % fail; VEGC +-10 %; soil C +-2 %/5 %."""
import sys, json, csv, numpy as np, an78b as m
from pathlib import Path
S2 = m.S2
out, A, B, NEQ, NP, NSP = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
CTOL = 0.015
def vegc_dec(site, st):
    a = m.rd(site, "VEGC", "monthly", st)
    if a is None: a = m.rd(site, "VEGC", "yearly", st); return np.nansum(a.reshape(a.shape[0], -1), axis=1)
    a = np.nansum(a.reshape(a.shape[0], -1), axis=1); return a.reshape(-1, 12)[:, 11]
def cclosure(site, st):
    S = sum(m.ysum(site, v, st) for v in ("MINEC", "SHLWC", "DEEPC", "DEADC", "DWDC")) + vegc_dec(site, st)
    f = m.ysum(site, "NPP", st) - m.ysum(site, "RHSOM", st) - m.ysum(site, "RHDWD", st)
    r = ((S[1:] - S[:-1]) - f[1:])[:-1]; return dict(C_max_abs=float(np.abs(r).max()), C_mean=float(r.mean()), verdict="pass" if np.abs(r).max() <= CTOL else "FAIL")
def stage_days():
    d0 = {"pr": 0, "eq": NP * 365, "sp": (NP + NEQ) * 365}; d1 = {"pr": NP * 365, "eq": (NP + NEQ) * 365, "sp": (NP + NEQ + NSP) * 365}; return d0, d1
def water(site):
    f = S2 / site / "output" / "water_daily.csv"; need = ["rain", "snow", "eet", "qover", "qdrain", "W_moss_liq", "W_moss_ice", "W_soil_liq", "W_soil_ice", "puddle", "veg_rwater", "veg_snow", "swe"]
    rows = []
    with open(f) as fh:
        r = csv.reader(fh); h = next(r); idx = [h.index(k) for k in need]
        for ln in r: rows.append([float(ln[i]) for i in idx])
    a = np.array(rows); k = dict(zip(need, a.T)); P = k["rain"] + k["snow"]; S = sum(k[v] for v in need[5:]); d0, d1 = stage_days(); res = {}
    for nm in ("pr", "eq", "sp"):
        if nm == "sp" and NSP == 0: continue
        a0, a1 = d0[nm], min(d1[nm], len(P)); yrs = (a1 - a0) // 365; ann = []
        for y in range(1, yrs - 1):
            s, e = a0 + y * 365, a0 + (y + 1) * 365; r_ = P[s:e].sum() - k["eet"][s:e].sum() - k["qover"][s:e].sum() - k["qdrain"][s:e].sum() - (S[e - 1] - S[s - 1]); ann.append(100 * r_ / P[s:e].sum())
        res[nm] = dict(years=yrs, max_abs_pctP=float(np.abs(ann).max()))
    return res
def energy(site):
    f = S2 / site / "output" / "energy_daily.csv"
    with open(f) as fh:
        r = csv.reader(fh); h = next(r); c = {x: i for i, x in enumerate(h)}; a = np.array([[float(ln[c[k]]) for k in ("res", "unattr", "fallbacks")] for ln in r])
    return dict(days=len(a), max_abs_res=float(np.abs(a[:, 0]).max()), max_unattr=float(np.abs(a[:, 1]).max()), fallbacks=float(a[:, 2].sum()))
def netnmin_org(site, st, y0, y1, nl=5):
    a = m.rd(site, "NETNMIN", "monthly", st)  # (t, layer)
    a = np.nan_to_num(a[:, :nl]); yrs = a.shape[0] // 12; vals = []
    for y in range(y0, min(y1, yrs - 1)):
        vals.append(a[y * 12 + 7: y * 12 + 19].sum())  # Aug(y) .. Jul(y+1)
    lt = m.rd(site, "LAYERTYPE", "yearly", st)[y1 - 1, :nl]
    return dict(mean_Aug2Aug_L1_5=float(np.mean(vals)), layertype_L1_5=[int(x) for x in np.nan_to_num(lt, nan=-9)], by_layer=[float(np.mean([np.nan_to_num(m.rd(site, "NETNMIN", "monthly", st))[y * 12 + 7: y * 12 + 19, l].sum() for y in range(y0, min(y1, yrs - 1))])) for l in range(nl)])
def pool(site, st, y0, y1, ck):
    av = m.rd(site, "AVLN", "yearly", st); dz = m.rd(site, "LAYERDZ", "yearly", st); lt = m.rd(site, "LAYERTYPE", "yearly", st)
    tot = np.nansum(av, axis=1); mx = np.nanargmax(np.nan_to_num(av[y1 - 1]));  # layer holding the largest AVLN at the end of the window
    top = np.concatenate([[0], np.nancumsum(dz[y1 - 1])[:-1]])
    r = dict(layer_at_end=int(mx), depth_top_m=float(top[mx]), dz_m=float(dz[y1 - 1, mx]), layertype=int(np.nan_to_num(lt[y1 - 1, mx], nan=-9)), AVLN_layer_win=float(np.nanmean(av[y0:y1, mx])), AVLN_total_win=float(np.nanmean(tot[y0:y1])), share=float(np.nanmean(av[y0:y1, mx]) / np.nanmean(tot[y0:y1])))
    r["track"] = {int(y): [float(np.nan_to_num(av[y - 1, mx])), float(np.nan_to_num(tot[y - 1]))] for y in ck if y <= av.shape[0]}
    # largest layer below 0.5 m at each checkpoint (the stranded-pool candidate is a deep mineral layer)
    deep = {}
    for y in ck:
        if y > av.shape[0]: continue
        tp = np.concatenate([[0], np.nancumsum(dz[y - 1])[:-1]]); a = np.nan_to_num(av[y - 1]).copy(); a[~(tp >= 0.5)] = 0; j = int(np.argmax(a)); deep[int(y)] = dict(layer=j, depth_top=float(tp[j]), avln=float(a[j]), total=float(np.nansum(av[y - 1])))
    r["deep_max_layer_by_year"] = deep; return r
def one(s):
    d = {}
    for st in ("eq", "sp"):
        if st == "sp" and NSP == 0: continue
        d["closure_" + st] = m.stage_closure(s, st); d["C_" + st] = cclosure(s, st); d["layers_" + st] = m.layers(s, st)
    d["N_cum_eq_restart"] = m.eq_cum_N(s); d["water"] = water(s); d["energy"] = energy(s); d["wall_s"] = m.runtime(s.replace("N2_T_", "")) if False else None
    w0, w1 = NEQ - 100, NEQ - 1
    d["gate_eq"] = m.gates(s, "eq", w0, w1); d["gate_eq"]["VEGC"] = float(vegc_dec(s, "eq")[w0:w1].mean())
    d["netnmin_org_eq"] = netnmin_org(s, "eq", w0, w1); d["pool_eq"] = pool(s, "eq", w0, w1, [50, 100, 200, 300, 400, 500, 586, 700, 900, 999])
    d["therm_eq"] = m.thermal(s, "eq", w0, w1)
    if NSP: d["therm_sp_21_40"] = m.thermal(s, "sp", 20, 40); d["therm_sp_late"] = m.thermal(s, "sp", NSP - 20, NSP - 1); d["netnmin_org_sp"] = netnmin_org(s, "sp", NSP - 20, NSP - 1)
    return d
R = {A: one(A), B: one(B)}
a, b = R[A], R[B]; sc = {}
for w in [k for k in ("therm_eq", "therm_sp_21_40", "therm_sp_late") if k in a]:
    sc[w] = {}
    for k in ("T005_JJA", "T005_DJF", "T005_ann", "T050_ann", "T100_ann"): dd = b[w][k] - a[w][k]; sc[w][k] = dict(d=dd, verdict=m.band(dd, 0.1, 0.5))
    dd = (b[w]["ALD"] - a[w]["ALD"]) * 100; sc[w]["ALD_cm"] = dict(d=dd, verdict=m.band(dd, 2, 5))
R["score"] = sc
json.dump(R, open(out, "w"), indent=1, default=float)
for s in (A, B):
    d = R[s]; print("==", s); print(" closure N eq", d["closure_eq"]["N_max_abs_per_yr"], "cum", d["N_cum_eq_restart"]["resid_per_1000yr"], "| C eq", d["C_eq"], "| water", d["water"], "| energy", d["energy"], "| layers eq", d["layers_eq"])
    g = d["gate_eq"]; print(" gate eq", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in g.items() if k not in ("VEGC_by_pft",)})
    print(" netnmin L1-5 Aug-Aug", d["netnmin_org_eq"]); p = d["pool_eq"]; print(" pool layer", {k: p[k] for k in ("layer_at_end", "depth_top_m", "share", "AVLN_layer_win", "AVLN_total_win")}); print(" deep max layer by year", {y: (v["layer"], round(v["depth_top"], 2), round(v["avln"], 3), round(v["total"], 3)) for y, v in p["deep_max_layer_by_year"].items()})
print(json.dumps(sc, default=float, indent=0))
