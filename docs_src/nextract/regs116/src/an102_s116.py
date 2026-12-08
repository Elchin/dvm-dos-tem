#!/usr/bin/env python3
# §116: an102_s114 + env CKSITE / CMT for the bulk density used in the ug/g conversion (default CK, CMT06).
"""§102 scorer (an101 + PREREG §14: G2 DIN no worse with a 2 % tolerance; R102 sites). §101 scorer (an99 + R100/R101 sites). §99 scorer (an98 + R99 sites). §96 scorer (an95 + G4 for R96 sites and N2_T_R91_P_R03*). §95 scorer = an92.py + APPROVED §8/§9 scoring + safety-net events (an95_add.py). §92 scorer, items 2 and 3 (read-only on existing output). usage: an92.py OUT.json MODE Y0 Y1 REF_SITE[:RY0:RY1] SITE ...
MODE L (item 2, 2000-yr T1/T2 screen): LOCKED r-rule as amended (t314s2610), REF = N2_T_R89_C_K window y1901-2000 (its own eq years);
MODE F (item 3, fnloss_over_factor pre-screen): REF = N2_T_R91_P_P0 same years; forward rule in rules92_predefined.md.
G4 (both): first ALD / energy / water change vs the same-start off arm N2_T_R91_P_P0 must not precede the first vegetation (NPP/VEGC monthly) change.
Report-only: net min (output / raw), NPP, plant N uptake (output NUPTAKE* per PFT where written; implied mineral uptake budget
NINPUT + sum net_post - DIN - dAVLN_col for like-for-like with CK / P0), moss N uptake (L0 budget NINPUT - overland - dAVLN0, exact with T1 off; output for the
nonvascular PFTs 4-5), organic C:N (SHLWC+DEEPC)/ORGN(moss+organic), bulk C:N, organic AVLN band (ug/g, 2-24)."""
import sys, re, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; out, MODE, Y0, Y1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rs = sys.argv[5].split(":"); REF = rs[0]; RY0, RY1 = (int(rs[1]), int(rs[2])) if len(rs) == 3 else (Y0, Y1); SITES = sys.argv[6:]; OFF = __import__("os").environ.get("G4OFF", REF)   # §113: G4OFF env; §97: G4 first-difference reference = the scoring reference

# §114 GUARD: Y0/Y1 are 1-based INCLUSIVE years (Y0=51, Y1=150 is years 51-150, n=100). Y0=0 is rejected; a window of n years must slice exactly n yearly values of every scored site.
def _guard(y0, y1, what):
    if y0 < 1 or y1 < y0: sys.exit("GUARD: %s window %d-%d invalid (1-based inclusive years, Y0>=1)" % (what, y0, y1))
_guard(Y0, Y1, "arm"); _guard(RY0, RY1, "ref")
def _guard_site(site, y0, y1):
    n = nc.Dataset(S / site / "output/NPP_monthly_eq.nc")["NPP"].shape[0] // 12
    if n < y1: sys.exit("GUARD: %s has %d years < Y1=%d" % (site, n, y1))
    if len(np.arange(n)[y0 - 1:y1]) != y1 - y0 + 1: sys.exit("GUARD: slice length mismatch")
print("WINDOW arm y%d-%d (n=%d) ref y%d-%d (n=%d)" % (Y0, Y1, Y1 - Y0 + 1, RY0, RY1, RY1 - RY0 + 1)); assert (Y1 - Y0) == (RY1 - RY0), "arm/ref window lengths differ"
for _s in [REF] + SITES: _guard_site(_s, *( (RY0, RY1) if _s == REF else (Y0, Y1) ))
L = (S / __import__("os").environ.get("CKSITE", "N2_T_R89_C_K") / "params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    mm = re.match(r"//\s*CMT(\d+)", l)
    if mm: cur = int(mm.group(1))
    if cur == int(__import__("os").environ.get("CMT", "6")) and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h", 3: "h"}
def ncv(site, v, f="yearly"):
    a = nc.Dataset(S / site / f"output/{v}_{f}_eq.nc")[v][:]; return np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, dtype=float)
def gppy(site):
    a = np.nan_to_num(ncv(site, "GPP", "monthly")[:, :, :, 0, 0]).sum(axis=(1, 2)); return a.reshape(-1, 12).sum(axis=1)
def firstdiff_lines(a, b, nmax=4000):
    with open(a) as fa, open(b) as fb:
        fa.readline(); fb.readline()
        for i, (x, y) in enumerate(zip(fa, fb)):
            if x != y: return i
            if i > nmax: return None
    return None
def firstdiff_mon(site, v):
    a = np.nan_to_num(ncv(site, v, "monthly")); b = np.nan_to_num(ncv(OFF, v, "monthly")); n = min(len(a), len(b), 120)
    d = np.where(np.any((a[:n] != b[:n]).reshape(n, -1), axis=1))[0]; return int(d[0]) if len(d) else None
def one(site, Y0, Y1):
    sl = slice(Y0 - 1, Y1); ny = Y1 - Y0 + 1; o = {"site": site, "window": [Y0, Y1]}
    rec = next((S / site / f for f in ("r102_record.json", "r101_record.json", "r100_record.json", "r99_record.json", "r98_record.json", "r97_record.json", "r96_record.json", "r95_record.json", "r92_record.json") if (S / site / f).exists()), S / site / "r92_record.json"); o["rec"] = json.load(open(rec))["extra"] if rec.exists() else None
    V = g.load([site]); d = g.gate(V, Y0, Y1); gw = g.gate(V, 1, len(V["NINPUT"]))
    npp = np.nan_to_num(np.asarray(m.ysum(site, "NPP", "eq"), dtype=float)); don = ncv(site, "DONLOST")[:, 0, 0]
    A = ncv(site, "AVLN")[:, :, 0, 0]; Z = ncv(site, "LAYERDZ")[:, :, 0, 0]; T = ncv(site, "LAYERTYPE")[:, :, 0, 0]; OR = ncv(site, "ORGN")[:, :, 0, 0]; ald = ncv(site, "ALD")[:, 0, 0]
    am = np.nanmean(A[sl], 0); zm = np.nanmean(Z[sl], 0); tt = np.round(np.nanmean(T[sl], 0)).astype(int); om = np.nanmean(OR[sl], 0); zt = np.concatenate([[0.0], np.cumsum(zm[:-1])]); aldm = float(np.nanmean(ald[sl]))
    nl = int(np.sum(np.isfinite(zm) & (zm > 0))); org = [i for i in range(1, nl) if tt[i] in (1, 2)]; mine = [i for i in range(nl) if tt[i] == 3]; mass = lambda i: zm[i] * BD[tm[tt[i]]]
    abv = sum(am[i] * (1.0 if zt[i] + zm[i] <= aldm else max(0.0, (aldm - zt[i]) / zm[i])) for i in range(nl))
    b = pd.read_csv(S / site / "output/bageq_layer.csv"); b = b[(b.yr >= Y0 - 1) & (b.yr <= Y1 - 1)]; L5 = b[b.il < 5]; l3 = b[(b.il == 3) & (b.m == 6)]
    forg = np.where(l3.net_raw < 0, np.maximum(0.0, l3.net_post - l3.net_raw), 0.0); bind = (l3.net_raw < 0) & ((l3.net_post - l3.net_raw) > 1e-12)
    nin = float(V["NINPUT"][sl].mean()); nlost = float(V["NLOST"][sl].mean()); dn = float(don[sl].mean()); din = nlost - dn
    Acol = np.nansum(np.where(np.isfinite(Z) & (Z > 0), A, 0.0), axis=1); dAcol = float((Acol[Y1 - 1] - Acol[Y0 - 2]) / ny) if Y0 >= 2 else float("nan")
    dA0 = float((A[Y1 - 1, 0] - A[Y0 - 2, 0]) / ny) if Y0 >= 2 else float("nan")
    sp = S / site / "output/nleach_split.csv"
    if sp.exists():
        s = pd.read_csv(sp); s = s[(s.yr >= Y0 - 1) & (s.yr <= Y1 - 1)]; over, drain = float(s.over.sum() / ny), float(s.drain.sum() / ny)
    else: over = drain = None
    o.update({"closure": gw["closure"], "res_mean": gw["residual_mean"], "res_max": gw["residual_max_abs"], "NINPUT": nin, "NLOST": nlost, "DON": dn, "DIN": din, "gain": nin - nlost, "gain_over_input": (nin - nlost) / nin,
              "over": over, "drain": drain, "NPP": float(npp[sl].mean()), "GPP": float(gppy(site)[sl].mean()), "ALD": aldm,
              "soilC_drift": d["soilC_drift"], "soilN_drift": d["soilN_drift"], "AVLN_layers": am[:nl].tolist(), "ORGN_layers": om[:nl].tolist(), "type": tt[:nl].tolist(),
              "L0_AVLN": float(am[0]), "L0_share_L0_4": float(am[0] / np.nansum(am[:5])), "org_ugg": float(sum(am[i] for i in org) / sum(mass(i) for i in org) * 1e6),
              "AVLN_mineral": float(sum(am[i] for i in mine)), "AVLN_above_ald": float(abv), "l3_type": int(tt[3]),
              "l3_jul_bind_frac": float(bind.mean()), "l3_jul_forgive": float(forg.sum() / ny),
              "netmin_L1_5_output": float(L5.net_post.sum() / ny), "netmin_L1_5_raw": float(L5.net_raw.sum() / ny),
              "netpost_all": float(b.net_post.sum() / ny), "implied_mineral_uptake": float(nin + b.net_post.sum() / ny - din - dAcol), "moss_uptake_L0_budget": (nin - over - dA0) if over is not None else None})
    nu = {}
    for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"):
        f = S / site / f"output/{v}_yearly_eq.nc"
        if f.exists(): x = np.nan_to_num(ncv(site, v)[sl, :, 0, 0]); nu[v] = {"total": float(x.sum(1).mean()), "nonvasc_4_5": float(x[:, 4:6].sum(1).mean()), "vasc_0_3_6": float((x[:, 0:4].sum(1) + x[:, 6]).mean())}
    o["NUPTAKE_output"] = nu or None
    if nu: o["plant_N_uptake_output_total"] = sum(v["total"] for v in nu.values()); o["moss_N_uptake_output"] = sum(v["nonvasc_4_5"] for v in nu.values())
    sh, dp, mi = (ncv(site, v)[:, 0, 0] for v in ("SHLWC", "DEEPC", "MINEC")); okz = np.isfinite(Z) & (Z > 0); ORz = np.where(okz, OR, 0.0)
    orgN = np.sum(np.where(np.isin(T, [0, 1, 2]) & okz, ORz, 0.0), axis=1); minN = np.sum(np.where((T == 3) & okz, ORz, 0.0), axis=1)
    o["CN_org"] = float(np.mean(((sh + dp) / orgN)[sl])); o["CN_min"] = float(np.mean((mi / minN)[sl])); o["CN_bulk"] = float(np.mean(((sh + dp + mi) / (orgN + minN))[sl]))
    soc = sh + dp + mi; n = len(soc)
    if n >= 200: o["soilC_last2_windows_reldiff_pct"] = float((soc[n - 100:].mean() / soc[n - 200:n - 100].mean() - 1) * 100); o["conv_soilC_0.5pct"] = abs(o["soilC_last2_windows_reldiff_pct"]) <= 0.5
    if site != OFF and (S / site / "output/energy_daily.csv").exists() and site.startswith(("N2_T_R92", "N2_T_R95", "N2_T_R96", "N2_T_R97", "N2_T_R98", "N2_T_R99", "N2_T_R100", "N2_T_R101", "N2_T_R102", "N2_T_R113", "N2_T_R114", "N2_T_R91_P_R03")):
        o["G4_first"] = {"NPP_month": firstdiff_mon(site, "NPP"), "VEGC_month": firstdiff_mon(site, "VEGC") if (S / site / "output/VEGC_monthly_eq.nc").exists() else None,
                         "energy_day": firstdiff_lines(S / site / "output/energy_daily.csv", S / OFF / "output/energy_daily.csv"),
                         "water_day": firstdiff_lines(S / site / "output/water_daily.csv", S / OFF / "output/water_daily.csv")}
        a1, a0 = ald[:300], ncv(OFF, "ALD")[:300, 0, 0]; dd = np.where(a1 != a0)[0]; o["G4_first"]["ALD_year"] = int(dd[0]) if len(dd) else None
    return o
band = lambda x: max(0.0, 2.0 - x, x - 24.0)
R = {"mode": MODE, "ref": one(REF, RY0, RY1)}; r0 = R["ref"]
for s in SITES:
    o = one(s, Y0, Y1); f4 = o.get("G4_first", {}); vm = min([v for v in (f4.get("NPP_month"), f4.get("VEGC_month")) if v is not None], default=None)
    phys = [v for v in (f4.get("energy_day"), f4.get("water_day")) if v is not None]; pday = min(phys) if phys else None
    vday = None if vm is None else int(vm // 12 * 365 + [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334][vm % 12])
    g4 = (pday is None) or (vday is not None and pday >= vday)
    gt = {"G1_closure": o["closure"] == "closed", "G2_DIN_no_worse": o["DIN"] <= r0["DIN"] * 1.02, "G2_DON_drop_le_10pct": o["DON"] >= 0.9 * r0["DON"],
          "G3_NPP_10pct": abs(o["NPP"] / r0["NPP"] - 1) <= 0.10, "G3_GPP_10pct": abs(o["GPP"] / r0["GPP"] - 1) <= 0.10, "G4_no_physics_before_veg": g4,
          "G5_band_no_worse": band(o["org_ugg"]) <= band(r0["org_ugg"]) + 1e-12, "G5_mineral_le_2x": o["AVLN_mineral"] <= 2 * r0["AVLN_mineral"], "G5_above_ALD_le_2x": o["AVLN_above_ald"] <= 2 * r0["AVLN_above_ald"]}
    o["G4_detail"] = {"veg_first_day": vday, "phys_first_day": pday}
    o["gates"] = gt; o["all_gates"] = all(gt.values())
    o["A"] = (o["l3_jul_bind_frac"] <= 0.5) and (o["l3_jul_forgive"] <= 0.5 * r0["l3_jul_forgive"]); o["B"] = o["L0_share_L0_4"] <= 0.5
    if MODE == "F": o["DIN_le_0.02"] = o["DIN"] <= 0.02
    o["delta_vs_ref"] = {k: (o[k] - r0[k]) if (o[k] is not None and r0[k] is not None) else None for k in ("NPP", "GPP", "DIN", "DON", "gain", "L0_AVLN", "org_ugg", "netmin_L1_5_output", "netmin_L1_5_raw", "implied_mineral_uptake", "CN_org", "l3_jul_forgive")}
    R[s] = o
# §95 item 3: APPROVED §8/§9 scoring (PREREG_stageB_s88 §8.2 + §9) and safety-net event counts, appended to the an92 scorer copy
def score8(o, r0):
    dU = o["implied_mineral_uptake"] / r0["implied_mineral_uptake"] - 1
    a = "improved" if dU >= 0.05 else ("worse" if dU <= -0.05 else "neutral")
    rb = o["CN_org"] / r0["CN_org"]; b = "improved" if rb <= 0.95 else ("worse" if rb >= 1.05 else "neutral")
    rc = o["org_ugg"] / r0["org_ugg"]; c = "worse" if band(o["org_ugg"]) > band(r0["org_ugg"]) + 1e-12 else ("improved" if rc >= 1.10 else "neutral")
    m = [a, b, c]; carry = bool(o["all_gates"]) and m.count("improved") >= 2 and "worse" not in m
    return {"a_dU_rel": dU, "a": a, "b_CNorg_ratio": rb, "b": b, "c_orgugg_ratio": rc, "c": c, "carried": carry}
def events(site):
    out = {}
    for f in ("integrator_safety_net.csv", "integrator_giveup_diag.csv"):
        p = S / site / "output" / f; out[f] = (sum(1 for _ in open(p)) - 1) if p.exists() else 0
    return out
R["ref"]["events"] = events(REF)
for s in SITES: R[s]["events"] = events(s); R[s]["score8"] = score8(R[s], r0); print(s, "events", R[s]["events"], "score8", R[s]["score8"], "gates failed", [a for a, v in R[s]["gates"].items() if not v])

json.dump(R, open(out, "w"), indent=1, default=float)
for k, o in R.items():
    if k == "mode": continue
    print("%-15s NPP %.2f GPP %.1f DIN %.4f over %s DON %.4f gain %.4f | L0 %.4f sh %.2f org %.2fug/g CNorg %.1f | L3 bind %.2f forg %.4f | nmin out %.4f raw %.4f | upt impl %.3f out %s moss bud %s out %s | dC %s conv %s | gates %s A %s B %s fail %s G4 %s"
          % (k[-15:], o["NPP"], o["GPP"], o["DIN"], None if o["over"] is None else round(o["over"], 4), o["DON"], o["gain"], o["L0_AVLN"], o["L0_share_L0_4"], o["org_ugg"], o["CN_org"], o["l3_jul_bind_frac"], o["l3_jul_forgive"],
             o["netmin_L1_5_output"], o["netmin_L1_5_raw"], o["implied_mineral_uptake"], None if not o.get("plant_N_uptake_output_total") else round(o["plant_N_uptake_output_total"], 3),
             None if o["moss_uptake_L0_budget"] is None else round(o["moss_uptake_L0_budget"], 4), None if not o.get("moss_N_uptake_output") else round(o["moss_N_uptake_output"], 4),
             o.get("soilC_last2_windows_reldiff_pct"), o.get("conv_soilC_0.5pct"), o.get("all_gates"), o.get("A"), o.get("B"), [a for a, v in o.get("gates", {}).items() if not v], o.get("G4_detail")))
