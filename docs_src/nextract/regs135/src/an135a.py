# §135a: item 4 (uptake real and accounted for) at Toolik CMT06 for RI, REF and the §133 arms C and P. Existing output only. Read only.
# usage: an135a.py OUT.json
import re, sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"],
      "R133C": ["N2_T_R133_C"], "R133P": ["N2_T_R133_P"]}
WIN = {"y1-10": (0, 10), "y91-100": (90, 100), "y101-200": (100, 200), "y201-300": (200, 300), "y291-300": (290, 300), "y1-300": (0, 300)}
TGT = [0.041, 1.758, 0.382, 0.089, 0.01, 0.033, 0.012]   # CMT06 Nuptake per PFT, pyddt calibration_targets.py line 214
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
def rd(s, v, kind="yearly"):
    a = nc.Dataset(S / s / "output" / f"{v}_{kind}_eq.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, float); a[np.abs(a) > 1e20] = np.nan; return a[..., 0, 0]
def cat(ss, v, kind="yearly"): return np.concatenate([rd(s, v, kind) for s in ss], axis=0)
def ann(ss, v):   # monthly -> yearly sum (g C/m2/yr)
    a = cat(ss, v, "monthly"); a = np.nansum(a.reshape(a.shape[0], -1), axis=1); return a.reshape(-1, 12).sum(1)
def tot(ss, v): a = cat(ss, v); return np.nansum(a.reshape(a.shape[0], -1), axis=1)
def bag(ss):
    fr = []; off = 0
    for s in ss:
        d = pd.read_csv(S / s / "output/bageq_layer.csv"); d = d[d.stage == "eq"].copy(); d["yr"] = d["yr"] + off; off = d["yr"].max() + 1; fr.append(d)
    return pd.concat(fr)
def logparse(ss):
    o = {"norg_summary": [], "nstarve_summary": [], "safety": []}
    for s in ss:
        for l in open(S / s / "run.log", errors="ignore"):
            if l.startswith("NORG summary"): o["norg_summary"].append(l.strip())
            elif l.startswith("NSTARVE summary"): o["nstarve_summary"].append(l.strip())
            elif "Integrator safety net summary" in l: o["safety"].append(l.strip()[-160:])
    return o
def win(x, a, b): return float(np.nanmean(x[a:b]))
out = {"targets": dict(zip(PFT, TGT)), "target_sum": sum(TGT)}
for arm, ss in CH.items():
    NIN = tot(ss, "NINPUT"); NL = tot(ss, "NLOST"); DON = tot(ss, "DONLOST"); ORGN = tot(ss, "ORGN"); AV = tot(ss, "AVLN"); VN = tot(ss, "VEGNTOT")
    stp = cat(ss, "NUPTAKEST"); lbp = cat(ss, "NUPTAKELAB"); orp = cat(ss, "NUPTAKEORG")
    n = len(NIN); sh = lambda a: np.nan_to_num(a.reshape(n, -1)[:, :7])
    up_pft = sh(stp) + sh(lbp); org_pft = sh(orp)
    ST, LAB, ORG = np.nansum(stp.reshape(n, -1), axis=1), np.nansum(lbp.reshape(n, -1), axis=1), np.nansum(orp.reshape(n, -1), axis=1)
    NPP = ann(ss, "NPP"); GPP = ann(ss, "GPP")
    d = bag(ss); g = d.groupby("yr")[["gross_eff", "immob_eff", "net_raw", "net_post", "blackhole"]].sum().reindex(range(n)).fillna(0.0)
    nl = pd.concat([pd.read_csv(S / s / "output/nleach_split.csv").assign(yr=lambda x: x.index // 12 + 150 * i) for i, s in enumerate(ss)]) if False else None
    dd = lambda x: np.concatenate([[np.nan], np.diff(x)])
    DIN = NL - DON; UPMIN = ST + LAB - ORG
    UPMIN_impl = NIN + g.net_post.values - DIN - dd(AV)               # AVLN budget: dAVLN = net_post + NINPUT - mineral uptake - DIN loss
    resA = UPMIN - UPMIN_impl                                          # ORG treated as a subset of ST+LAB
    resA_alt = (ST + LAB) - UPMIN_impl                                 # ORG treated as extra to ST+LAB would not change this; this is the "no subset" case
    Lveg = ST + LAB - dd(VN)                                           # litter N returned by vegetation (uptake minus change in veg N)
    Lsoil = dd(ORGN) + g.net_post.values + ORG + DON                   # litter N returned seen from the soil ORGN budget
    clos = dd(ORGN) + dd(AV) + dd(VN) - (NIN - NL)
    # labile organic N (LON) of the NORG scheme, year-end, all layers (upper bound; thawed and monthly bound not applied)
    ON_l = cat(ss, "ORGN"); RW = np.nan_to_num(cat(ss, "SOMRAWC")); SA = np.nan_to_num(cat(ss, "SOMA")); SP = np.nan_to_num(cat(ss, "SOMPR")); SC = np.nan_to_num(cat(ss, "SOMCR"))
    f = RW + SA; t = f + SP + SC; w = np.where(t > 0, np.minimum(f / np.where(t > 0, t, 1), 1.0), 0.0); LON = np.nansum(np.where(ON_l > 0, ON_l, 0) * w, axis=1)
    r = {"ny": n, "log": logparse(ss)}
    for k, (a, b) in WIN.items():
        a1 = max(a, 1)  # differences start at year 2 of the chain
        gr = slice(1 if a == 0 else a, b)
        o = dict(NPP=win(NPP, a, b), GPP=win(GPP, a, b), ST=win(ST, a, b), LAB=win(LAB, a, b), ORG=win(ORG, a, b), STLAB=win(ST + LAB, a, b), UPMIN=win(UPMIN, a, b),
                 org_share=win(ORG, a, b) / win(ST + LAB, a, b), NINPUT=win(NIN, a, b), NLOST=win(NL, a, b), DON=win(DON, a, b), DIN=win(DIN, a, b),
                 gain=win(NIN - NL, a, b), dORGN=float(np.nanmean(dd(ORGN)[gr])), dAVLN=float(np.nanmean(dd(AV)[gr])), dVEGN=float(np.nanmean(dd(VN)[gr])),
                 VEGN=win(VN, a, b), ORGN=win(ORGN, a, b), AVLN=win(AV, a, b), LON=win(LON, a, b),
                 net_post=win(g.net_post.values, a, b), net_raw=win(g.net_raw.values, a, b), gross_eff=win(g.gross_eff.values, a, b), immob_eff=win(g.immob_eff.values, a, b),
                 blackhole=win(g.blackhole.values, a, b), UPMIN_implied=float(np.nanmean(UPMIN_impl[gr])), resA_mean=float(np.nanmean(resA[gr])), resA_rms=float(np.sqrt(np.nanmean(resA[gr] ** 2))), resA_maxabs=float(np.nanmax(np.abs(resA[gr]))),
                 Lveg=float(np.nanmean(Lveg[gr])), Lsoil=float(np.nanmean(Lsoil[gr])), Lres_mean=float(np.nanmean((Lsoil - Lveg)[gr])), Lres_maxabs=float(np.nanmax(np.abs((Lsoil - Lveg)[gr]))),
                 closure_res_mean=float(np.nanmean(clos[gr])), closure_res_maxabs=float(np.nanmax(np.abs(clos[gr]))),
                 up_pft={PFT[i]: float(np.nanmean(up_pft[a:b, i])) for i in range(7)}, org_pft={PFT[i]: float(np.nanmean(org_pft[a:b, i])) for i in range(7)})
        o["org_frac_of_LON_per_yr"] = o["ORG"] / o["LON"]; o["org_frac_of_ORGN_per_yr"] = o["ORG"] / o["ORGN"]
        gm = o["org_pft"]["Sedge"] + o["org_pft"]["Grass"]; gu = o["up_pft"]["Sedge"] + o["up_pft"]["Grass"]; o["graminoid_org_share"] = gm / gu
        o["vasc_org_share"] = sum(o["org_pft"][p] for p in PFT[:4]) / sum(o["up_pft"][p] for p in PFT[:4])
        o["Lveg_over_STLAB"] = o["Lveg"] / o["STLAB"]
        r[k] = o
    # slope of VEGNTOT and ORGN, per 100 yr (% of mean), y101-300
    for nm, x in (("VEGN", VN), ("ORGN", ORGN), ("STLAB", ST + LAB), ("ORG", ORG)):
        t = np.arange(100, 300); s = np.polyfit(t, x[100:300], 1)[0] * 100; r["slope_%s_pct_per100_y101-300" % nm] = float(100 * s / np.mean(x[100:300]))
    r["series"] = {"STLAB": (ST + LAB).tolist(), "ORG": ORG.tolist(), "UPMIN": UPMIN.tolist(), "UPMIN_impl": [None if not np.isfinite(v) else float(v) for v in UPMIN_impl]}
    out[arm] = r
    w = r["y201-300"]
    print("==", arm, "ny", n)
    print(" y201-300: ST %.3f LAB %.3f ORG %.3f ST+LAB %.3f mineral %.3f (implied %.3f, res mean %.1e rms %.1e max %.1e) org share %.3f gram %.3f" % (w["ST"], w["LAB"], w["ORG"], w["STLAB"], w["UPMIN"], w["UPMIN_implied"], w["resA_mean"], w["resA_rms"], w["resA_maxabs"], w["org_share"], w["graminoid_org_share"]))
    print("   Lveg %.3f Lsoil %.3f Lres %.1e | closure res %.1e max %.1e | dORGN %.3f dAVLN %.4f dVEGN %.4f | VEGN %.2f ORGN %.0f LON %.1f ORG/LON %.3f" % (w["Lveg"], w["Lsoil"], w["Lres_mean"], w["closure_res_mean"], w["closure_res_maxabs"], w["dORGN"], w["dAVLN"], w["dVEGN"], w["VEGN"], w["ORGN"], w["LON"], w["org_frac_of_LON_per_yr"]))
    print("   net_post %.3f raw %.3f gross %.3f immob %.3f blackhole %.1e | NIN %.3f NLOST %.3f DON %.4f DIN %.4f" % (w["net_post"], w["net_raw"], w["gross_eff"], w["immob_eff"], w["blackhole"], w["NINPUT"], w["NLOST"], w["DON"], w["DIN"]))
    print("   per PFT up (target):", {p: (round(w["up_pft"][p], 3), TGT[i]) for i, p in enumerate(PFT)}, "sum", round(sum(w["up_pft"].values()), 3), "vs", round(sum(TGT), 3))
    print("   per PFT org:", {p: round(w["org_pft"][p], 3) for p in PFT}, "slopes", {k: round(v, 2) for k, v in r.items() if k.startswith("slope")})
    print("   log:", r["log"]["norg_summary"][-1][:260] if r["log"]["norg_summary"] else None, "| nstarve:", (r["log"]["nstarve_summary"][-1][-120:] if r["log"]["nstarve_summary"] else None))
json.dump(out, open(sys.argv[1], "w"), default=float)
