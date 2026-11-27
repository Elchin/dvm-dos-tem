#!/usr/bin/env python3
"""Section 49 (read-only, 0 core-h): why sedge leaf C:N << demand C:N. Inputs: dataN2/an48.json (section 48 A/B
last-50-yr means), the B site parameter copy (cmt_calparbgc CMT06), each run's OWN new restart-sp.nc (labn, c, strn,
read-only), the Toolik climate input (read-only). Part-level budget at quasi-steady state: N out of a part per month =
ltrfalc/c2n_tissue (+ ltrfaln/nresorb split) = cfall*N; N into part ~ NPP_gross/c2neven (share of nrequire); C out =
cfall*C (litterfall) + winter maintenance respiration (rm>gpp branch: npp_i = gpp*cpart_i - rm_i < 0, C only, no N).
=> tissue C:N / c2neven ~ L / (L + W), L = litterfall C, W = winter-rm C. Monthly W reconstructed from the code
(getKr/getRm/getRaq10, 10%/month cap, GPP=0 when tair <= tmin) and the mean monthly tair of the first 30 climate
years: an emulation, not model output (no monthly outputs exist; no runs allowed)."""
import json, re
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home(); T = H / "tem-dev/hg_t2"; S2 = T / "sites2"
O = json.load(open(T / "dataN2/an48.json")); A, B = O["A"], O["B"]
def rows(f, cmt="CMT06"):
    L = Path(f).read_text().splitlines(); R = {}; inb = False
    for l in L:
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(rf"^//\s*{cmt}\b", l)); continue
        if inb and "//" in l and l.split("//")[0].strip():
            v, c = l.split("//", 1); k = c.split(":")[0].strip(); R[k] = [float(x) for x in v.split()]
    return R
P = rows(S2 / "N2_T_CNV_B/params/cmt_calparbgc.txt"); V = rows(S2 / "N2_T_CNV_B/params/cmt_bgcvegetation.txt")
cfl, cfr, nfl = P["cfall(0)"], P["cfall(2)"], P["nfall(0)"]; kra = P["kra"]; krbl, krbr = P["krb(0)"], P["krb(2)"]
a0, a1, a2, a3 = V["raq10a0"], V["raq10a1"], V["raq10a2"], V["raq10a3"]; tmin = V["tmin"]
cfg = json.load(open(S2 / "N2_T_CNV_B/config.js")); clim = cfg["IO"]["hist_climate_file"]
with nc.Dataset(clim) as f: ta = np.array(f.variables["tair"][:360, 0, 0], float)
tm = ta.reshape(30, 12).mean(0)
def raq10(t, i): q = a0[i] + a1[i] * t + a2[i] * t * t + a3[i] * t ** 3; return q ** (t / 10.0)
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; out = {"tair_month": tm.tolist(), "climate": clim, "pft": {}}
for i in range(7):
    out_i = {}
    for R, nm in ((A, "A"), (B, "B")):
        Cl, Nl = R["C"][0][i], R["N"][0][i]; Cr, Nr = R["C"][2][i], R["N"][2][i]
        krl = np.exp(kra[i] * Cl + krbl[i]); f = np.array([min(krl * raq10(t, i), 0.10) if t <= tmin[i] else 0.0 for t in tm])
        fall = np.array([min(krl * raq10(t, i), 0.10) for t in tm])   # upper bound: every month rm>gpp
        Wlo = 1 - np.prod(1 - f); Whi = 1 - np.prod(1 - fall); Lf = 1 - (1 - cfl[i]) ** 12
        dem = R["c2neven_end"][0][i]; cn = R["CN"][0][i]
        Nin_leaf = 12 * cfl[i] * Nl          # = N out at steady state
        gross_leaf = Nin_leaf * dem; net_leaf = R["NPP_part"][0][i]; litC = 12 * cfl[i] * Cl
        o = dict(C_leaf=Cl, N_leaf=Nl, CN_leaf=cn, demand_leaf=dem, ratio_obs=cn / dem if dem > 0 else None, cfall_leaf=cfl[i], kr_leaf=float(krl),
                 W_frac_lo=float(Wlo), W_frac_hi=float(Whi), L_frac=float(Lf), ratio_pred_lo=float(Lf / (Lf + Whi)), ratio_pred_hi=float(Lf / (Lf + Wlo)),
                 N_in_leaf_from_turnover=float(Nin_leaf), implied_gross_leaf_NPP=float(gross_leaf), net_leaf_NPP=net_leaf, litterfall_C_leaf=float(litC),
                 implied_winter_rm_C_leaf=float(gross_leaf - net_leaf), monthly_rm_frac=f.tolist(), monthly_rm_frac_ub=fall.tolist())
        if Cr > 0 and Nr > 0:
            krr = np.exp(kra[i] * Cr + krbr[i]); fr = np.array([min(krr * raq10(t, i), 0.10) if t <= tmin[i] else 0.0 for t in tm])
            o.update(C_root=Cr, N_root=Nr, CN_root=R["CN"][2][i], demand_root=R["c2neven_end"][2][i], ratio_root_obs=R["CN"][2][i] / R["c2neven_end"][2][i],
                     cfall_root=cfr[i], kr_root=float(krr), W_root_frac=float(1 - np.prod(1 - fr)), L_root_frac=float(1 - (1 - cfr[i]) ** 12),
                     N_in_root_from_turnover=float(12 * cfr[i] * Nr), net_root_NPP=R["NPP_part"][2][i], litterfall_C_root=float(12 * cfr[i] * Cr))
        out_i[nm] = o
    out["pft"][PFT[i]] = out_i
for nm, d in (("A", S2 / "N2_T_CNV_A"), ("B", S2 / "N2_T_CNV_B")):
    with nc.Dataset(d / "output/restart-sp.nc") as f:
        out[f"restart_{nm}"] = {k: np.array(f.variables[k][0, 0], float).tolist() for k in ("labn", "vegc", "strn") if k in f.variables}
    out[f"VEGNLAB_{nm}"] = None
out["params_upstream_note"] = "upstream/master & 29f26b5d parameters/: sedge cfall leaf 0.097, krb leaf -0.8, krb root -6.0; 842155d1: 0.779 / -9.74 / -3.70; 99cb5928 (Maglio 2026-05-10): 0.009281 / -0.665377 / -4.406624"
(T / "dataN2/an49.json").write_text(json.dumps(out) + "\n")
mo = "J F M A M J J A S O N D".split()
print("climate", clim); print("tair  ", " ".join(f"{t:6.1f}" for t in tm))
s = out["pft"]["Sedge"]["B"]; print("sedge leaf rm frac/month (GPP=0 months; kr=%.3f)" % s["kr_leaf"], " ".join(f"{x:6.3f}" for x in s["monthly_rm_frac"]))
print("upper bound (all months)                       ", " ".join(f"{x:6.3f}" for x in s["monthly_rm_frac_ub"]))
for p in PFT:
    for nm in "AB":
        o = out["pft"][p][nm]
        print(f"{p:7s} {nm} leafCN {o['CN_leaf']:7.1f} dem {o['demand_leaf']:6.1f} obs {o['ratio_obs'] or 0:5.2f} pred [{o['ratio_pred_lo']:.2f},{o['ratio_pred_hi']:.2f}] cfall {o['cfall_leaf']:.4f} kr {o['kr_leaf']:.3f} "
              f"L {o['L_frac']:.2f} W [{o['W_frac_lo']:.2f},{o['W_frac_hi']:.2f}] Nin {o['N_in_leaf_from_turnover']:.3f} gross {o['implied_gross_leaf_NPP']:.1f} net {o['net_leaf_NPP']:.1f} litC {o['litterfall_C_leaf']:.1f} Wimpl {o['implied_winter_rm_C_leaf']:.1f}"
              + (f" | root CN {o['CN_root']:.1f} dem {o['demand_root']:.1f} obs {o['ratio_root_obs']:.2f} cfall {o['cfall_root']:.4f} kr {o['kr_root']:.4f} W {o['W_root_frac']:.3f} L {o['L_root_frac']:.2f} Nin {o['N_in_root_from_turnover']:.3f} net {o['net_root_NPP']:.1f} litC {o['litterfall_C_root']:.1f}" if "CN_root" in o else ""))
print("labn A", [round(x, 4) for x in out["restart_A"].get("labn", [])[:7]]); print("labn B", [round(x, 4) for x in out["restart_B"].get("labn", [])[:7]])
