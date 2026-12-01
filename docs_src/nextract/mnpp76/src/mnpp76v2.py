#!/usr/bin/env python3
"""MOSSNPP (section 76) analysis. usage: mnpp76.py out.json. Reads sp40 outputs of N2_T_MNPP_{F1,IM,F1K}.
Per moss PFT (pft index 4 lichen, 5 feather moss, 6 Sphagnum; compartment 0 = leaf, the only one with C) annual means over the last 20 yr."""
import json, sys, numpy as np
from pathlib import Path
import netCDF4
S2 = Path.home() / "tem-dev/hg_t2/sites2"; PFT = {4: "lichen", 5: "feather", 6: "sphag"}
CF = {"F1": [0.202824, 0.039180, 0.085413], "IM": [0.202824, 0.039180, 0.085413], "F1K": [0.202824, 0.014167, 0.014167]}
def rd(site, var, kind="monthly"):
    d = netCDF4.Dataset(S2 / ("N2_T_MNPP_" + site) / "output" / f"{var}_{kind}_sp.nc"); v = d.variables[var]; a = np.ma.filled(v[:].astype(float), np.nan); return a
res = {}
for site in ("F1", "IM", "F1K"):
    vc = rd(site, "VEGC"); tot = np.nansum(vc, axis=(0, 1, 2)); yy, xx = np.unravel_index(np.nanargmax(tot), tot.shape)
    def g(var):
        a = rd(site, var)[:, :, :, yy, xx]  # time, comp, pft
        return a[:, 0, :].astype(float)       # leaf compartment
    V, GPP, IG, NPP, INN, RM, RG, LF = (g(k) for k in ("VEGC", "GPP", "INGPP", "NPP", "INNPP", "RM", "RG", "LFVC"))
    nm = V.shape[0]; ny = nm // 12
    r = {"pixel": [int(yy), int(xx)], "years": ny}
    def ann(a, p, y0, y1, mean=False):
        b = a[y0 * 12:y1 * 12, p].reshape(-1, 12); return b.mean(axis=1) if mean else b.sum(axis=1)
    for p, nmn in PFT.items():
        cf = CF[site][p - 4]
        out = {}
        for tag, (y0, y1) in {"y1_5": (0, 5), "y21_40": (20, 40), "y36_40": (35, 40)}.items():
            C = ann(V, p, y0, y1, True).mean(); gpp = ann(GPP, p, y0, y1).mean(); ing = ann(IG, p, y0, y1).mean(); npp = ann(NPP, p, y0, y1).mean()
            inn = ann(INN, p, y0, y1).mean(); rm = ann(RM, p, y0, y1).mean(); rg = ann(RG, p, y0, y1).mean(); lf = ann(LF, p, y0, y1).mean()
            lit_id = float(np.mean([(V[(y * 12):(y * 12 + 12), p] * cf).sum() for y in range(y0, y1)]))  # identity cfall(0) x monthly C
            capfrac = float(np.mean(RM[y0 * 12:y1 * 12, p] >= 0.0999 * V[y0 * 12:y1 * 12, p]))
            out[tag] = dict(C=C, GPP=gpp, INGPP=ing, NPP=npp, INNPP=inn, RM=rm, RG=rg, LFVC=lf, litter_cfallxC=lit_id,
                            C_over_NPP_yr=C / npp if npp > 0 else None, litter_rate_per_yr=lit_id / C if C > 0 else None,
                            cfall_monthly=cf, tau_implied_1_over_12cfall=1 / (12 * cf), rm_at_cap_frac=capfrac,
                            closure_GPP_RM_RG_NPP=gpp - rm - rg - npp)
        out["C_by_year"] = [float(x) for x in ann(V, p, 0, ny, True)]; out["NPP_by_year"] = [float(x) for x in ann(NPP, p, 0, ny)]
        out["dC_vs_NPP_minus_lit_y21_40"] = float(ann(V, p, 39, 40, True)[0] - ann(V, p, 20, 21, True)[0])
        r[nmn] = out
    # nitrogen uptake by PFT
    for k in ("NUPTAKEST", "NUPTAKELAB"):
        a = rd(site, k)
        r[k + "_y21_40"] = {PFT[p]: float(np.nanmean([np.nansum(a[y * 12:(y + 1) * 12, p, yy, xx]) if a.ndim == 4 else np.nan for y in range(20, 40)])) for p in PFT} if a.ndim == 4 else str(a.shape)
    # thermal layers
    for k in ("MOSSDZ", "SHLWDZ"):
        a = rd(site, k, "yearly"); r[k + "_y21_40_cm"] = float(np.nanmean(a[20:, yy, xx]) * 100)
    for k in ("LAYERDZ", "TCLAYER", "LAYERTYPE", "TLAYER"):
        a = rd(site, k, "yearly"); r[k + "_y21_40_L0to6"] = [float(x) for x in np.nanmean(a[20:, :7, yy, xx], axis=0)]
    res[site] = r
json.dump(res, open(sys.argv[1], "w"), indent=1)
for s, r in res.items():
    print("==", s, r["pixel"])
    for n in PFT.values():
        o = r[n]["y21_40"]; o1 = r[n]["y1_5"]
        print(f"{n:8s} C {o1['C']:.2f}->{o['C']:.2f}  GPP {o['GPP']:.2f} RM {o['RM']:.2f} RG {o['RG']:.2f} NPP {o['NPP']:.2f} closure {o['closure_GPP_RM_RG_NPP']:.1e}  LFVC {o['LFVC']:.2f} cfallxC {o['litter_cfallxC']:.2f}  C/NPP {o['C_over_NPP_yr']}  litter rate/yr {o['litter_rate_per_yr']}  1/(12cf) {o['tau_implied_1_over_12cfall']:.2f}  RM@cap {o['rm_at_cap_frac']:.2f}")
    print({k: v for k, v in r.items() if k.startswith(("NUPTAKE", "MOSSDZ", "SHLWDZ"))})
