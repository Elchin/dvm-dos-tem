#!/usr/bin/env python3
"""S115 step 1 (no-run): attribution of the L4-L6 SOC change (C45/C46/RI vs REF300) over y201-300 (REF300 ext yrs 1-100; arm extensions yrs 51-150).
Per year: S46 = sum of SOMRAWC/SOMA/SOMPR/SOMCR layers 4-6; Rh46 = bageq_layer.csv rh summed over il 4-6 (12 months); root litter into each layer = sum_p cfall_root[p] * VEGC_root[p] (monthly)
distributed with the model's own rule (Cohort::getSoilFineRootFrac_Monthly + rtlfalfrac: cumulative PFT root fractions over 10 x 0.1 m root layers, layer top = z - mossthick,
weights = per-PFT root litter, normalised over all non-moss layers). Transfer/other T46 = dS46/dt + Rh46 - Iroot46 (residual: d2m deep->mineral transfer + layer restructuring).
Attribution (first order, around REF): dS ~ dI/k_ref + dT/k_ref - S_ref*dk/k_ref (+ residual non-steady term); k = Rh46/S46. (iv) split of root NPP: dln NPP_root = dln NPP_total + dln(root allocation share)."""
import re, json, numpy as np, pandas as pd, netCDF4 as nc
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"; OUT = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs115/an115a.json"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
P = {}; cur = None
for l in open(D + "N2_T_R89_C_K/params/cmt_calparbgc.txt"):
    mm = re.match(r"//\s*CMT(\d+)", l)
    if mm: cur = int(mm.group(1)); continue
    k = re.search(r"//cfall\((\d)\)", l)
    if cur == 6 and k: P[int(k.group(1))] = np.array(l.split("//")[0].split(), float)
cfr = P[2]
def cumF(z, cum):   # cumulative root fraction at depth z (m below moss), model's piecewise-linear rule over 10 x 0.1 m
    z = min(max(z, 0.0), 0.99999); i = int(z / 0.1); lo = cum[i - 1] if i > 0 else 0.0; return lo + (cum[i] - lo) * (z - 0.1 * i) / 0.1
def arm(site, y0, y1):
    rf = m(nc.Dataset(D + site + "/output/restart-eq.nc")["rootfrac"][0, 0])   # (rootlayer, pft)
    cum = np.cumsum(rf, axis=0)
    dz = m(nc.Dataset(D + site + "/output/LAYERDZ_yearly_eq.nc")["LAYERDZ"][:])[:, :, 0, 0]; ty = m(nc.Dataset(D + site + "/output/LAYERTYPE_yearly_eq.nc")["LAYERTYPE"][:])[:, :, 0, 0]
    S = sum(m(nc.Dataset(D + site + "/output/%s_yearly_eq.nc" % v)[v][:])[:, :, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    vr = m(nc.Dataset(D + site + "/output/VEGC_monthly_eq.nc")["VEGC"][:])[:, 2, :, 0, 0]   # (month, pft) root C
    npp = m(nc.Dataset(D + site + "/output/NPP_monthly_eq.nc")["NPP"][:])[:, :, :, 0, 0]   # (month, comp, pft)
    b = pd.read_csv(D + site + "/output/bageq_layer.csv"); b = b[b.stage == "eq"]
    rh46 = b[b.il.isin([4, 5, 6])].groupby("yr").rh.sum(); rhall = b.groupby("yr").rh.sum()
    rhsom = m(nc.Dataset(D + site + "/output/RHSOM_monthly_eq.nc")["RHSOM"][:]); rhsom = rhsom.reshape(rhsom.shape[0], -1).sum(1).reshape(-1, 12).sum(1)
    yrs = range(y0, y1); I46 = []; Iall = []; sh46 = []
    for y in yrs:
        lit = (cfr[None, :7] * vr[y * 12:(y + 1) * 12, :7]).sum(0)   # yearly root litter C per PFT
        moss = dz[y][ty[y] == 0].sum(); z = np.concatenate([[0], np.cumsum(dz[y])])[:-1]
        W = np.zeros(len(dz[y]))
        for il in range(len(dz[y])):
            if ty[y, il] > 0 and dz[y, il] > 0:
                top, bot = z[il] - moss, z[il] + dz[y, il] - moss
                W[il] = sum(max(0.0, cumF(bot, cum[:, p]) - cumF(top, cum[:, p])) * lit[p] for p in range(7))
        fr = W / W.sum() if W.sum() > 0 else W; I46.append(lit.sum() * fr[4:7].sum()); Iall.append(lit.sum()); sh46.append(fr[4:7].sum())
    n = y1 - y0; s46 = S[:, 4:7].sum(1)
    o = dict(site=site, window=[y0 + 1, y1], S46_mean=float(s46[y0:y1].mean()), S46_end=float(s46[y1 - 1]), dS46_per_yr=float((s46[y1 - 1] - (s46[y0 - 1] if y0 > 0 else s46[0])) / (n if y0 > 0 else n - 1)),
             Rh46=float(np.mean([rh46.get(y, np.nan) for y in yrs])), Rh_all_bageq=float(np.mean([rhall.get(y, np.nan) for y in yrs])), RHSOM=float(rhsom[y0:y1].mean()),
             Iroot46=float(np.mean(I46)), Iroot_all=float(np.mean(Iall)), share46=float(np.mean(sh46)), rootC_sedge_grass=float(vr[y0 * 12:y1 * 12, 1:3].sum(1).mean()),
             NPP=float(npp[y0 * 12:y1 * 12].sum() / n), NPP_root=float(npp[y0 * 12:y1 * 12, 2].sum() / n), NPP_root_sg=float(npp[y0 * 12:y1 * 12, 2, 1:3].sum() / n),
             dz46=[float(x) for x in dz[y1 - 1, 4:7]], type46=[int(x) for x in ty[y1 - 1, 4:7]])
    o["k46"] = o["Rh46"] / o["S46_mean"]; o["T46"] = o["dS46_per_yr"] + o["Rh46"] - o["Iroot46"]; o["root_alloc_share"] = o["NPP_root"] / o["NPP"]
    return o
A = {"REF": ("N2_T_R112_X_REF300", 0, 100), "RI": ("N2_T_R113_E_RIcx", 50, 150), "C45": ("N2_T_R113_E_C45x", 50, 150), "C46": ("N2_T_R114_E_C46x", 50, 150)}
o = {k: arm(*v) for k, v in A.items()}; r = o["REF"]
for k in ("RI", "C45", "C46"):
    a = o[k]; kr = r["k46"]; dS = a["S46_mean"] - r["S46_mean"]
    t_i = (a["Iroot46"] - r["Iroot46"]) / kr; t_iii = (a["T46"] - r["T46"]) / kr; t_ii = -r["S46_mean"] * (a["k46"] - kr) / kr
    t_ns = -((a["dS46_per_yr"] - r["dS46_per_yr"]) / kr)   # non-steady correction (storage change rate)
    resid = dS - (t_i + t_ii + t_iii + t_ns)
    dlnR = np.log(a["NPP_root"] / r["NPP_root"]); dlnN = np.log(a["NPP"] / r["NPP"]); dlnA = np.log(a["root_alloc_share"] / r["root_alloc_share"])
    a["attr"] = dict(dS46_mean=dS, dS46_mean_pct=dS / r["S46_mean"] * 100, i_root_litter=t_i, ii_decomp_rate=t_ii, iii_transfer=t_iii, nonsteady=t_ns, second_order_resid=resid,
                     iv_rootNPP_dln=float(dlnR), iv_from_totalNPP_dln=float(dlnN), iv_from_alloc_dln=float(dlnA))
json.dump(o, open(OUT, "w"), indent=1, default=float)
for k, a in o.items():
    print("%-4s S46 %.0f (end %.0f) dS/yr %+.2f Rh46 %.2f (bageq all %.1f RHSOM %.1f) k46 %.5f Iroot46 %.2f / all %.1f share %.3f T46 %+.2f rootC_sg %.0f NPP %.1f NPProot %.1f (sg %.1f) alloc %.3f dz46 %s type %s"
          % (k, a["S46_mean"], a["S46_end"], a["dS46_per_yr"], a["Rh46"], a["Rh_all_bageq"], a["RHSOM"], a["k46"], a["Iroot46"], a["Iroot_all"], a["share46"], a["T46"], a["rootC_sedge_grass"], a["NPP"], a["NPP_root"], a["NPP_root_sg"], a["root_alloc_share"], a["dz46"], a["type46"]))
    if "attr" in a: print("     attr", {x: round(y, 3) for x, y in a["attr"].items()})
