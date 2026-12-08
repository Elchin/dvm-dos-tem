#!/usr/bin/env python3
"""S115 attribution (diag reruns with yearly RHSOM by layer; model state identical to R113 RIc/C45): exact cumulative L4-L6 C budget y1-150 from the CK restart:
S46(150) - S46(0) = sum Iroot46 - sum Rh46 + sum D46, with Iroot46 from the model's root-litter rule (as an115a) and D46 = residual (= d2m deep->mineral delivery; mineral layers have no other C exchange).
Rh split: rate effect = sum Rh_arm * (1 - 1/f), f = (litter C:N into L4-6 arm / REF)^-0.784 (getKdyrly, applied to all 4 pools of each receiving layer), 12-month queue at y150; rest = pool-size/climate effect.
(iv): root NPP change split into total NPP and root-allocation share."""
import json, re, numpy as np, netCDF4 as nc, sys
sys.argv = ["x"]; exec(open("/home/ejafarov/tem-dev/hg_t2/src/init/an115a.py").read().split("A = {")[0])
OUT = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs115/an115b.json"
def budget(site, n=150):
    rf = m(nc.Dataset(D + site + "/output/restart-eq.nc")["rootfrac"][0, 0]); cum = np.cumsum(rf, axis=0)
    dz = m(nc.Dataset(D + site + "/output/LAYERDZ_yearly_eq.nc")["LAYERDZ"][:])[:, :, 0, 0]; ty = m(nc.Dataset(D + site + "/output/LAYERTYPE_yearly_eq.nc")["LAYERTYPE"][:])[:, :, 0, 0]
    S = sum(m(nc.Dataset(D + site + "/output/%s_yearly_eq.nc" % v)[v][:])[:, :, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    rh = m(nc.Dataset(D + site + "/output/RHSOM_yearly_eq.nc")["RHSOM"][:])[:, :, 0, 0]
    vr = m(nc.Dataset(D + site + "/output/VEGC_monthly_eq.nc")["VEGC"][:])[:, 2, :, 0, 0]; npp = m(nc.Dataset(D + site + "/output/NPP_monthly_eq.nc")["NPP"][:])[:, :, :, 0, 0]
    S0 = sum(m(nc.Dataset(D + "N2_T_R89_C_K/output/restart-eq.nc")[v][0, 0]) for v in ("rawc", "soma", "sompr", "somcr"))[4:7].sum()
    I = []
    for y in range(n):
        lit = (cfr[None, :7] * vr[y * 12:(y + 1) * 12, :7]).sum(0); moss = dz[y][ty[y] == 0].sum(); z = np.concatenate([[0], np.cumsum(dz[y])])[:-1]; W = np.zeros(len(dz[y]))
        for il in range(len(dz[y])):
            if ty[y, il] > 0 and dz[y, il] > 0:
                top, bot = z[il] - moss, z[il] + dz[y, il] - moss; W[il] = sum(max(0.0, cumF(bot, cum[:, p]) - cumF(top, cum[:, p])) * lit[p] for p in range(7))
        I.append(lit.sum() * W[4:7].sum() / W.sum())
    lcn = m(nc.Dataset(D + site + "/output/restart-eq.nc")["prvltrfcnA"][0, 0]); lcn46 = float(lcn[:, 4:7].mean())
    o = dict(S46_0=float(S0), S46_150=float(S[n - 1, 4:7].sum()), sumI=float(np.sum(I)), sumRh=float(rh[:n, 4:7].sum()), Rh_all_mean=float(rh[:n].sum(1).mean()), litterCN46=lcn46,
             NPP=float(npp[:n * 12].sum() / n), NPP_root=float(npp[:n * 12, 2].sum() / n))
    o["dS"] = o["S46_150"] - o["S46_0"]; o["sumD"] = o["dS"] - o["sumI"] + o["sumRh"]; return o
B = {"REF": budget("N2_T_R115_D_REFd"), "RI": budget("N2_T_R115_D_RId"), "C45": budget("N2_T_R115_D_C45d")}
def attr(a, r):
    f = (a["litterCN46"] / r["litterCN46"]) ** -0.784; rate = a["sumRh"] * (1 - 1 / f)
    return dict(dS=a["dS"] - r["dS"], dS_pct_of_ref_S150=(a["S46_150"] / r["S46_150"] - 1) * 100, i_root_litter=a["sumI"] - r["sumI"], ii_rh_total=-(a["sumRh"] - r["sumRh"]), ii_rate_litterCN=-rate, ii_poolsize_other=-(a["sumRh"] - r["sumRh"]) + rate,
                iii_d2m=a["sumD"] - r["sumD"], kd_factor=f, iv_rootNPP_pct=(a["NPP_root"] / r["NPP_root"] - 1) * 100, iv_totalNPP_pct=(a["NPP"] / r["NPP"] - 1) * 100,
                iv_alloc_pct=((a["NPP_root"] / a["NPP"]) / (r["NPP_root"] / r["NPP"]) - 1) * 100)
o = dict(budget=B, RI_vs_REF=attr(B["RI"], B["REF"]), C45_vs_REF=attr(B["C45"], B["REF"]), C45_vs_RI=attr(B["C45"], B["RI"]))
json.dump(o, open(OUT, "w"), indent=1, default=float)
for k, v in B.items(): print(k, {a: round(b, 2) for a, b in v.items()})
for k in ("RI_vs_REF", "C45_vs_REF", "C45_vs_RI"): print(k, {a: round(b, 3) for a, b in o[k].items()})
