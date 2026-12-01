#!/usr/bin/env python3
"""Section 63 NBUDGET (read-only, 0 core-h): N budget accounting of the section 62 F1 / F0 sp200 outputs (years 150-199; eq 900-999 as a second window).
Reads existing yearly/monthly outputs only.  Every term is tagged [OUT] read from an output variable, [CFG] config/parameter (code-traced), [DER] derived by budget algebra.
Code trace (src/):  NINPUT = m_a2soi.avlninput = bnf_soil_month (Soil_Bgc.cpp:1805; scheme 3 CONST + bnf_asym; no deposition pathway exists);  NLOST = avlnlost (+ DON only if n_don_leach 1, off) (Runner.cpp:4813),
avlnlost = dzAVLN/totdzliq*fnloss*qdrain + AVLN0/liq0*fnloss*qover (Soil_Bgc.cpp:2446-2455, n_leach_fix 1), CMT06 fnloss = 0.01; AVLN update  avln += ninput + netnmin - ndrain - rtnextract (Soil_Bgc.cpp:2866+);
ORGN update  orgn += ltrfln - netnmin + transfers - rtnextract_org (Soil_Bgc.cpp:2808);  veg  dstrn+dlabn = snuptake + lnuptake - ltrfaln (Vegetation_Bgc.cpp deltastate; nresorb/nmobil internal);
total uptake from soil = NUPTAKEST + NUPTAKELAB = inorganic (AVLN) + NUPTAKEORG (ORGN) (Vegetation_Bgc.cpp ~736, 1057-1070).  -> dataN2/an63.json"""
import json, numpy as np, netCDF4 as nc, os, re
T = os.path.expanduser("~/tem-dev/hg_t2/"); S2 = T + "sites2/"
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; P7 = slice(0, 7)
def rd(site, v, res="yearly", stage="sp"):
    with nc.Dataset(S2 + f"{site}/output/{v}_{res}_{stage}.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)
    a = a.reshape(a.shape[0], -1, a.shape[-2], a.shape[-1])[:, :, 0, 0]; return np.where((np.abs(a) > 1e20) | (a <= -9990.0), np.nan, a)
def byp(a, n):  # reshape (n, k) to (n, comp, pft) when 3 compartments x 10 PFT else (n, pft)
    return a.reshape(n, -1, 10) if a.shape[1] in (30,) else a.reshape(n, 10)
def budget(site, stage, YA, YB, NY):
    g = lambda v, res="yearly": rd(site, v, res, stage)[:NY]
    c = lambda v: np.nansum(g(v), 1)
    NIN, NLO = c("NINPUT"), c("NLOST"); ORGN, AVLN = c("ORGN"), c("AVLN"); DEADN, DWDN = np.nan_to_num(c("DEADN")), np.nan_to_num(c("DWDN"))
    _u = np.nan_to_num(g("NUPTAKEST")); UST = _u.reshape(NY, -1, 10).sum(1); ULAB = np.nan_to_num(g("NUPTAKELAB")); UORG = np.nan_to_num(g("NUPTAKEORG"))
    VN = np.nan_to_num(g("VEGNTOT")); VNp = None; NRS = None
    if stage == "sp":   # per-PFT STRUCTURAL N only: VEGNLAB and VEGNTOT are column totals
        VNp = np.nan_to_num(g("VEGNSTR")).reshape(NY, -1, 10).sum(1); NRS = np.nan_to_num(g("NRESORB")).reshape(NY, -1, 10).sum(1)
    if stage == "sp": NET = np.nansum(rd(site, "NETNMIN", "monthly", stage)[:NY * 12].reshape(NY, 12, -1), (1, 2)); NETL = np.nansum(rd(site, "NETNMIN", "monthly", stage)[:NY * 12].reshape(NY, 12, -1), 1)
    else: NETL = np.nan_to_num(g("NETNMIN")); NET = NETL.sum(1)
    Utot_p = UST + ULAB; Utot = Utot_p[:, P7].sum(1); Uorg = UORG[:, P7].sum(1); Uinorg = Utot - Uorg
    VEG = VN.sum(1)
    d = lambda s: np.diff(s, prepend=np.nan)            # d[y] = s[y] - s[y-1]  (state = value written for year y)
    W = slice(YA, YB); m = lambda s: float(np.nanmean(np.asarray(s)[W])); sl = lambda s: float(np.polyfit(np.arange(YA, YB), np.asarray(s)[W], 1)[0])
    STORE = VEG + ORGN + AVLN + DEADN + DWDN
    r = {}
    r["inputs"] = dict(NINPUT=m(NIN), NINPUT_first_year=float(NIN[0]), NINPUT_mean_all_years=float(np.nanmean(NIN)))
    r["losses"] = dict(NLOST=m(NLO))
    r["uptake"] = dict(total=m(Utot), organic=m(Uorg), inorganic=m(Uinorg), org_share_all=m(Uorg) / m(Utot), vascular_total=float(np.nanmean(Utot_p[W, 0:4].sum(1))), vascular_org=float(np.nanmean(UORG[W, 0:4].sum(1))),
                       nonvasc_total=float(np.nanmean(Utot_p[W, 4:7].sum(1))), nonvasc_org=float(np.nanmean(UORG[W, 4:7].sum(1))), UST=float(np.nanmean(UST[W, P7].sum(1))), ULAB=float(np.nanmean(ULAB[W, P7].sum(1))),
                       pft_total=[float(np.nanmean(Utot_p[W, i])) for i in range(7)], pft_org=[float(np.nanmean(UORG[W, i])) for i in range(7)], pft_inorg=[float(np.nanmean(Utot_p[W, i] - UORG[W, i])) for i in range(7)])
    u = r["uptake"]; u["org_share_vascular"] = u["vascular_org"] / u["vascular_total"]; u["org_share_sedge_grass"] = (u["pft_org"][1] + u["pft_org"][2]) / (u["pft_total"][1] + u["pft_total"][2]); u["org_share_pft"] = [a / b if b > 0 else None for a, b in zip(u["pft_org"], u["pft_total"])]
    u["inorg_share_all"] = 1 - u["org_share_all"]; u["calib_inorg_2p1_x_3p5pct"] = 2.1 * 0.035
    r["netmin"] = dict(net_annual=m(NET), net_layer_annual=np.nanmean(NETL[W], 0)[:8].tolist())
    # litterfall N (not an output): veg side and soil side
    dVEG, dORGN, dAVLN, dST = d(VEG), d(ORGN), d(AVLN), d(STORE)
    Lveg = Utot - dVEG; Lsoil = dORGN + NET + Uorg
    r["stores"] = dict(VEGN=m(VEG), ORGN=m(ORGN), AVLN=m(AVLN), DEADN=m(DEADN), DWDN=m(DWDN), STORE=m(STORE), dVEGN_dt=sl(VEG), dORGN_dt=sl(ORGN), dAVLN_dt=sl(AVLN), dSTORE_dt=sl(STORE),
                       dVEGN_dt_diff=m(dVEG), dORGN_dt_diff=m(dORGN), dAVLN_dt_diff=m(dAVLN))
    r["litterfall_N"] = dict(from_veg_side=m(Lveg), from_soil_side=m(Lsoil), diff=m(Lsoil - Lveg), maxabs_yearly_diff=float(np.nanmax(np.abs((Lsoil - Lveg)[YA:YB]))))
    # per-PFT veg-side litterfall N (uptake - dVEGN_pft); VEGNTOT per PFT
    if VNp is not None:
        dVp = np.diff(VNp, axis=0, prepend=np.nan); Lp = Utot_p[:, P7] - dVp[:, P7]
        r["litterfall_N"]["pft_veg_side"] = [float(np.nanmean(Lp[W, i])) for i in range(7)]; r["litterfall_N"]["pft_note"] = "per PFT: uptake - d(structural N)/dt; the labile pool (column only) change is ignored, <0.01 g N yr-1"; r["litterfall_N"]["VEGN_pft"] = [float(np.nanmean(VNp[W, i])) for i in range(7)]
        r["litterfall_N"]["turnover_yr_pft"] = [r["litterfall_N"]["VEGN_pft"][i] / r["litterfall_N"]["pft_veg_side"][i] if r["litterfall_N"]["pft_veg_side"][i] > 1e-9 else None for i in range(7)]
    if VNp is not None:
        r["stores"]["VEGN_structural"] = float(np.nanmean(VNp[W, P7].sum(1))); r["stores"]["VEGNTOT_minus_STR_minus_LAB_maxabs"] = float(np.nanmax(np.abs(VN.sum(1)[W] - VNp[W, P7].sum(1) - np.nan_to_num(g("VEGNLAB")).sum(1)[W]))); r["litterfall_N"]["resorbed_N_NRESORB"] = float(np.nanmean(NRS[W, P7].sum(1)))
        r["litterfall_N"]["resorb_frac_of_gross_litter"] = r["litterfall_N"]["resorbed_N_NRESORB"] / (r["litterfall_N"]["resorbed_N_NRESORB"] + m(Lveg)); r["litterfall_N"]["VEGNLAB"] = float(np.nanmean(np.nan_to_num(g("VEGNLAB"))[W, P7].sum(1)))
    # closures (yearly, within the window)
    resA = dAVLN - (NIN + NET - Uinorg - NLO)                       # inorganic pool
    resO = dORGN - (Lveg - NET - Uorg)                               # organic pool with veg-side litterfall
    resV = dVEG - (Utot - Lveg)                                      # trivial by construction (Lveg derived); kept = 0
    resT = dST - (NIN - NLO)                                         # whole-system store
    q = lambda s: dict(mean=float(np.nanmean(np.asarray(s)[W])), maxabs=float(np.nanmax(np.abs(np.asarray(s)[W]))), rms=float(np.sqrt(np.nanmean(np.asarray(s)[W] ** 2))))
    r["closure"] = dict(AVLN=q(resA), ORGN_with_veg_litter=q(resO), TOTAL_store=q(resT), AVLN_rel_to_NINPUT=float(np.nanmean(np.abs(resA[W])) / m(NIN)), TOTAL_rel_to_NINPUT=float(np.nanmean(np.abs(resT[W])) / m(NIN)),
                        budget_rhs_mean=dict(AVLN_in=m(NIN + NET), AVLN_out=m(Uinorg + NLO), ORGN_in=m(Lveg), ORGN_out=m(NET + Uorg), TOTAL_in_minus_out=m(NIN - NLO)))
    r["fractions"] = dict(NLOST_over_NINPUT=m(NLO) / m(NIN), AVLN_leached_frac_of_inflow=m(NLO) / m(NIN + NET), Uinorg_frac_of_AVLN_inflow=m(Uinorg) / m(NIN + NET), net_frac_of_AVLN_inflow=m(NET) / m(NIN + NET),
                          org_uptake_over_netmin=m(Uorg) / m(NET), Lveg_over_Utot=m(Lveg) / m(Utot), leach_rate_per_yr=m(NLO) / m(AVLN), AVLN_residence_yr=m(AVLN) / m(NIN + NET))
    r["series"] = dict(NIN=NIN.tolist(), NLO=NLO.tolist(), Utot=Utot.tolist(), Uorg=Uorg.tolist(), NET=NET.tolist(), AVLN=AVLN.tolist(), ORGN=ORGN.tolist(), VEG=VEG.tolist(), Lveg=Lveg.tolist(), Lsoil=Lsoil.tolist(), resA=resA.tolist(), resT=resT.tolist())
    return r
R = {}
for arm, site in (("F1", "N2_T_RBLD_S1"), ("F0", "N2_T_RBLD_S0")):
    R[arm] = dict(sp=budget(site, "sp", 150, 200, 200))
for arm, site in (("F1", "N2_T_RBLD_F1"), ("F0", "N2_T_RBLD_F0")):
    R[arm]["eq"] = budget(site, "eq", 900, 1000, 1000)
    for k in ("series",): R[arm]["eq"][k] = {kk: vv[::10] for kk, vv in R[arm]["eq"][k].items()}   # thin for size
# configuration trace (CFG): read from the site config + parameter file
cfg = json.load(open(S2 + "N2_T_RBLD_S1/config.js")); ms = cfg["model_settings"]
R["cfg"] = {k: ms.get(k) for k in ("bnf_scheme", "bnf_const", "bnf_asym", "bnf_to_plant", "bnf_avln_cap", "n_leach_fix", "n_leach_curn_fix", "n_don_leach", "n_extract_limiter", "n_org_uptake", "fire", "n_nonvasc_extract", "n_rootless_fix", "n_uptake_shared_cap", "layer_n_remap_fix")}
txt = open(S2 + "N2_T_RBLD_S1/params/cmt_bgcsoil.txt").read().splitlines(); R["cfg"]["fnloss_CMT06"] = float(txt[143].split()[0]); R["cfg"]["nmincnsoil_CMT06"] = float(txt[141].split()[0]); R["cfg"]["fnloss_line_comment"] = txt[143].strip()
R["cfg"]["calib_targets_nup_pft"] = json.load(open(T + "dataN2/an46.json"))["targets"]["nup"]
# offline first-order what-if (OFFLINE, not a run): AVLN balance with NINPUT scaled, leaching rate k = NLOST/AVLN and Uinorg, net min fixed at the F1 values
f1 = R["F1"]["sp"]; k = f1["fractions"]["leach_rate_per_yr"]; ui = f1["uptake"]["inorganic"]; nm = f1["netmin"]["net_annual"]
R["whatif"] = {str(nin): dict(NINPUT=nin, AVLN_star=max(0.0, (nin + nm - ui) / k), NLOST_star=max(0.0, (nin + nm - ui)), note="Uinorg and net min held, leaching linear in AVLN, no feedback on uptake") for nin in (0.15, 0.3, 0.6)}
json.dump(R, open(T + "dataN2/an63.json", "w"), indent=1, default=float)
P = lambda x, n=3: "-" if x is None else f"{x:.{n}f}"
for w in ("sp", "eq"):
    for a in ("F1", "F0"):
        r = R[a][w]; print(f"== {a} {w}: NIN {P(r['inputs']['NINPUT'])} (first yr {P(r['inputs']['NINPUT_first_year'])}, all-yr mean {P(r['inputs']['NINPUT_mean_all_years'])}) NLOST {P(r['losses']['NLOST'])} Utot {P(r['uptake']['total'])} org {P(r['uptake']['organic'])} inorg {P(r['uptake']['inorganic'])} share all {P(r['uptake']['org_share_all'])} vasc {P(r['uptake']['org_share_vascular'])} sedge+grass {P(r['uptake']['org_share_sedge_grass'])}")
        print("   vasc tot/org %s %s nonvasc tot %s | UST %s ULAB %s | net %s | Lveg %s Lsoil %s diff %s | stores dVEG %s dORGN %s dAVLN %s dSTORE %s" % (P(r['uptake']['vascular_total']), P(r['uptake']['vascular_org']), P(r['uptake']['nonvasc_total']), P(r['uptake']['UST']), P(r['uptake']['ULAB']), P(r['netmin']['net_annual']), P(r['litterfall_N']['from_veg_side']), P(r['litterfall_N']['from_soil_side']), P(r['litterfall_N']['diff'], 5), P(r['stores']['dVEGN_dt'], 4), P(r['stores']['dORGN_dt'], 4), P(r['stores']['dAVLN_dt'], 4), P(r['stores']['dSTORE_dt'], 4)))
        c = r["closure"]; print("   closure AVLN mean %.5f max %.5f | ORGN mean %.5f max %.5f | TOTAL mean %.6f max %.6f | AVLN in %.4f out %.4f | pft U inorg %s | pft L %s" % (c["AVLN"]["mean"], c["AVLN"]["maxabs"], c["ORGN_with_veg_litter"]["mean"], c["ORGN_with_veg_litter"]["maxabs"], c["TOTAL_store"]["mean"], c["TOTAL_store"]["maxabs"], c["budget_rhs_mean"]["AVLN_in"], c["budget_rhs_mean"]["AVLN_out"], [round(x, 3) for x in r["uptake"]["pft_inorg"]], [round(x, 3) for x in r["litterfall_N"].get("pft_veg_side", [])]))
        print("   fractions", {k: round(v, 3) for k, v in r["fractions"].items()}, "net layers", [round(x, 3) for x in r["netmin"]["net_layer_annual"][:6]])
print(R["cfg"]); print(R["whatif"])
