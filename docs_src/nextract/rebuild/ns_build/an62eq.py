#!/usr/bin/env python3
"""Section 62 REBUILD: eq convergence (last 300 eq years, 100-yr blocks) of the two builds F1 (layer_n_remap_fix 1) and F0 (legacy) with the section 61 gates.
Inputs: N2_T_RBLD_F{1,0}/output/*_yearly_eq.nc (read-only).  -> dataN2/an62eq.json"""
import json, numpy as np, netCDF4 as nc, os, re
T = os.path.expanduser("~/tem-dev/hg_t2/"); S2 = T + "sites2/"; NE = 1000; W0 = NE - 300
def eq(arm, v):
    with nc.Dataset(S2 + f"N2_T_RBLD_{arm}/output/{v}_yearly_eq.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)
    a = a.reshape(a.shape[0], -1, a.shape[-2], a.shape[-1])[:, :, 0, 0]; a = np.where((np.abs(a) > 1e20) | (a <= -9990.0), np.nan, a); return a
col = lambda a: np.nansum(a, 1)
sl = lambda s, a=W0, b=NE: float(np.polyfit(np.arange(a, b), np.asarray(s)[a:b], 1)[0])
pct = lambda s, a=W0, b=NE: 100 * sl(s, a, b) / float(np.nanmean(np.asarray(s)[a:b]))
blk = lambda s: [float(np.nanmean(np.asarray(s)[a:a + 100])) for a in range(W0, NE, 100)]
G = {"ORGN": 0.012, "SOCpool": 0.03, "CN13": 0.03, "CN4": 0.06, "spread": 1.3}
R = {}
for arm in ("F1", "F0"):
    r = {}; g = lambda v: eq(arm, v)
    ORGNl = np.nan_to_num(g("ORGN")); ORGN = ORGNl.sum(1); AV = np.nan_to_num(g("AVLN")).sum(1); NET = np.nan_to_num(g("NETNMIN")).sum(1)
    NIN, NLO, GPP, NPP, VEGC = (col(np.nan_to_num(g(v))) for v in ("NINPUT", "NLOST", "GPP", "NPP", "VEGC")); SH, DE, MI = (col(g(v)) for v in ("SHLWC", "DEEPC", "MINEC"))
    RH = col(g("RHSOM")); VN = col(np.nan_to_num(g("VEGNTOT"))); DN = col(np.nan_to_num(g("DEADN"))); DW = col(np.nan_to_num(g("DWDN")))
    Cl = sum(np.nan_to_num(g(v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); SOC = Cl.sum(1)
    CN = np.where(ORGNl > 0, Cl / np.maximum(ORGNl, 1e-12), np.nan)
    r["ORGN"] = dict(blocks=blk(ORGN), slope_pct_yr=pct(ORGN), slope_gN_yr=sl(ORGN), NINPUT_minus_NLOST=float(np.mean((NIN - NLO)[W0:NE])), mean_last100=float(ORGN[-100:].mean()))
    r["ORGN"]["resid_gN_yr"] = r["ORGN"]["slope_gN_yr"] - r["ORGN"]["NINPUT_minus_NLOST"]
    r["SOC"] = dict(blocks=blk(SOC), slope_pct_yr=pct(SOC), mean_last100=float(SOC[-100:].mean()))
    for k, s in (("SHLWC", SH), ("DEEPC", DE), ("MINEC", MI)): r[k] = dict(blocks=blk(s), slope_pct_yr=pct(s), mean_last100=float(s[-100:].mean()))
    r["layerCN"] = {}
    for i in range(1, 6):
        s = CN[:, i]; r["layerCN"][str(i)] = dict(blocks=blk(s), slope_pct_yr=pct(s), mean_last100=float(np.nanmean(s[-100:])), C_last100=float(Cl[-100:, i].mean()), N_last100=float(ORGNl[-100:, i].mean()), y0=float(s[0]) if np.isfinite(s[0]) else None, y100=float(s[100]), y300=float(s[300]), y700=float(s[700]))
    cn13 = [r["layerCN"][str(i)]["mean_last100"] for i in (1, 2, 3)]; r["fibric_spread"] = max(cn13) / min(cn13)
    r["net"] = dict(blocks=blk(NET), slope_pct_yr=pct(NET), sd_annual_last300=float(np.std(NET[W0:NE])), cv=float(np.std(NET[W0:NE]) / np.mean(NET[W0:NE])), change_last2_pct=100 * (blk(NET)[2] / blk(NET)[1] - 1), slope_x100_over_sd=abs(sl(NET)) * 100 / float(np.std(NET[W0:NE])))
    r["GPP"] = dict(blocks=blk(GPP), last100=float(GPP[-100:].mean()), change_last2_pct=100 * (blk(GPP)[2] / blk(GPP)[1] - 1), min_all=float(np.nanmin(GPP[10:])), min_last300=float(GPP[W0:].min()))
    m25 = [float(np.mean(GPP[a:a + 25])) for a in range(W0, NE, 25)]; r["GPP"]["max_25yr_step_pct"] = float(max(abs(m25[i + 1] / m25[i] - 1) for i in range(len(m25) - 1)) * 100)
    m25a = [float(np.mean(GPP[a:a + 25])) for a in range(0, NE, 25)]; steps = [(25 * (i + 1), 100 * (m25a[i + 1] / m25a[i] - 1)) for i in range(len(m25a) - 1) if abs(m25a[i + 1] / m25a[i] - 1) > 0.10]; r["GPP"]["steps_gt10pct_all_eq"] = steps
    r["AVLN"] = dict(blocks=blk(AV), last100=float(AV[-100:].mean())); r["NPP"] = dict(blocks=blk(NPP)); r["VEGC"] = dict(blocks=blk(VEGC)); r["RH"] = dict(blocks=blk(RH))
    r["NLOST"] = dict(blocks=blk(NLO)); r["NINPUT"] = dict(blocks=blk(NIN))
    st = VN + ORGN + AV + DN + DW; nres = np.diff(st) - (NIN - NLO)[1:]; r["N_resid_max_last300"] = float(np.nanmax(np.abs(nres[W0 - 1:]))); r["N_resid_max_all"] = float(np.nanmax(np.abs(nres)))
    t = open(S2 + f"N2_T_RBLD_{arm}/run.log", errors="ignore").read(); gg = re.search(r"veg_giveups_pft=([\d,]+)", t); ss = re.search(r"soil_safetynet_events=(\d+)", t); vv = re.search(r"veg_integrator_giveups=(\d+)", t)
    r["summary"] = [[int(x) for x in gg.group(1).split(",")][:7] if gg else None, int(ss.group(1)) if ss else None, int(vv.group(1)) if vv else None, "EXIT=0" in t]
    nz = [l for l in t.splitlines() if l.startswith("NORG y=")]; r["NORG_lines"] = len(nz); r["NORG_gt0_lines"] = sum(1 for l in nz if float(l.split()[3].split("=")[1]) > 0)
    uo = col(np.nan_to_num(eq(arm, "NUPTAKEORG"))); ust = col(np.nan_to_num(eq(arm, "NUPTAKEST"))); ul = col(np.nan_to_num(eq(arm, "NUPTAKELAB")))
    r["uptake_org_last100"] = float(uo[-100:].mean()); r["uptake_total_last100"] = float((ust + ul)[-100:].mean()); r["org_share_last100"] = float(uo[-100:].mean() / max((ust + ul)[-100:].mean(), 1e-12))
    # gates
    gates = {}
    gates["ORGN_slope"] = (abs(r["ORGN"]["slope_pct_yr"]) <= G["ORGN"], r["ORGN"]["slope_pct_yr"]); gates["ORGN_balance"] = (abs(r["ORGN"]["resid_gN_yr"]) <= 0.05, r["ORGN"]["resid_gN_yr"])
    for k in ("SHLWC", "DEEPC", "MINEC"): gates[k] = (abs(r[k]["slope_pct_yr"]) <= G["SOCpool"], r[k]["slope_pct_yr"])
    for i in (1, 2, 3): gates[f"CN_L{i}"] = (abs(r["layerCN"][str(i)]["slope_pct_yr"]) <= G["CN13"], r["layerCN"][str(i)]["slope_pct_yr"])
    gates["CN_L4"] = (abs(r["layerCN"]["4"]["slope_pct_yr"]) <= G["CN4"], r["layerCN"]["4"]["slope_pct_yr"]); gates["fibric_spread"] = (r["fibric_spread"] <= G["spread"], r["fibric_spread"])
    gates["net_blocks15pct"] = (abs(r["net"]["change_last2_pct"]) <= 15, r["net"]["change_last2_pct"]); gates["net_slope_le_1sd"] = (r["net"]["slope_x100_over_sd"] <= 1, r["net"]["slope_x100_over_sd"])
    gates["GPP_alive"] = (r["GPP"]["last100"] >= 100 and r["AVLN"]["last100"] >= 0.1, [r["GPP"]["last100"], r["AVLN"]["last100"]]); gates["N_resid_1e-4"] = (r["N_resid_max_last300"] <= 1e-4, r["N_resid_max_last300"])
    r["gates"] = {k: dict(pass_=bool(v[0]), value=v[1]) for k, v in gates.items()}; R[arm] = r
    r["series"] = dict(ORGN=ORGN.tolist(), AVLN=AV.tolist(), NET=NET.tolist(), GPP=GPP.tolist(), SOC=SOC.tolist(), SH=SH.tolist(), DE=DE.tolist(), MI=MI.tolist(), CN=[CN[:, i].tolist() for i in range(1, 6)], NIN=NIN.tolist(), NLO=NLO.tolist())
json.dump(R, open(T + "dataN2/an62eq.json", "w"), indent=1, default=float)
for arm in ("F1", "F0"):
    r = R[arm]; print("==", arm, "summary", r["summary"], "NORG lines", r["NORG_lines"], ">0:", r["NORG_gt0_lines"], "uptake org %.3f / total %.3f share %.3f" % (r["uptake_org_last100"], r["uptake_total_last100"], r["org_share_last100"]))
    for k, v in r["gates"].items(): print("  %-15s %s %s" % (k, "PASS" if v["pass_"] else "FAIL", np.round(v["value"], 4)))
    print("  ORGN blocks", np.round(r["ORGN"]["blocks"], 1), "dN/dt %.3f NIN-NLO %.3f" % (r["ORGN"]["slope_gN_yr"], r["ORGN"]["NINPUT_minus_NLOST"]), "net blocks", np.round(r["net"]["blocks"], 3), "cv %.2f" % r["net"]["cv"], "GPP blocks", np.round(r["GPP"]["blocks"], 1), "AVLN", np.round(r["AVLN"]["blocks"], 3), "GPP steps>10%", r["GPP"]["steps_gt10pct_all_eq"], "max25step %.1f" % r["GPP"]["max_25yr_step_pct"])
    print("  CN L1-5 last100", [round(r["layerCN"][str(i)]["mean_last100"], 1) for i in range(1, 6)], "y0/y100/y300/y700 L2", [round(r["layerCN"]["2"][k], 1) for k in ("y0", "y100", "y300", "y700")], "SOC blocks", np.round(r["SOC"]["blocks"], 0), "NPP", np.round(r["NPP"]["blocks"], 1), "NLOST", np.round(r["NLOST"]["blocks"], 3), "Nres", r["N_resid_max_all"])
