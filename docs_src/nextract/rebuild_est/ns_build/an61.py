#!/usr/bin/env python3
"""Section 61 REBUILD_EST (read-only, 0 core-h, NO runs): cost estimate and plan for an equilibrium rebuild (pr+eq) on the section 53 B config with layer_n_remap_fix 1.
Inputs: out/*.time WALL files (TC_*_A = pr100+eq1000 from which the original restart-eq was built; N2_T_* sp200 runs; TC_*_Bp sp15, TC_*_Cp tr75), the original eq trajectory
(TC_b4f1_A/output/*_yearly_eq.nc, md5 b7d74b7425 = the restart-eq of sections 48-60), and the kit notes ~/cal-cmt06/NOTES_fixB_water_eqlen.md (B3 timings).  -> dataN2/an61.json, figure."""
import glob, json, re, os, statistics as st
import numpy as np, netCDF4 as nc
T = os.path.expanduser("~/tem-dev/hg_t2/"); O = T + "out/"
W = lambda f: int(re.search(r"WALL=(\d+)", open(f).read()).group(1))
R = {}
tc = {os.path.basename(f)[:-5]: W(f) for f in sorted(glob.glob(O + "TC_*_A.time"))}
R["tc_pr100_eq1000_wall_s"] = tc; R["tc_s_per_year"] = {k: v / 1100 for k, v in tc.items()}
R["tc_median_s"] = st.median(tc.values()); R["tc_min_s"] = min(tc.values()); R["tc_max_s"] = max(tc.values())
R["tc_sp15_s"] = sorted(W(f) for f in glob.glob(O + "TC_*_Bp.time")); R["tc_tr75_s"] = sorted(W(f) for f in glob.glob(O + "TC_*_Cp.time"))
sp = {n: W(O + "N2_T_%s.time" % n) for n in ("TFD_B", "RHF_A", "RHF_B", "REMAP_A", "REMAP_B", "MICB_B")}
R["n2_sp200_wall_s"] = sp; R["n2_sp_note"] = "MICB_B stopped at year ~175 by its own timeout (3 parallel runs, layered NETNMIN+NIMMOB monthly), so 35 s is a lower bound for 200 yr (about 40 s)"
R["kit_B3"] = dict(stage1_s=343.9, years=1300, s_per_year=0.2645, own_full_eq1000_s=405, own_full_eq2000_s=670, marginal_s_per_eq_year=(670 - 405) / 1000, source="~/cal-cmt06/NOTES_fixB_water_eqlen.md B3 (pr100/eq1000/sp200 + tr+sc 61 s; instrumented)")
# per-year costs
R["per_year_s"] = dict(low=0.15, central=tc["TC_b4f1_A"] / 1100, high=0.2645, startup_s=2.0)
R["per_year_core_h"] = {k: v / 3600 for k, v in R["per_year_s"].items() if k != "startup_s"}
# by-difference pr split (no isolated pr timing exists)
R["pr_by_difference"] = dict(kit_stage1_s=343.9, eq1000_marginal_s=265.0, rest_pr100_sp200_startup_s=343.9 - 265.0, sp200_if_0p155_s_per_yr=31.0, pr100_plus_startup_s=343.9 - 265.0 - 31.0,
                             note="implies pr (env-only, no bgc) costs about as much per year as eq/sp: the cost is dominated by the environment (Richards/thermal) solver, not by the bgc/N cycle")
# options
Y = 1100
def build(y, s): return y * s + R["per_year_s"]["startup_s"]
sp_s = dict(low=25.0, central=31.5, high=40.0)
def opt(name, builds, spruns, y=Y, extra=0.0):
    o = {}
    for k in ("low", "central", "high"):
        s = builds * build(y, R["per_year_s"][k]) + spruns * sp_s[k] + extra
        o[k + "_s"] = s; o[k + "_core_h"] = s / 3600
    o["name"] = name; return o
R["options"] = {
    "R_recommended": opt("2 builds (fix1 + fix0 control, both on the s53 B config) pr100+eq1000, then 2 x sp200 scoring", 2, 2),
    "C1_cheaper": opt("fix1 build only (compare with existing legacy sp runs) + 1 x sp200", 1, 1),
    "C2_cheapest": opt("fix1 build with pr100+eq500 + 1 x sp200 (not comparable with the legacy eq1000 restart)", 1, 1, y=600),
    "X_long_eq2000": opt("fix1 build pr100+eq2000 + 1 x sp200 (not recommended)", 1, 1, y=2100),
}
R["add_tr75_per_arm_s"] = 37.0
R["caps"] = dict(R_recommended=0.20, C1_cheaper=0.10, C2_cheapest=0.07, X_long_eq2000=0.19)
for k, o in R["options"].items(): o["cap"] = R["caps"][k]; o["cap_over_central"] = R["caps"][k] / o["central_core_h"] - 1; o["cap_over_high"] = R["caps"][k] / o["high_core_h"] - 1
# original eq trajectory (TC_b4f1_A, cell 0,0): block means and drift
D = T + "sites2/TC_b4f1_A/output/"; E = {}
for v in ("ORGN", "NETNMIN", "GPP", "AVLN", "SHLWC", "DEEPC", "MINEC", "NLOST", "NINPUT", "NPP", "VEGC"):
    a = np.asarray(nc.Dataset(D + v + "_yearly_eq.nc").variables[v][:], float); a = a.reshape(a.shape[0], -1, a.shape[-2], a.shape[-1])[:, :, 0, 0]
    a = np.where((np.abs(a) > 1e20) | (a <= -9990), np.nan, a); s = np.nansum(a, 1); n = len(s)
    sl = lambda i0, i1: float(np.polyfit(np.arange(i0, i1), s[i0:i1], 1)[0])
    E[v] = dict(blocks=[float(s[i:i + 100].mean()) for i in range(0, n, 100)], slope_pct_per_yr_last300=100 * sl(n - 300, n) / float(s[n - 300:].mean()) if s[n - 300:].mean() else None,
                slope_pct_per_yr_last100=100 * sl(n - 100, n) / float(s[n - 100:].mean()) if s[n - 100:].mean() else None, cv_last300=float(np.std(s[n - 300:]) / abs(s[n - 300:].mean())) if s[n - 300:].mean() else None, series=s.tolist())
R["orig_eq"] = E
R["orig_eq_N"] = dict(orgn_gain_per_yr_last300=float(np.polyfit(np.arange(700, 1000), np.array(E["ORGN"]["series"])[700:1000], 1)[0]), ninput_minus_nlost_last300=float(np.mean(np.array(E["NINPUT"]["series"])[700:] - np.array(E["NLOST"]["series"])[700:])))
json.dump(R, open(T + "dataN2/an61.json", "w"), indent=1)
print("TC pr100+eq1000 wall:", tc, "median", R["tc_median_s"])
print("sp15", R["tc_sp15_s"], "tr75", R["tc_tr75_s"], "N2 sp200", sp)
print("per-year s", R["per_year_s"], "core-h/yr", R["per_year_core_h"])
for k, o in R["options"].items(): print(k, o["name"], "| low %.4f central %.4f high %.4f | cap %.2f (+%.0f%% vs central, %+.0f%% vs high)" % (o["low_core_h"], o["central_core_h"], o["high_core_h"], o["cap"], 100 * o["cap_over_central"], 100 * o["cap_over_high"]))
print("orig eq: ORGN gain/yr %.3f vs NINPUT-NLOST %.3f" % (R["orig_eq_N"]["orgn_gain_per_yr_last300"], R["orig_eq_N"]["ninput_minus_nlost_last300"]))
for v, e in E.items(): print(v, [round(b, 3) for b in e["blocks"]], "slope %%/yr last300 %.3f last100 %.3f cv300 %.3f" % (e["slope_pct_per_yr_last300"] or 0, e["slope_pct_per_yr_last100"] or 0, e["cv_last300"] or 0))
