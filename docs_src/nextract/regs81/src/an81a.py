#!/usr/bin/env python3
"""§81 steering analyses on EXISTING §80 output only (no new runs): (a) monthly gross and immobilisation separately for humic layers and L1-5 in the A arms; frozen-soil check (layer T by month, thawed-share rh vs the RHSOM output, i.e. C respired with no N counterpart);
plant N uptake as the scale for gross/net; (c) the budget-limit-generated net min (net_post - net_raw) in the B arms by month. Window: Aug-Jul years wy 20..38 of the sp stage (as an80.py). usage: an81a.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S2 = Path.home() / "tem-dev/hg_t2/sites2"; W0, W1 = 20, 38; MO = ["Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul"]; ORD = [7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5, 6]
Q = ["gross_plain", "immob_plain", "gross_eff", "immob_eff", "net_raw", "net_post", "rh"]
def load(n):
    d = pd.read_csv(S2 / f"N2_T_R80_{n}/output/bageq_layer.csv"); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); return d[(d.wy >= W0) & (d.wy <= W1)]
def monthly(d, sel):
    s = d[sel].groupby(["wy", "m"])[Q].sum().groupby("m").mean().reindex(ORD); return {q: [round(float(x), 5) for x in s[q]] for q in Q}
R = {}
for k, na in (("F1", "FAM"), ("INITA", "IAM"), ("B6", "BAM")):
    d = load(na); R[k] = {"A": {}}
    sels = {"humic": (d.type == 2) & (d.il < 5), "L1_5": d.il < 5, "fibric": (d.type == 1) & (d.il < 5)}
    for nm, sel in sels.items():
        mo = monthly(d, sel); R[k]["A"][nm] = dict(monthly=mo, annual={q: round(sum(v), 4) for q, v in mo.items()}, immob_over_gross_plain=round(sum(mo["immob_plain"]) / sum(mo["gross_plain"]), 3), immob_over_gross_eff=round(sum(mo["immob_eff"]) / sum(mo["gross_eff"]), 3))
    # frozen-soil check: layer T by calendar month (humic), share of years with T<0, thawed-share rh (csv) vs RHSOM output
    T = np.nan_to_num(m.rd(f"N2_T_R80_{na}", "TLAYER", "monthly", "sp"), nan=np.nan); typ = d.pivot_table(index=["yr", "m"], columns="il", values="type", aggfunc="first")
    hum_T = {mm: [] for mm in range(12)}
    for (yr, mm), row in typ.iterrows():
        if (yr * 12 + mm) < T.shape[0] and (yr >= W0 and yr <= W1 + 1):
            il = [i for i in range(5) if i in row.index and row[i] == 2]
            if il: hum_T[mm].append(float(np.nanmean(T[yr * 12 + mm, il])))
    R[k]["humic_layer_T_C_by_month_Aug2Jul"] = [round(float(np.mean(hum_T[mm])), 2) for mm in ORD]; R[k]["humic_layer_frac_years_T_below_0_by_month"] = [round(float(np.mean(np.array(hum_T[mm]) < 0)), 2) for mm in ORD]
    rhs = np.nan_to_num(m.rd(f"N2_T_R80_{na}", "RHSOM", "monthly", "sp")); rhs = rhs.reshape(rhs.shape[0], -1).sum(1)[:].reshape(-1, 12)[W0:W1 + 1].mean(0)
    allrh = d.groupby(["wy", "m"]).rh.sum().groupby("m").mean(); allrh = np.array([allrh.get(mm, 0.0) for mm in range(12)])
    R[k]["rhsom_output_gC_by_month_Aug2Jul"] = [round(float(rhs[mm]), 3) for mm in ORD]; R[k]["rh_seen_by_N_gC_by_month_Aug2Jul"] = [round(float(allrh[mm]), 3) for mm in ORD]
    R[k]["C_respired_with_no_N_flux_share_of_annual_rhsom"] = round(float(1 - allrh.sum() / rhs.sum()), 3); R[k]["Nov_to_Apr_share_of_annual_rhsom"] = round(float(rhs[[10, 11, 0, 1, 2, 3]].sum() / rhs.sum()), 3)
    up = sum(np.nanmean(m.ysum(f"N2_T_R80_{na}", v, "sp")[W0:W1 + 1]) for v in ("NUPTAKEST", "NUPTAKELAB")); upo = m.rd(f"N2_T_R80_{na}", "NUPTAKEORG", "yearly", "sp"); upo = float(np.nanmean(np.nansum(upo.reshape(upo.shape[0], -1), axis=1)[W0:W1 + 1])) if upo is not None else 0.0
    R[k]["plant_N_uptake_gNm2yr"] = dict(inorganic=round(float(up), 3), organic=round(upo, 3)); R[k]["A_net_raw_L1_5_over_plant_uptake"] = round(R[k]["A"]["L1_5"]["annual"]["net_raw"] / (up + upo), 3)
for k, nb in (("F1", "FBM"), ("INITA", "IBM"), ("B6", "BBM")):
    d = load(nb); o = d[d.il < 5].copy(); o["adj"] = o.net_post - o.net_raw; s = o.groupby(["wy", "m"])[["net_raw", "net_post", "adj"]].sum().groupby("m").mean().reindex(ORD)
    R[k]["B_limit_generated"] = dict(annual_L1_5=dict(net_raw=round(float(s.net_raw.sum()), 4), net_post=round(float(s.net_post.sum()), 4), limit_generated=round(float(s.adj.sum()), 4)), limit_generated_by_month=[round(float(x), 4) for x in s.adj],
                                     share_of_NETNMIN_from_limit=round(float(s.adj.sum() / s.net_post.sum()), 3), rows_rescaled_pct=round(float(100 * (o.adj.abs() > 1e-9).mean()), 2))
    up = sum(np.nanmean(m.ysum(f"N2_T_R80_{nb}", v, "sp")[W0:W1 + 1]) for v in ("NUPTAKEST", "NUPTAKELAB")); R[k]["B_limit_generated"]["over_plant_inorganic_uptake"] = round(float(s.adj.sum() / up), 3)
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in R:
    print("==", k, "A arm; months Aug..Jul"); 
    for nm in ("humic", "L1_5"):
        a = R[k]["A"][nm]; print(" ", nm, "gross_plain", a["monthly"]["gross_plain"], "immob_plain", a["monthly"]["immob_plain"], "annual g %.3f i %.3f net_raw %.3f; immob/gross plain %.2f eff %.2f" % (a["annual"]["gross_plain"], a["annual"]["immob_plain"], a["annual"]["net_raw"], a["immob_over_gross_plain"], a["immob_over_gross_eff"]))
    print("  humic T", R[k]["humic_layer_T_C_by_month_Aug2Jul"], "frac<0", R[k]["humic_layer_frac_years_T_below_0_by_month"]); print("  rhsom", R[k]["rhsom_output_gC_by_month_Aug2Jul"], "seen", R[k]["rh_seen_by_N_gC_by_month_Aug2Jul"], "noN share", R[k]["C_respired_with_no_N_flux_share_of_annual_rhsom"], "NovApr share", R[k]["Nov_to_Apr_share_of_annual_rhsom"])
    print("  plant uptake", R[k]["plant_N_uptake_gNm2yr"], "net_raw/uptake", R[k]["A_net_raw_L1_5_over_plant_uptake"]); print("  B limit", R[k]["B_limit_generated"])
