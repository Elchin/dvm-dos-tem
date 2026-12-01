#!/usr/bin/env python3
"""§81 item 3 TRBAG scoring (read-only): Aug-Jul bag years Y (Aug of tr year wy -> Jul wy+1; tr year 0 = 1901, so Y = 1901 + wy). SEDGE window Y = 1985-1989 (Shaver 2014 Tab 5.2 Sag River wet sedge 0.43, years 1985-1989), TUSS window Y = 1990-2005
(LTER acidic tussock 0.42, years 1990-2006, bag years ending Jul 2006). Scored metric = net_raw (soil net before the inorganic-N budget limit); net_post (the standard NETNMIN) and the limit-generated part net_post - net_raw are reported separately and are NOT scored.
Layers: humic = type 2, fibric = type 1, L1-5 = layer index 0-4 (all types), organic = types 1+2 within L1-5. usage: an81t.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S2 = Path.home() / "tem-dev/hg_t2/sites2"; Q = ["gross_plain", "immob_plain", "gross_eff", "immob_eff", "net_raw", "net_post"]
ARMS = [("F1", "A", "FA"), ("F1", "B", "FB"), ("INITA", "A", "IA"), ("INITA", "B", "IB"), ("B6", "A", "BA"), ("B6", "B", "BB")]
WIN = {"SEDGE": (84, 88, 0.43), "TUSS": (89, 104, 0.42)}
def sel(d, nm): return {"humic": (d.type == 2) & (d.il < 5), "fibric": (d.type == 1) & (d.il < 5), "organic": d.type.isin([1, 2]) & (d.il < 5), "L1_5": d.il < 5}[nm]
R = {}
for st, arm, nm in ARMS:
    site = f"N2_T_R81_T_{nm}"; f = S2 / site / "output/bageq_layer.csv"
    if not f.exists(): continue
    d = pd.read_csv(f); d = d[d.stage == "tr"].copy(); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); r = {}
    for sel_nm in ("humic", "fibric", "organic", "L1_5"):
        s = d[sel(d, sel_nm)].groupby("wy")[Q].sum(); s["limit_generated"] = s.net_post - s.net_raw; r[sel_nm] = {}
        for w, (a, b, obs) in WIN.items():
            x = s.loc[a:b]; r[sel_nm][w] = dict(n=int(len(x)), obs=obs, **{q: [round(float(x[q].mean()), 4), round(float(x[q].std(ddof=1)), 4)] for q in Q + ["limit_generated"]}, net_raw_over_obs=round(float(x.net_raw.mean() / obs), 3), years_net_raw_negative=int((x.net_raw < 0).sum()))
        r[sel_nm]["series_net_raw"] = {int(1901 + k): round(float(v), 4) for k, v in s.net_raw.items()}; r[sel_nm]["series_net_post"] = {int(1901 + k): round(float(v), 4) for k, v in s.net_post.items()}
    # standard NETNMIN check, L1-5, TUSS window
    a = np.nan_to_num(m.rd(site, "NETNMIN", "monthly", "tr")[:, :5]); full = {wy: float(a[wy * 12 + 7: wy * 12 + 19].sum()) for wy in range(84, 105)}
    r["std_NETNMIN_L1_5_TUSS_mean"] = round(float(np.mean([full[w] for w in range(89, 105)])), 4); r["std_NETNMIN_L1_5_SEDGE_mean"] = round(float(np.mean([full[w] for w in range(84, 89)])), 4)
    mo = d[sel(d, "humic") & (d.wy.between(89, 104))].groupby(["wy", "m"])[["gross_plain", "immob_plain", "net_raw"]].sum().groupby("m").mean().reindex([7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5, 6]); r["humic_monthly_TUSS_Aug2Jul"] = {q: [round(float(v), 5) for v in mo[q]] for q in mo}
    mo = d[sel(d, "L1_5") & (d.wy.between(89, 104))].groupby(["wy", "m"])[["gross_plain", "immob_plain", "net_raw"]].sum().groupby("m").mean().reindex([7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5, 6]); r["L1_5_monthly_TUSS_Aug2Jul"] = {q: [round(float(v), 5) for v in mo[q]] for q in mo}
    r["blackhole_months_pct"] = round(float(100 * d.groupby(["yr", "m"]).blackhole.max().mean()), 2)
    R[f"{st}_{arm}"] = r
json.dump(R, open(sys.argv[1], "w"), indent=1)
print("TRBAG net_raw mean [sd] g N m-2 yr-1 (obs 0.43 sedge Y1985-89 n=5 | 0.42 tussock Y1990-2005 n=16); post = standard NETNMIN part; lim = limit-generated")
for k, r in R.items():
    for w in ("SEDGE", "TUSS"):
        print(k, w, " | ".join("%s raw %.3f[%.3f] post %.3f lim %.3f" % (nm, r[nm][w]["net_raw"][0], r[nm][w]["net_raw"][1], r[nm][w]["net_post"][0], r[nm][w]["limit_generated"][0]) for nm in ("humic", "fibric", "organic", "L1_5")), "| raw/obs L1_5 %.2f humic %.2f | neg yrs humic %d/%d" % (r["L1_5"][w]["net_raw_over_obs"], r["humic"][w]["net_raw_over_obs"], r["humic"][w]["years_net_raw_negative"], r["humic"][w]["n"]))
    print(k, "std NETNMIN L1-5 sedge/tuss", r["std_NETNMIN_L1_5_SEDGE_mean"], r["std_NETNMIN_L1_5_TUSS_mean"], "blackhole%", r["blackhole_months_pct"])
