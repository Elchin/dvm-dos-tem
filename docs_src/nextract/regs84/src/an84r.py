#!/usr/bin/env python3
"""§84 item 4 (read-only, existing output): how often does the legacy AVLN-budget rescale of Soil_Bgc::deltan change the integrated net N mineralisation? From bageq_layer.csv: net_raw (getNetmin as returned, time-integrated over accepted RKF45 steps) vs net_post (what is integrated, after the rescale and the deltastate zeroing). ratio = net_post/net_raw per layer-month (|net_raw| > 1e-9).
Classes: zeroed (net_post == 0), flipped (ratio < 0), down (0 < ratio < 1 - 1e-6), up (ratio > 1 + 1e-6), same. usage: an84r.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
ARMS = {"R80_F1A(sp 20-38)": "N2_T_R80_FAM", "R80_F1B": "N2_T_R80_FBM", "R80_INITA": "N2_T_R80_IAM", "R80_B6A": "N2_T_R80_BAM", "R81tr_F1A(84-105)": "N2_T_R81_T_FA", "R81tr_F1B": "N2_T_R81_T_FB", "R81tr_INITA": "N2_T_R81_T_IA", "R81tr_B6A": "N2_T_R81_T_BA"}
MN = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
def cls(r, post):
    c = np.full(len(r), "same", dtype=object); c[r > 1 + 1e-6] = "up"; c[(r < 1 - 1e-6) & (r > 0)] = "down"; c[r < 0] = "flipped"; c[post == 0] = "zeroed"; return c
R = {}
for k, s in ARMS.items():
    d = pd.read_csv(S / s / "output/bageq_layer.csv"); nyr = d.yr.nunique(); a = d[np.abs(d.net_raw) > 1e-9].copy()
    a["ratio"] = a.net_post / a.net_raw; a["cls"] = cls(a.ratio.values, a.net_post.values)
    tab = a.groupby("cls").size().to_dict(); n = len(a)
    bym = {MN[m]: a[a.m == m].groupby("cls").size().to_dict() for m in range(12)}
    tot = d.groupby("m")[["net_raw", "net_post"]].sum() / nyr   # g N m-2 per month-of-year, all layers
    L5 = d[d.il < 5].groupby("m")[["net_raw", "net_post"]].sum() / nyr
    # column-month events: month with any non-'same' layer
    ev = a.groupby(["yr", "m"]).cls.apply(lambda x: bool((x != "same").any())); evn = int(ev.sum()); evt = int(len(ev))
    sh = a[a.m.isin([3, 4, 8, 9])]; shn = len(sh); shx = int((sh.cls != "same").sum())
    R[k] = dict(site=s, years=int(nyr), layer_months_with_flux=n, classes=tab, frac_changed=float(1 - tab.get("same", 0) / n), column_months_with_any_change=[evn, evt], shoulder_layer_months=[shx, shn],
                annual_all_layers=dict(net_raw=float(tot.net_raw.sum()), net_post=float(tot.net_post.sum())), annual_L1_5=dict(net_raw=float(L5.net_raw.sum()), net_post=float(L5.net_post.sum())),
                by_month_class=bym, monthly_all_layers={MN[m]: [round(float(tot.net_raw.get(m, 0)), 5), round(float(tot.net_post.get(m, 0)), 5)] for m in range(12)},
                median_ratio_when_changed=float(a[a.cls != "same"].ratio.median()) if (a.cls != "same").any() else None)
json.dump(R, open(sys.argv[1], "w"), indent=1, default=str)
for k, v in R.items():
    print(k, "layer-months %d classes %s changed %.1f %% | col-months with change %s | shoulder changed %s | annual all raw %.3f post %.3f | L1-5 raw %.3f post %.3f" % (v["layer_months_with_flux"], v["classes"], 100 * v["frac_changed"], v["column_months_with_any_change"], v["shoulder_layer_months"], v["annual_all_layers"]["net_raw"], v["annual_all_layers"]["net_post"], v["annual_L1_5"]["net_raw"], v["annual_L1_5"]["net_post"]))
