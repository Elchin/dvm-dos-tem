#!/usr/bin/env python3
"""§84 item 4 follow-up (read-only): sign decomposition of the rescale effect. For layer-months with |net_raw| > 1e-9: delta = net_post - net_raw split by the sign of net_raw (raw > 0: mineralisation removed (delta < 0) or added (delta > 0); raw < 0: immobilisation relieved (delta > 0)), per year (g N m-2 yr-1), by month group (Jun-Aug, Sep, Oct-Dec, other). usage: an84r2.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
ARMS = {"R80_F1A": "N2_T_R80_FAM", "R81tr_F1A": "N2_T_R81_T_FA", "R80_F1B": "N2_T_R80_FBM", "R81tr_F1B": "N2_T_R81_T_FB", "R80_INITA": "N2_T_R80_IAM", "R81tr_INITA": "N2_T_R81_T_IA", "R80_B6A": "N2_T_R80_BAM", "R81tr_B6A": "N2_T_R81_T_BA"}
G = {"Jun-Aug": [5, 6, 7], "Sep": [8], "Oct-Dec": [9, 10, 11], "Jan-May": [0, 1, 2, 3, 4]}
R = {}
for k, s in ARMS.items():
    d = pd.read_csv(S / s / "output/bageq_layer.csv"); nyr = d.yr.nunique(); a = d[np.abs(d.net_raw) > 1e-9].copy(); a["delta"] = a.net_post - a.net_raw; o = {}
    for g, ms in G.items():
        b = a[a.m.isin(ms)]; p, q = b[b.net_raw > 0], b[b.net_raw < 0]
        o[g] = dict(raw_total=float(b.net_raw.sum() / nyr), post_total=float(b.net_post.sum() / nyr), mineralisation_removed=float(p.delta[p.delta < 0].sum() / nyr), mineralisation_added=float(p.delta[p.delta > 0].sum() / nyr), immobilisation_relieved=float(q.delta.sum() / nyr))
    o["all"] = dict(raw_total=float(a.net_raw.sum() / nyr), post_total=float(a.net_post.sum() / nyr), mineralisation_removed=float(a.delta[(a.net_raw > 0) & (a.delta < 0)].sum() / nyr), mineralisation_added=float(a.delta[(a.net_raw > 0) & (a.delta > 0)].sum() / nyr), immobilisation_relieved=float(a.delta[a.net_raw < 0].sum() / nyr))
    R[k] = o
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k, o in R.items():
    print(k, " | ".join("%s raw %.4f post %.4f (min.removed %.4f added %.4f immob.relieved %.4f)" % (g, v["raw_total"], v["post_total"], v["mineralisation_removed"], v["mineralisation_added"], v["immobilisation_relieved"]) for g, v in o.items() if g in ("Jun-Aug", "Oct-Dec", "all")))
