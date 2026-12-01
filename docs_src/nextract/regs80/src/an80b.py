#!/usr/bin/env python3
"""§80 BAGEQ follow-up (read-only): how often/how much the AVLN-budget rescale of Soil_Bgc::deltan changes the layer net mineralisation (net_post - net_raw), monthly profile (Aug..Jul),
layer thickness by type, interannual spread. Organic = type 1 (fibric) + 2 (humic) (moss type 0 carries no ORGN). usage: an80b.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; W0, W1 = 20, 38
R = {}
for arm, n in (("F1_A", "FAM"), ("F1_B", "FBM"), ("INITA_A", "IAM"), ("INITA_B", "IBM"), ("B6_A", "BAM"), ("B6_B", "BBM")):
    d = pd.read_csv(S2 / f"N2_T_R80_{n}/output/bageq_layer.csv"); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); d = d[(d.wy >= W0) & (d.wy <= W1)]
    o = d[d.type.isin([1, 2]) & (d.il < 5)].copy(); o["adj"] = o.net_post - o.net_raw; act = o[np.abs(o.adj) > 1e-9]
    sig = o[(o.net_raw != 0) & (o.net_post != 0) & (np.sign(o.net_raw) != np.sign(o.net_post))]
    win = o.groupby("wy")[["gross_plain", "immob_plain", "net_raw", "net_post"]].sum()
    mon = o.groupby("m")[["gross_plain", "immob_plain", "net_raw", "net_post"]].sum() / o.wy.nunique(); mon = mon.reindex([7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5, 6])
    thick = d[d.il < 5].groupby("type")[["z", "dz"]].mean()
    R[arm] = dict(
        organic_L1_5_aug2aug=dict({c: float(win[c].mean()) for c in win}, cv_net_raw=float(win.net_raw.std(ddof=1) / abs(win.net_raw.mean())), cv_net_post=float(win.net_post.std(ddof=1) / abs(win.net_post.mean()))),
        layer_months=int(len(o)), rescaled_layer_months_pct=float(100 * len(act) / len(o)), sign_flipped_layer_months_pct=float(100 * len(sig) / len(o)),
        adj_pos=float(o.adj.clip(lower=0).groupby(o.wy).sum().mean()), adj_neg=float(o.adj.clip(upper=0).groupby(o.wy).sum().mean()),
        monthly_Aug2Jul={c: [round(float(x), 5) for x in mon[c]] for c in mon}, layer_top_z_dz_m_by_type={int(t): [round(float(r.z), 3), round(float(r.dz), 3)] for t, r in thick.iterrows()},
        winter_Nov_Mar_share_of_net_raw=float(mon.net_raw.loc[[11, 0, 1, 2]].sum() / mon.net_raw.sum()) if mon.net_raw.sum() != 0 else None)
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k, v in R.items():
    print(k, "org L1-5: raw %.4f post %.4f gross %.4f immob %.4f | rescaled %.1f%% of layer-months, sign-flipped %.1f%% | adj +%.4f %.4f | cv raw %.2f post %.2f | winter(Nov-Mar) share of raw %s" % (
        v["organic_L1_5_aug2aug"]["net_raw"], v["organic_L1_5_aug2aug"]["net_post"], v["organic_L1_5_aug2aug"]["gross_plain"], v["organic_L1_5_aug2aug"]["immob_plain"], v["rescaled_layer_months_pct"], v["sign_flipped_layer_months_pct"], v["adj_pos"], v["adj_neg"], v["organic_L1_5_aug2aug"]["cv_net_raw"], v["organic_L1_5_aug2aug"]["cv_net_post"], None if v["winter_Nov_Mar_share_of_net_raw"] is None else round(v["winter_Nov_Mar_share_of_net_raw"], 2)))
    print("   monthly Aug..Jul net_raw", v["monthly_Aug2Jul"]["net_raw"]); print("   monthly Aug..Jul net_post", v["monthly_Aug2Jul"]["net_post"]); print("   type z,dz", v["layer_top_z_dz_m_by_type"])
