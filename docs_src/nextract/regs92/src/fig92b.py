#!/usr/bin/env python3
"""§92 fig185: 2000-yr screen (window yrs 1901-2000) vs CK (N2_T_R89_C_K, y1901-2000), from data/dataN92_screen2000.json (plotted on the box)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("data/dataN92_screen2000.json")); ks = ["ref", "N2_T_R92_L_R01", "N2_T_R92_L_R03", "N2_T_R92_L_T2"]; nm = ["CK", "T1 r=0.1", "T1 r=0.3", "T2"]
col = ["grey", "#1f77b4", "#2ca02c", "#d62728"]
P = [("l3_jul_bind_frac", "(a) L3 July limiter: fraction of years binding\n(A needs <= 0.5)", 0.5), ("l3_jul_forgive", "(b) L3 July forgiveness g N/m2/yr\n(A needs <= half of CK)", 0.5 * R["ref"]["l3_jul_forgive"]),
     ("L0_share_L0_4", "(c) L0 share of L0-4 AVLN (B needs <= 0.5)", 0.5), ("org_ugg", "(d) organic AVLN ug/g (band 2-24; G5: no worse than CK)", 2.0),
     ("NPP", "(e) NPP g C/m2/yr (G3 +/-10 % of CK)", None), ("CN_org", "(f) organic-layer C:N (report only)", None),
     ("implied_mineral_uptake", "(g) implied plant mineral-N uptake g N/m2/yr (report only)", None), ("DIN", "(h) DIN export g N/m2/yr (G2 no worse than CK)", R["ref"]["DIN"])]
fig, ax = plt.subplots(2, 4, figsize=(18, 8)); ax = ax.ravel()
for a, (k, t, h) in zip(ax, P):
    v = [R[s][k] for s in ks]; a.bar(nm, v, color=col); a.set_title(t, fontsize=9)
    if h is not None: a.axhline(h, color="r", ls="--")
    if k == "NPP": a.axhspan(0.9 * v[0], 1.1 * v[0], color="g", alpha=0.1); a.set_ylim(90, 130)
    for i, x in enumerate(v): a.text(i, x, f"{x:.3g}", ha="center", va="bottom", fontsize=8)
fig.suptitle("§92 item 2: 2000-yr screen, yrs 1901-2000 vs CK y1901-2000 (locked, amended rule). No arm meets A or B; T1 r=0.1 and r=0.3 pass all gates; T2 fails G5 (band)", fontsize=11)
fig.tight_layout(); fig.savefig("figs/hg_t2_fig185_screen2000.png", dpi=105); print("ok")
