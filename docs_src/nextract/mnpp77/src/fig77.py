#!/usr/bin/env python3
"""Section 77 figure 147: why moss C falls under moss_dyn 2 (0.1 cm floor), from the existing U0 / U2D / U22 output (nloss/data76/moss77diag.json)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = json.load(open("/workspace/hg/nloss/data76/moss77diag.json")); nm = {"U0": "fixed 1 cm", "U2D": "moss_dyn 2 default (0.1 cm)", "U22": "fixed 2 cm"}; yr = np.arange(1, 41)
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
for s, l in nm.items():
    ax[0].plot(yr, np.sum([d[s]["moss_C_Dec"][p] for p in "456"], axis=0), label=l)
    ax[1].plot(yr, d[s]["LAI_vasc"], label=l); ax[2].plot(yr, d[s]["moss_T_JJA"], label=l); ax[3].plot(yr, d[s]["moss_theta_JJA"], label=l)
for a, t, y in zip(ax, ("moss C, 3 PFT (Dec) [gC m-2]", "vascular LAI (4 PFT sum)", "moss layer T, JJA mean [C]", "moss layer liquid, JJA [m3 m-3]"), ("gC m-2", "LAI", "C", "m3/m3")):
    a.set_title(t, fontsize=9); a.set_xlabel("year of sp40"); a.set_ylabel(y)
ax[0].legend(fontsize=7); plt.tight_layout(); plt.savefig("/workspace/hg/nloss/figs/hg_t2_fig147_moss_dyn2_collapse_diag.png", dpi=130); print("ok")
