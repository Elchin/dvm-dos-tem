#!/usr/bin/env python3
"""Section 49 figure (an49.json, read-only analysis of the section 48 pair). fig94: (a) sedge leaf monthly maintenance-
respiration fraction from the code (getKr/getRm/getRaq10, 10%/month cap) with the input climate: months with GPP=0
(tair <= tmin) and the upper bound (all months), emulated, not model output; (b) sedge leaf vs root annual C and N
budget in B (implied gross C growth = N in x demand C:N, winter-rm C loss, litterfall C); (c) realised/demand leaf
C:N per PFT, A and B, vs the bracket predicted from L/(L+W)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/cnevena/an49.json")); F = "/workspace/hg/nloss/figs/"
mo = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(); s = O["pft"]["Sedge"]["B"]
fig, ax = plt.subplots(1, 3, figsize=(19, 5.6)); x = np.arange(12)
ax[0].bar(x, s["monthly_rm_frac_ub"], color="none", edgecolor="C3", ls="--", label="upper bound: every month rm > gpp share")
ax[0].bar(x, s["monthly_rm_frac"], color="C3", label="months with GPP = 0 (tair <= tmin -5 C)")
a2 = ax[0].twinx(); a2.plot(x, O["tair_month"], "k.-", label="tair (first 30 climate yrs)"); a2.set_ylabel("tair (C)"); a2.axhline(-5, color="0.6", ls=":")
ax[0].set_xticks(x); ax[0].set_xticklabels(mo); ax[0].set_ylabel("sedge leaf C respired per month (fraction; C only, N stays)")
ax[0].set_title(f"Sedge leaf maintenance resp. when rm > GPP: npp_leaf = gpp·cpart - rm < 0\nkr = exp(kra·C + krb) = {s['kr_leaf']:.2f}/month (krb leaf -0.665), capped at 10%/month; emulated", fontsize=9)
ax[0].legend(fontsize=7, loc="upper left"); a2.legend(fontsize=7, loc="upper right")
lab = ["implied gross\nC growth", "winter-rm\nC loss", "litterfall C", "net NPP\n(output)"]
L = [s["implied_gross_leaf_NPP"], s["implied_winter_rm_C_leaf"], s["litterfall_C_leaf"], s["net_leaf_NPP"]]
R = [s["N_in_root_from_turnover"] * s["demand_root"], max(0.0, s["N_in_root_from_turnover"] * s["demand_root"] - s["net_root_NPP"]), s["litterfall_C_root"], s["net_root_NPP"]]
xx = np.arange(4); ax[1].bar(xx - 0.2, L, 0.4, color="C2", label="sedge leaf"); ax[1].bar(xx + 0.2, R, 0.4, color="C5", label="sedge root")
for i in range(4): ax[1].text(i - 0.2, L[i] + 0.6, f"{L[i]:.1f}", ha="center", fontsize=8); ax[1].text(i + 0.2, R[i] + 0.6, f"{R[i]:.1f}", ha="center", fontsize=8)
ax[1].set_xticks(xx); ax[1].set_xticklabels(lab, fontsize=8); ax[1].set_ylabel("g C m$^{-2}$ yr$^{-1}$ (B, last 50 yr)")
ax[1].set_title(f"B sedge budget: N in = N out = 12·cfall·N (leaf {s['N_in_leaf_from_turnover']:.2f}, root {s['N_in_root_from_turnover']:.2f} g N)\ncfall leaf {s['cfall_leaf']:.4f}/month vs root {s['cfall_root']:.4f}; leaf C:N {s['CN_leaf']:.1f} vs demand {s['demand_leaf']:.1f}", fontsize=9)
ax[1].legend(fontsize=8)
P = list(O["pft"]); xi = np.arange(len(P))
for k, (nm, c, m) in enumerate((("A", "C3", "o"), ("B", "C0", "s"))):
    ob = [O["pft"][p][nm]["ratio_obs"] for p in P]; lo = [O["pft"][p][nm]["ratio_pred_lo"] for p in P]; hi = [O["pft"][p][nm]["ratio_pred_hi"] for p in P]
    ax[2].scatter(xi + (k - 0.5) * 0.2, ob, color=c, marker=m, zorder=5, label=f"{nm}: realised / demand leaf C:N")
    if k == 1: ax[2].vlines(xi, lo, hi, color="0.4", lw=6, alpha=0.5, label="predicted L/(L+W), W bracket")
ax[2].axhline(1, color="k", ls=":"); ax[2].set_xticks(xi); ax[2].set_xticklabels(P); ax[2].set_ylabel("leaf C:N realised / demand (c2neven)")
ax[2].set_title("Leaf C:N falls below demand where winter rm (C only) outweighs litterfall\n(sedge: cfall 0.0093, kr 0.51; decid/grass/forb: cfall 0.31-0.79)", fontsize=9); ax[2].legend(fontsize=7.5); ax[2].set_ylim(0, 1.4)
fig.suptitle("Section 49: sedge leaf N overshoot = winter maintenance respiration removes leaf C but no N (legacy Vegetation_Bgc::delta), with the deepc-recalibrated CMT06 sedge leaf cfall/krb", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig94_leafN_winter_rm.png", dpi=130); plt.close(fig); print("ok")
