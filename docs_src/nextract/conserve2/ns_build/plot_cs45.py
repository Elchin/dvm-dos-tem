#!/usr/bin/env python3
"""Section 45 figure (fig89): K3P2 with n_safetynet_conserve 2 (port into prod_wt) vs level 1 (section 42).
(a) annual N closure residual; (b) monthly soil-integration N residual vs derivative evaluations;
(c) approximate annual C residual d(VEGC+SHLWC+DEEPC+MINEC) - (NPP - RHSOM) (no woody debris terms)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/conserve2/an_cs2.json"))
L = {"L1_s42": ("level 1 (§42 K3P2)", "C3"), "L2": ("level 2 (§45 CS2_K3P2)", "C0")}
fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
for k, (lab, col) in L.items():
    o = O[k]; r = np.array(o["Nres_series"]); yrs = np.arange(2, len(r) + 2)
    ax[0].plot(yrs, r, color=col, lw=1, label=f"{lab}: yr 197 {o['Nres_yr197']:+.2e}, max |res| {o['Nres_absmax_all']:.1e}")
    ax[1].scatter(o["mev"], np.abs(o["mres"]) + 1e-9, s=5, alpha=0.4, color=col, label=f"{lab}: Oct yr 197 {o['oct197_res']:+.1e} g N, {o['oct197_ev']:,} ev; total ev {o['ev_total']:,}")
    c = np.array(o["Cres_series"]); ax[2].plot(yrs, c, color=col, lw=1, label=f"{lab}: yr 197 {o['Cres_yr197']:+.3f}, mean {o['Cres_mean']:+.4f}")
ax[0].set_yscale("symlog", linthresh=1e-4); ax[0].axvline(197, color="0.6", ls=":"); ax[0].set_xlabel("spin-up year"); ax[0].set_ylabel("annual N residual g N m$^{-2}$ yr$^{-1}$")
ax[0].set_title("Annual N closure (Toolik-prod K3P2 sp200)"); ax[0].legend(fontsize=7.5)
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("soil deltastate evaluations in the month"); ax[1].set_ylabel("|monthly soil-integration N residual| (+1e-9)")
ax[1].set_title("Step collapse and the -0.0817 g N month disappear with level 2"); ax[1].legend(fontsize=7)
ax[2].axvline(197, color="0.6", ls=":"); ax[2].set_xlabel("spin-up year"); ax[2].set_ylabel("approx. annual C residual g C m$^{-2}$ yr$^{-1}$")
ax[2].set_title("Approximate C closure (woody debris C / RH not in outputs)"); ax[2].legend(fontsize=7.5)
fig.tight_layout(); fig.savefig("/workspace/hg/nloss/figs/hg_t2_fig89_conserve2_k3p2.png", dpi=130); plt.close(fig); print("ok")
