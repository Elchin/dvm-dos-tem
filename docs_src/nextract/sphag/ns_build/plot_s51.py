#!/usr/bin/env python3
"""Section 51 figure (an51.json, read-only from the section 50 VRN_A/B outputs, years 78-127): why CMT06 'Sphag' leaf
C:N sits above demand. fig97: (a) monthly sphagnum strN residual X (N leaving strN without C) vs the all-PFT post-hoc
uptake cut (NSB up1-up2); (b) monthly sphagnum leaf C:N A vs B vs demand; (c) yearly strN budget and the steady-state
ratio predicted from it."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/sphag/an51.json")); A, B = O["A"], O["B"]; d = O["c2n_demand"]
cA, cB = "C3", "C0"; mo = "J F M A M J J A S O N D".split(); x = np.arange(12)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
w = 0.2
ax[0].bar(x - 1.5 * w, -np.array(A["monthly"]["X"]), w, color=cA, label="A: sphagnum strN lost without C (-X)")
ax[0].bar(x - 0.5 * w, -np.array(B["monthly"]["X"]), w, color=cB, label="B: sphagnum strN lost without C (-X)")
ax[0].bar(x + 0.5 * w, A["monthly"]["cut_all"], w, color=cA, alpha=0.35, hatch="//", label="A: net uptake cut, all PFTs (NSB up1-up2)")
ax[0].bar(x + 1.5 * w, B["monthly"]["cut_all"], w, color=cB, alpha=0.35, hatch="//", label="B: net uptake cut, all PFTs")
ax[0].set_xticks(x); ax[0].set_xticklabels(mo); ax[0].set_ylabel("g N m$^{-2}$ month$^{-1}$"); ax[0].legend(fontsize=7.5)
ax[0].set_title(f"N leaves sphagnum strN without C only in the cut months (Jun-Aug)\nyear: A {-A['residual_X']:.3f} of cut {A['cut_all_pfts']:.3f} ({-A['residual_X']/A['cut_all_pfts']*100:.0f}%), B {-B['residual_X']:.3f} of {B['cut_all_pfts']:.3f} ({-B['residual_X']/B['cut_all_pfts']*100:.0f}%)", fontsize=9)
ax[1].plot(x, A["monthly"]["CN"], "-o", color=cA, label="A leaf C:N (switch 0)"); ax[1].plot(x, B["monthly"]["CN"], "-s", color=cB, label="B leaf C:N (switch 1)")
ax[1].axhline(d, color="k", ls="--", label=f"demand {d:.1f} (cnevenbl 66.09 x 1.1575)"); ax[1].axhspan(0.8 * d, 1.2 * d, color="0.9", zorder=0)
a2 = ax[1].twinx(); a2.bar(x, A["monthly"]["NPP"], 0.35, color=cA, alpha=0.25); a2.bar(x + 0.35, B["monthly"]["NPP"], 0.35, color=cB, alpha=0.25); a2.set_ylabel("sphagnum NPP g C m$^{-2}$ month$^{-1}$ (bars)")
ax[1].set_xticks(x); ax[1].set_xticklabels(mo); ax[1].set_ylabel("C:N"); ax[1].legend(fontsize=7.5, loc="lower left")
ax[1].set_title(f"Sphagnum leaf C:N: A {A['CN']:.1f} ({A['CN']/d:.2f}x), B {B['CN']:.1f} ({B['CN']/d:.2f}x); NPP<0 in {A['n_neg_months']:.0f} months", fontsize=9)
lab = ["growth N\nat demand", "litter N\n(tissue C:N)", "release\n(switch)", "lost without C\n(-X, net)", "C kept w/o N\n(A: rm, N stays)"]
va = [A["growthN_demand"], A["litterN"], A["release"], -A["residual_X"], A["rm_noN_equiv"]]; vb = [B["growthN_demand"], B["litterN"], B["release"], -B["residual_X"], 0.0]
xi = np.arange(5); ax[2].bar(xi - 0.2, va, 0.4, color=cA, label="A"); ax[2].bar(xi + 0.2, vb, 0.4, color=cB, label="B")
for i in range(5): ax[2].text(i - 0.2, va[i] + 0.002, f"{va[i]:.3f}", ha="center", fontsize=7.5); ax[2].text(i + 0.2, vb[i] + 0.002, f"{vb[i]:.3f}", ha="center", fontsize=7.5)
pa = (1 + A["NPP_neg"] / A["NPP_pos"]) * A["growthN_demand"] / (A["growthN_demand"] + A["residual_X"]); pb = B["growthN_demand"] / (B["growthN_demand"] + B["residual_X"])
ax[2].set_xticks(xi); ax[2].set_xticklabels(lab, fontsize=8); ax[2].set_ylabel("g N m$^{-2}$ yr$^{-1}$"); ax[2].legend(fontsize=8)
ax[2].set_title(f"strN budget -> steady C:N/demand = (1 - |NPP-|/NPP+ if no release) x G/(G+X)\npredicted A {pa:.2f} (realised {A['CN']/d:.2f}), B {pb:.2f} (realised {B['CN']/d:.2f})", fontsize=9)
fig.suptitle("Section 51 SPHAG: CMT06 'Sphag' (vascular flag 0, roots in one layer, no organic back-fill) loses N to the post-hoc layer cut; the switch removes the winter N retention that masked it (read-only, years 78-127 of 128)", fontsize=9.5)
fig.tight_layout(); fig.savefig("/workspace/hg/nloss/figs/hg_t2_fig97_sphag_cn_mechanism.png", dpi=130); print(pa, pb)
