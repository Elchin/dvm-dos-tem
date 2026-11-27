#!/usr/bin/env python3
"""Section 50 figures (an50.json; K3P2 pair on the cnevena-0 parameter copy, A veg_rm_n_release 0 vs B 1; both runs
stopped at the per-run time limit after 128 sp years: last 50 complete years 78-127). fig95: sedge leaf monthly
cycle (last 10 complete years) of C, structural N and C:N, A vs B, with B's release flux; fig96: per-PFT leaf C:N
realised/demand, sedge pools vs pyddt targets, and the column/sedge summary (NPP, uptake, net N min)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/vegrmn/an50.json")); F = "/workspace/hg/nloss/figs/"; A, B, T, G = O["A"], O["B"], O["targets"], O["gate"]
cA, cB = "C3", "C0"; mo = "J F M A M J J A S O N D".split(); x = np.arange(12)
sa, sb = A["monthly"]["Sedge"], B["monthly"]["Sedge"]; dem = B["c2neven"][0][1]
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
ax[0].plot(x, sa["leaf"]["C"], "-o", color=cA, label="A leaf C (switch 0)"); ax[0].plot(x, sb["leaf"]["C"], "-s", color=cB, label="B leaf C (switch 1)")
a2 = ax[0].twinx(); a2.plot(x, sa["leaf"]["N"], "--o", color=cA, mfc="none", label="A leaf N"); a2.plot(x, sb["leaf"]["N"], "--s", color=cB, mfc="none", label="B leaf N")
ax[0].set_xticks(x); ax[0].set_xticklabels(mo); ax[0].set_ylabel("sedge leaf C g m$^{-2}$ (solid)"); a2.set_ylabel("sedge leaf structural N g m$^{-2}$ (dashed)")
ax[0].legend(fontsize=7, loc="lower left", bbox_to_anchor=(0.25, 0.0)); a2.legend(fontsize=7, loc="lower right"); ax[0].set_title(f"Sedge leaf, monthly cycle (yrs {O['n_years']-10}-{O['n_years']-1})", fontsize=9)
cnA = np.array(sa["leaf"]["C"]) / np.array(sa["leaf"]["N"]); cnB = np.array(sb["leaf"]["C"]) / np.array(sb["leaf"]["N"])
rA = np.array(sa["root"]["C"]) / np.array(sa["root"]["N"]); rB = np.array(sb["root"]["C"]) / np.array(sb["root"]["N"])
ax[1].plot(x, cnA, "-o", color=cA, label="A leaf C:N"); ax[1].plot(x, cnB, "-s", color=cB, label="B leaf C:N"); ax[1].plot(x, rA, ":o", color=cA, label="A root C:N"); ax[1].plot(x, rB, ":s", color=cB, label="B root C:N")
ax[1].axhline(dem, color="k", ls="--", label=f"leaf demand C:N {dem:.1f}"); ax[1].axhline(B["c2neven"][2][1], color="0.5", ls="--", label=f"root demand {B['c2neven'][2][1]:.1f}")
ax[1].fill_between(x, 0.8 * dem, 1.2 * dem, color="0.85", label="gate ±20%"); ax[1].set_xticks(x); ax[1].set_xticklabels(mo); ax[1].set_ylabel("C:N"); ax[1].legend(fontsize=7); ax[1].set_ylim(0, 85)
ax[1].set_title(f"Sedge C:N: leaf/demand A {G['sedge_leaf_CN_over_demand_A']:.2f} -> B {G['sedge_leaf_CN_over_demand_B']:.3f}; root change {G['sedge_root_CN_change']*100:+.1f}%", fontsize=9)
ax[2].bar(x, sb["leaf"]["NPP"], color=["C2" if v > 0 else "C1" for v in sb["leaf"]["NPP"]], label="B leaf NPP (orange < 0: rm > GPP share)")
a3 = ax[2].twinx(); a3.plot(x, sb["leaf"]["NRESORB"], "k-o", label="B leaf NRESORB (= release; legacy resorption 0 here)")
ax[2].set_xticks(x); ax[2].set_xticklabels(mo); ax[2].set_ylabel("g C m$^{-2}$ month$^{-1}$"); a3.set_ylabel("g N m$^{-2}$ month$^{-1}$"); ax[2].legend(fontsize=7.5, loc="upper left"); a3.legend(fontsize=7.5, loc="upper right")
ax[2].set_title(f"B: N released with the respired leaf C ({B['nresorb_part'][0][1]:.3f} g N/yr; A would release {A['release_est_part'][0][1]:.2f})", fontsize=9)
fig.suptitle("Section 50 VEGRMN: veg_rm_n_release, K3P2 Toolik-prod sp (128 of 200 yr), cnevena-0 parameter copy; diagnostic, not adopted", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig95_vegrmn_sedge_monthly.png", dpi=130); plt.close(fig)
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; xi = np.arange(7)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
ax[0].bar(xi - 0.2, A["ratio"][0], 0.4, color=cA, label="A (switch 0)"); ax[0].bar(xi + 0.2, B["ratio"][0], 0.4, color=cB, label="B (switch 1)")
ax[0].axhline(1, color="k", ls=":"); ax[0].axhspan(0.8, 1.2, color="0.9", zorder=0)
for i in range(7): ax[0].text(i + 0.2, B["ratio"][0][i] + 0.03, f"{B['ratio'][0][i]:.2f}", ha="center", fontsize=8)
ax[0].set_xticks(xi); ax[0].set_xticklabels(PFT); ax[0].set_ylabel("leaf C:N realised / demand"); ax[0].legend(fontsize=8); ax[0].set_title("Leaf C:N vs demand per PFT (last 50 complete yr)", fontsize=9)
lab = ["leaf C", "root C", "leaf N", "root N"]; tv = [T["cl"][1], T["cr"][1], T["nl"][1], T["nr"][1]]
av = [A["C"][0][1], A["C"][2][1], A["N"][0][1], A["N"][2][1]]; bv = [B["C"][0][1], B["C"][2][1], B["N"][0][1], B["N"][2][1]]
for i in range(4):
    for k, (v, c) in enumerate(((av[i], cA), (bv[i], cB))):
        ax[1].bar(i + (k - 0.5) * 0.4, v / tv[i], 0.4, color=c, label=("A", "B")[k] if i == 0 else None); ax[1].text(i + (k - 0.5) * 0.4, v / tv[i] + 0.1, f"{v:.2f}" if i >= 2 else f"{v:.0f}", ha="center", fontsize=7.5)
ax[1].axhline(1, color="k", ls=":"); ax[1].set_xticks(range(4)); ax[1].set_xticklabels(lab); ax[1].set_ylabel("ratio to pyddt CMT06 target"); ax[1].legend(fontsize=8)
ax[1].set_title("Sedge pools / target (37.1, 161.28, 0.740, 2.776)", fontsize=9)
q = [("NPP tot/100", A["NPP_tot"] / 100, B["NPP_tot"] / 100), ("sedge NPP/100", A["NPP_pft"][1] / 100, B["NPP_pft"][1] / 100), ("uptake tot", A["uptake"], B["uptake"]),
     ("sedge uptake", A["uptake_pft"][1], B["uptake_pft"][1]), ("net N min", A["NETNMIN"], B["NETNMIN"])]
for i, (n, a, b) in enumerate(q):
    ax[2].bar(i - 0.2, a, 0.4, color=cA, label="A" if i == 0 else None); ax[2].bar(i + 0.2, b, 0.4, color=cB, label="B" if i == 0 else None)
    ax[2].text(i - 0.2, a + 0.03, f"{a:.2f}", ha="center", fontsize=7.5); ax[2].text(i + 0.2, b + 0.03, f"{b:.2f}", ha="center", fontsize=7.5)
ax[2].scatter([1, 3, 4], [0.989, 1.758, 0.43], marker="_", s=500, color="k", zorder=5, label="target / obs (sedge NPP 98.9, uptake 1.758, net min 0.43)")
ax[2].set_xticks(range(5)); ax[2].set_xticklabels([n for n, _, _ in q], fontsize=8); ax[2].legend(fontsize=7, loc="upper right", bbox_to_anchor=(1.0, 0.9)); ax[2].set_ylim(0, 2.8); ax[2].set_ylabel("g m$^{-2}$ yr$^{-1}$ (NPP /100)")
ax[2].set_title(f"Gate {'PASS' if G['PASS'] else 'FAIL'}: N residual max A {G['Nres_max_A']:.1e}, B {G['Nres_max_B']:.1e}; give-up months {sum(G['giveup_months_A'])}/{sum(G['giveup_months_B'])}", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig96_vegrmn_pft_summary.png", dpi=130); plt.close(fig); print("ok")
