#!/usr/bin/env python3
"""Section 52 figures (an52.json; K3P2 pair on the section 50 B config, A n_cut_cn_neutral 0 vs B 1, 200 sp years,
years 150-199). fig98: sphagnum / sedge leaf C:N over demand through the run and per-PFT leaf ratio; fig99: structural
N cut vs neutralised and C removed per PFT, column summary and sedge pools vs targets."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/cnneut/an52.json")); A, B, G, T = O["A"], O["B"], O["gate"], O["targets"]; F = "/workspace/hg/nloss/figs/"
cA, cB = "C3", "C0"; PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; yr = np.arange(200); xi = np.arange(7)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
ax[0].plot(yr, A["series"]["sphag_ratio"], color=cA, label="Sphag leaf, A (switch 0)"); ax[0].plot(yr, B["series"]["sphag_ratio"], color=cB, label="Sphag leaf, B (switch 1)")
ax[0].plot(yr, A["series"]["sedge_leaf_ratio"], color=cA, ls=":", label="Sedge leaf, A"); ax[0].plot(yr, B["series"]["sedge_leaf_ratio"], color=cB, ls=":", label="Sedge leaf, B")
ax[0].axhline(1, color="k", lw=0.8); ax[0].axhspan(0.8, 1.2, color="0.9", zorder=0); ax[0].axvspan(150, 199, color="y", alpha=0.15, label="years 150-199")
ax[0].set_xlabel("sp year"); ax[0].set_ylabel("leaf C:N realised / demand (December)"); ax[0].legend(fontsize=7.5); ax[0].set_ylim(0, 2.3)
ax[0].set_title(f"Sphagnum leaf C:N / demand: A {G['sphag_ratio_A']:.3f} -> B {G['sphag_ratio_B']:.3f}; sedge A {G['sedge_leaf_ratio_A']:.3f}, B {G['sedge_leaf_ratio_B']:.3f}", fontsize=9)
ax[1].bar(xi - 0.2, A["ratio"][0], 0.4, color=cA, label="A leaf"); ax[1].bar(xi + 0.2, B["ratio"][0], 0.4, color=cB, label="B leaf")
for j, mk in ((2, "v"),):
    ax[1].scatter(xi[1:4] - 0.2, A["ratio"][j][1:4], marker=mk, color="k", zorder=5, label="A root"); ax[1].scatter(xi[1:4] + 0.2, B["ratio"][j][1:4], marker=mk, color="w", edgecolor="k", zorder=5, label="B root")
for i in range(7): ax[1].text(i + 0.2, B["ratio"][0][i] + 0.03, f"{B['ratio'][0][i]:.3f}", ha="center", fontsize=7); ax[1].text(i - 0.2, A["ratio"][0][i] + 0.03, f"{A['ratio'][0][i]:.2f}", ha="center", fontsize=7)
ax[1].axhline(1, color="k", ls=":"); ax[1].axhspan(0.8, 1.2, color="0.9", zorder=0); ax[1].set_xticks(xi); ax[1].set_xticklabels(PFT); ax[1].legend(fontsize=7.5, loc="upper left")
ax[1].set_ylabel("C:N realised / demand"); ax[1].set_title(f"Per-PFT leaf (bars) and root (markers), years 150-199; sedge root C:N {G['sedge_root_CN_change']*100:+.1f}%", fontsize=9)
ax[2].plot(yr, A["series"]["sphag_C"], color=cA, label="Sphag leaf C, A"); ax[2].plot(yr, B["series"]["sphag_C"], color=cB, label="Sphag leaf C, B")
a2 = ax[2].twinx(); a2.plot(yr, A["series"]["NPP_tot"], color=cA, alpha=0.4, lw=0.8, label="NPP total, A"); a2.plot(yr, B["series"]["NPP_tot"], color=cB, alpha=0.4, lw=0.8, label="NPP total, B")
ax[2].set_xlabel("sp year"); ax[2].set_ylabel("sphagnum leaf C g m$^{-2}$"); a2.set_ylabel("total NPP g C m$^{-2}$ yr$^{-1}$"); ax[2].legend(fontsize=7.5, loc="upper left"); a2.legend(fontsize=7.5, loc="lower right")
ax[2].set_title(f"Sphag leaf C {A['C'][0][6]:.2f} -> {B['C'][0][6]:.2f} (target 23); NPP total {A['NPP_tot']:.1f} -> {B['NPP_tot']:.1f}", fontsize=9)
fig.suptitle("Section 52 CNNEUT: n_cut_cn_neutral, K3P2 Toolik-prod sp200 (section 50 B config: cnevena-0 copy, veg_rm_n_release 1); diagnostic, not adopted", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig98_cnneut_cn.png", dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
sc = np.array(B["cnn"]["strncut"]); nn = np.array(B["cnn"]["nneut"]); cr = np.array(B["cnn"]["crem"]); scA = np.array(A["cnn"]["strncut"])
ax[0].bar(xi - 0.27, scA * 1000, 0.27, color=cA, label="A: structural N taken by the cut")
ax[0].bar(xi, sc * 1000, 0.27, color=cB, alpha=0.5, label="B: structural N taken by the cut"); ax[0].bar(xi + 0.27, nn * 1000, 0.27, color=cB, label="B: of which growth C removed (neutralised)")
a0 = ax[0].twinx(); a0.plot(xi, cr, "ko-", label="B: C removed (g C/yr)"); a0.set_ylabel("g C m$^{-2}$ yr$^{-1}$"); a0.legend(fontsize=7.5, loc="upper center")
ax[0].set_xticks(xi); ax[0].set_xticklabels(PFT); ax[0].set_ylabel("mg N m$^{-2}$ yr$^{-1}$"); ax[0].legend(fontsize=7.5, loc="upper left")
ax[0].set_title(f"Cut neutralised: {B['cnn_tot']['nneut']*1000:.1f} of {B['cnn_tot']['strncut']*1000:.1f} mg N/yr ({B['cnn_tot']['nneut']/B['cnn_tot']['strncut']*100:.0f}%), C removed {B['cnn_tot']['crem']:.2f} g C/yr", fontsize=9)
q = [("NPP tot/100", A["NPP_tot"] / 100, B["NPP_tot"] / 100), ("GPP tot/100", A["GPP_tot"] / 100, B["GPP_tot"] / 100), ("uptake tot", A["uptake"], B["uptake"]), ("org uptake", A["NUPTAKEORG"], B["NUPTAKEORG"]),
     ("sedge uptake", A["uptake_pft"][1], B["uptake_pft"][1]), ("net N min", A["NETNMIN"], B["NETNMIN"]), ("sphag NPP/10", A["NPP_pft"][6] / 10, B["NPP_pft"][6] / 10)]
for i, (n, a, b) in enumerate(q):
    ax[1].bar(i - 0.2, a, 0.4, color=cA, label="A" if i == 0 else None); ax[1].bar(i + 0.2, b, 0.4, color=cB, label="B" if i == 0 else None)
    ax[1].text(i - 0.2, a + 0.03, f"{a:.2f}", ha="center", fontsize=7); ax[1].text(i + 0.2, b + 0.03, f"{b:.2f}", ha="center", fontsize=7)
ax[1].set_xticks(range(len(q))); ax[1].set_xticklabels([n for n, _, _ in q], fontsize=7.5); ax[1].legend(fontsize=8); ax[1].set_ylabel("g m$^{-2}$ yr$^{-1}$ (scaled where noted)")
ax[1].set_title(f"Gate {'PASS' if G['PASS'] else 'FAIL'}: N residual max A {G['Nres_max_A']:.1e}, B {G['Nres_max_B']:.1e}; give-ups {sum(G['giveups_A'])}/{sum(G['giveups_B'])}; C closure |res| <= {max(A['cres_absmax'], B['cres_absmax']):.1e}", fontsize=9)
lab = ["leaf C", "root C", "leaf N", "root N", "NPP", "uptake"]; tv = [T["cl"][1], T["cr"][1], T["nl"][1], T["nr"][1], T["npp"][1], T["nup"][1]]
av = [A["C"][0][1], A["C"][2][1], A["N"][0][1], A["N"][2][1], A["NPP_pft"][1], A["uptake_pft"][1]]; bv = [B["C"][0][1], B["C"][2][1], B["N"][0][1], B["N"][2][1], B["NPP_pft"][1], B["uptake_pft"][1]]
for i in range(6):
    ax[2].bar(i - 0.2, av[i] / tv[i], 0.4, color=cA, label="A" if i == 0 else None); ax[2].bar(i + 0.2, bv[i] / tv[i], 0.4, color=cB, label="B" if i == 0 else None)
    ax[2].text(i + 0.2, bv[i] / tv[i] + 0.04, f"{bv[i]:.2f}", ha="center", fontsize=7)
ax[2].axhline(1, color="k", ls=":"); ax[2].set_xticks(range(6)); ax[2].set_xticklabels(lab); ax[2].set_ylabel("ratio to pyddt CMT06 target"); ax[2].legend(fontsize=8)
ax[2].set_title("Sedge vs targets (37.1, 161.28, 0.740, 2.776; NPP 98.9, uptake 1.758)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig99_cnneut_summary.png", dpi=130); print("ok")
