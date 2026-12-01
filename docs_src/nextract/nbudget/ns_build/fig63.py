import json, numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an63.json")); O = T + "dataN2/rebuild_figs/"; os.makedirs(O, exist_ok=True)
a, b = R["F1"]["sp"], R["F0"]["sp"]
# ---------- fig 120: budget diagram
fig, ax = plt.subplots(figsize=(15, 8.2)); ax.set_xlim(0, 15); ax.set_ylim(0, 8.2); ax.axis("off")
def box(x, y, w, h, t, c):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05", fc=c, ec="k", lw=1)); ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=9)
def arr(x0, y0, x1, y1, t, tx=None, ty=None, w=2.0, col="k", ha="center"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=w, color=col)); ax.text(tx if tx is not None else (x0 + x1) / 2, ty if ty is not None else (y0 + y1) / 2, t, fontsize=8.5, ha=ha, va="center", bbox=dict(fc="w", ec="none", alpha=0.85, pad=1))
f = lambda k, n=3: "%.*f (%.*f)" % (n, k[0], n, k[1])
v = lambda g: (g(a), g(b))
box(0.3, 6.3, 3.0, 1.4, "Atmosphere / fixation\nBNF free-living 0.600 [CFG bnf_asym]\nsymbiotic 0 (bnf_const 0)\ndeposition: no pathway; fire 0", "#fff2cc")
box(5.2, 5.3, 4.0, 2.4, "AVLN (inorganic) pool\n%.3f (%.3f) g N m-2\nresidence %.2f yr, leach rate %.2f yr-1\ndAVLN/dt %.4f (%.4f)" % (a["stores"]["AVLN"], b["stores"]["AVLN"], a["fractions"]["AVLN_residence_yr"], a["fractions"]["leach_rate_per_yr"], a["stores"]["dAVLN_dt"], b["stores"]["dAVLN_dt"]), "#dae8fc")
box(11.8, 6.3, 3.0, 1.4, "Loss: leaching\nNLOST %s\ndrainage + overland, fnloss 0.01\nno DON, no gas" % f(v(lambda r: r["losses"]["NLOST"])), "#f8cecc")
box(5.2, 0.4, 4.0, 2.4, "Soil ORGN pool\n%.0f (%.0f) g N m-2\ndORGN/dt %.3f (%.3f)\n(layers 0-21; fibric C:N 66-68 (F1) vs 28/229/162 (F0))" % (a["stores"]["ORGN"], b["stores"]["ORGN"], a["stores"]["dORGN_dt"], b["stores"]["dORGN_dt"]), "#d5e8d4")
box(11.2, 2.9, 3.6, 2.3, "Vegetation N\n%.2f (%.2f) g N m-2\n(structural %.2f + labile %.2f)\ndVEG/dt %.4f (%.4f)" % (a["stores"]["VEGN"], b["stores"]["VEGN"], a["stores"]["VEGN_structural"], a["litterfall_N"]["VEGNLAB"], a["stores"]["dVEGN_dt"], b["stores"]["dVEGN_dt"]), "#e1d5e7")
arr(3.3, 7.0, 5.2, 6.9, "NINPUT %.3f (%.3f)\n[OUT; = bnf_asym]" % (a["inputs"]["NINPUT"], b["inputs"]["NINPUT"]), ty=7.45, w=3.0)
arr(9.2, 6.9, 11.8, 6.9, "NLOST %.3f (%.3f)\n= %.0f%% of NINPUT" % (a["losses"]["NLOST"], b["losses"]["NLOST"], 100 * a["fractions"]["NLOST_over_NINPUT"]), ty=7.45, w=2.6)
arr(7.2, 2.8, 7.2, 5.3, "net min %.3f (%.3f)\n[OUT NETNMIN]" % (a["netmin"]["net_annual"], b["netmin"]["net_annual"]), tx=6.2, w=1.6)
arr(9.2, 5.5, 11.2, 4.6, "inorganic uptake %.3f (%.3f)\nvascular %.3f, moss/lichen %.3f [DER UST+ULAB-UORG]" % (a["uptake"]["inorganic"], b["uptake"]["inorganic"], a["uptake"]["vascular_total"] - a["uptake"]["vascular_org"], a["uptake"]["nonvasc_total"]), tx=12.9, ty=5.7, w=1.7)
arr(9.2, 1.9, 11.4, 2.9, "organic uptake (NORG) %.3f (%.3f)\n[OUT NUPTAKEORG]; %.0f%% of total uptake %.3f" % (a["uptake"]["organic"], b["uptake"]["organic"], 100 * a["uptake"]["org_share_all"], a["uptake"]["total"]), tx=9.9, ty=3.5, w=3.4)
arr(11.8, 2.9, 9.2, 1.0, "litterfall N %.3f (%.3f) [DER: uptake - dVEG/dt;\nsoil side %.3f]; resorbed internally %.2f" % (a["litterfall_N"]["from_veg_side"], b["litterfall_N"]["from_veg_side"], a["litterfall_N"]["from_soil_side"], a["litterfall_N"]["resorbed_N_NRESORB"]), tx=12.9, ty=1.5, w=3.4, col="#2e7d32")
c = a["closure"]; ax.text(0.3, 4.2, "Closure (F1 sp 150-199, yearly):\nAVLN pool  max|res| %.0e g N yr-1\nORGN pool  max|res| %.0e\nwhole system (veg+ORGN+AVLN)\n   max|res| %.0e, mean %.0e\nF1 numbers; F0 in brackets above.\nAll fluxes g N m-2 yr-1." % (c["AVLN"]["maxabs"], c["ORGN_with_veg_litter"]["maxabs"], c["TOTAL_store"]["maxabs"], abs(c["TOTAL_store"]["mean"])), fontsize=8.5, va="top", bbox=dict(fc="#f5f5f5", ec="#999"))
fig.suptitle("Fig 120 (sec 63 NBUDGET): annual N budget of the sec 62 rebuilt-equilibrium sp200 runs, years 150-199: F1 (F0 in brackets)", fontsize=11); fig.tight_layout(); fig.savefig(O + "fig120_nbudget_diagram.png", dpi=125)
# ---------- fig 121: PFT bars, inferred numbers, observations
fig, ax = plt.subplots(1, 3, figsize=(18, 5.6)); PF = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; x = np.arange(7); tg = R["cfg"]["calib_targets_nup_pft"]
for j, (arm, r) in enumerate((("F1", a), ("F0", b))):
    xo = x + (j - 0.5) * 0.36; ax[0].bar(xo, r["uptake"]["pft_org"], 0.36, color="#2e7d32" if j == 0 else "#a5d6a7", label="organic (NORG) " + arm)
    ax[0].bar(xo, r["uptake"]["pft_inorg"], 0.36, bottom=r["uptake"]["pft_org"], color="#c62828" if j == 0 else "#ef9a9a", label="inorganic " + arm)
ax[0].scatter(x, tg, marker="_", s=400, color="k", zorder=5, label="calibration target (total uptake)"); ax[0].set_xticks(x); ax[0].set_xticklabels(PF); ax[0].set_ylabel("g N m-2 yr-1"); ax[0].legend(fontsize=7); ax[0].set_title("a. N uptake by PFT, org vs inorganic (sp 150-199); targets total 2.33", fontsize=9)
lab = ["NINPUT", "NLOST", "inorganic\nuptake", "organic\nuptake"]; ex = [0.59, 0.46, 0.07, None]; mod = [a["inputs"]["NINPUT"], a["losses"]["NLOST"], a["uptake"]["inorganic"], a["uptake"]["organic"]]
xx = np.arange(4); ax[1].bar(xx - 0.2, mod, 0.4, color="#1565c0", label="this audit (F1)")
ax[1].bar(xx[:3] + 0.2, ex[:3], 0.4, color="#ffb74d", label="Calibration-expert inferred"); ax[1].set_yscale("log"); ax[1].set_xticks(xx); ax[1].set_xticklabels(lab)
for i in range(4): ax[1].text(xx[i] - 0.2, mod[i] * 1.1, "%.3f" % mod[i], ha="center", fontsize=8)
for i in range(3): ax[1].text(xx[i] + 0.2, ex[i] * 1.1, "%.2f" % ex[i], ha="center", fontsize=8)
ax[1].set_title("b. inferred vs budget numbers (g N m-2 yr-1; org share: 0.965 = sedge+grass only, all-PFT 0.842)", fontsize=8.5); ax[1].legend(fontsize=8); ax[1].set_ylim(0.03, 4)
ax[2].bar([0], [a["inputs"]["NINPUT"]], 0.5, color="#1565c0"); ax[2].bar([1], [0.0], 0.5, color="#1565c0", alpha=0.6); ax[2].text(1, 0.01, "0", ha="center", fontsize=8)
ax[2].bar([2], [0.15], 0.5, yerr=[[0.05], [0.05]], color="#66bb6a", capsize=4); ax[2].bar([3], [0.105], 0.5, yerr=[[0.025], [0.025]], color="#a5d6a7", capsize=4); ax[2].bar([4], [a["losses"]["NLOST"]], 0.5, color="#c62828")
ax[2].set_xticks(range(5)); ax[2].set_xticklabels(["model NINPUT\n(all free-living,\nbnf_asym 0.6)", "model symbiotic\nBNF (bnf_const 0)", "Toolik N input\nobs 0.1-0.2", "Toolik BNF\nobs 0.08-0.13", "model NLOST"], fontsize=7.5)
ax[2].set_title("c. model N input and loss vs the Toolik observations cited (Shaver et al. 2014)", fontsize=9); ax[2].set_ylabel("g N m-2 yr-1")
ax[1].set_ylabel("g N m-2 yr-1 (log)"); fig.suptitle("Fig 121 (sec 63 NBUDGET): uptake by PFT, the Calibration-expert's inferred numbers, and the Toolik input observations", fontsize=10.5); fig.tight_layout(); fig.savefig(O + "fig121_nbudget_checks.png", dpi=125); print(os.listdir(O))
