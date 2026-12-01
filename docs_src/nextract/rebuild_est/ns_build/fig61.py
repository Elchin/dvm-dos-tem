import json, numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an61.json")); O = T + "dataN2/rebuild_figs/"; os.makedirs(O, exist_ok=True)
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
# a. s per year by source
tc = R["tc_s_per_year"]; x0 = np.zeros(len(tc)); ax[0].scatter(np.full(len(tc), 0) + np.linspace(-0.15, 0.15, len(tc)), list(tc.values()), color="#1f77b4", label="TC_*_A pr100+eq1000 (10 runs, wall/1100)")
ax[0].scatter([0.0], [tc["TC_b4f1_A"]], color="k", marker="D", zorder=5, label="TC_b4f1_A (built the legacy restart-eq)")
sp = R["n2_sp200_wall_s"]; ax[0].scatter(np.linspace(0.85, 1.15, len(sp)), [v / 200 for v in sp.values()], color="#2ca02c", label="N2 sp200 runs (TFD_B, RHF_A/B, REMAP_A/B, MICB_B)")
ax[0].scatter([2], [0.2645], color="#d62728", marker="s", label="kit stage 1 (pr100+eq1000+sp200, instrumented)"); ax[0].scatter([2.2], [0.265], color="#ff7f0e", marker="s", label="kit marginal eq-year (2000 vs 1000)")
for k, c in (("low", "#aaa"), ("central", "k"), ("high", "#aaa")): ax[0].axhline(R["per_year_s"][k], ls="--" if k != "central" else "-", color=c, lw=0.8)
ax[0].text(2.45, R["per_year_s"]["central"], "central 0.204", fontsize=7, va="bottom", ha="right"); ax[0].text(2.45, R["per_year_s"]["low"], "low 0.15", fontsize=7, va="top", ha="right"); ax[0].text(2.45, R["per_year_s"]["high"], "high 0.2645", fontsize=7, va="bottom", ha="right")
ax[0].set_xticks([0, 1, 2]); ax[0].set_xticklabels(["TC pr+eq", "N2 sp", "kit"]); ax[0].set_ylim(0.08, 0.32); ax[0].set_ylabel("wall s per model year (1 core)"); ax[0].legend(fontsize=6, loc="lower left"); ax[0].set_title("a. measured cost per year", fontsize=9)
# b. options
ks = list(R["options"]); ce = [R["options"][k]["central_core_h"] for k in ks]; lo = [R["options"][k]["low_core_h"] for k in ks]; hi = [R["options"][k]["high_core_h"] for k in ks]
xs = np.arange(len(ks)); ax[1].bar(xs, ce, 0.5, color="#9467bd", yerr=[np.array(ce) - lo, np.array(hi) - ce], capsize=4)
for i, k in enumerate(ks): ax[1].plot([i - 0.3, i + 0.3], [R["options"][k]["cap"]] * 2, color="r", lw=2); ax[1].text(i, R["options"][k]["cap"], " cap %.2f" % R["options"][k]["cap"], fontsize=7, va="bottom", ha="center", color="r"); ax[1].text(i, ce[i] / 2, "%.3f" % ce[i], fontsize=7, ha="center", color="w")
ax[1].set_xticks(xs); ax[1].set_xticklabels(["R: 2 builds\n+2 sp200", "C1: fix1 build\n+sp200", "C2: eq500\n+sp200", "X: eq2000\n+sp200"], fontsize=7); ax[1].set_ylabel("core-h (central, range low-high)"); ax[1].set_title("b. total estimate and proposed cap", fontsize=9)
# c. original eq trajectory
E = R["orig_eq"]; g = np.array(E["GPP"]["series"]); o = np.array(E["ORGN"]["series"]); nm = np.array(E["NETNMIN"]["series"]); k = 20
rm = lambda a: np.convolve(a, np.ones(k) / k, mode="valid"); yr = np.arange(len(rm(g))) + k // 2
ax[2].plot(yr, rm(g), color="#2ca02c", label="GPP (20-yr mean)"); ax[2].plot(yr, rm(nm) * 300, color="#1f77b4", label="net min x300"); ax[2].set_ylabel("GPP g C / net min x300"); ax2 = ax[2].twinx(); ax2.plot(np.arange(len(o)), o, color="#d62728", label="ORGN"); ax2.set_ylabel("ORGN g N", color="#d62728")
ax[2].set_xlabel("eq year"); ax[2].legend(fontsize=7, loc="upper left"); ax[2].set_title("c. original eq (TC_b4f1_A = legacy restart): not converged at 1000 yr", fontsize=9)
fig.suptitle("Fig 117 (sec 61 REBUILD_EST): cost of an equilibrium rebuild from existing timings (no runs)", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig117_rebuild_cost.png", dpi=130); print(os.listdir(O))
