import json, numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an64.json")); O = T + "dataN2/rebuild_figs/"; os.makedirs(O, exist_ok=True)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.8)); c0 = R["c_central"]; clo, chi = R["c_range"]
# (a) fnloss coupling: AVLN* = NIN/(c fnloss) closed balance
f = np.linspace(0.001, 0.012, 200)
for nin, col in ((0.10, "#1565c0"), (0.15, "#2e7d32"), (0.25, "#c62828")):
    ax[0].plot(f, nin / (c0 * f), color=col, lw=2, label=f"NIN {nin:.2f} (c={c0:.0f})"); ax[0].fill_between(f, nin / (chi * f), nin / (clo * f), color=col, alpha=0.15)
    t = R["fnloss_closed"][str(nin)]; ax[0].plot([t["fnloss"]], [0.48], "o", color=col, ms=8); ax[0].annotate("%.4f" % t["fnloss"], (t["fnloss"], 0.48), (t["fnloss"] + 0.0004, 0.48 + (0.05 if nin != 0.25 else -0.07)), color=col, fontsize=10)
ax[0].axhspan(0.336, 0.624, color="gray", alpha=0.15); ax[0].axhline(0.48, color="k", ls=":"); ax[0].axvline(0.01, color="k", ls="--", lw=1); ax[0].text(0.0102, 0.97, "now fnloss 0.01", rotation=90, fontsize=9, va="top")
ax[0].set_ylim(0, 1.0); ax[0].set_xlabel("fnloss (cmt_bgcsoil.txt, CMT06)"); ax[0].set_ylabel("equilibrium AVLN (g N m-2)  [closed: NIN = NLOST]"); ax[0].legend(loc="upper right", fontsize=9)
ax[0].set_title("(a) coupled fnloss for AVLN 0.48 (band 0.34-0.62 gray); linear below the monthly-cap regime", fontsize=10)
# (b) arms: first-order inorganic uptake vs net min
names = list(R["arms"]); lab = [n.replace("m", "moss x").replace("_L", "\nNORG x") for n in names]; x = np.arange(len(names))
vi = [R["arms"][n]["vasc_inorg"] for n in names]; mi = [R["arms"][n]["moss_inorg"] for n in names]
ax[1].bar(x, vi, color="#ef9a9a", label="vascular inorganic"); ax[1].bar(x, mi, bottom=vi, color="#c62828", label="moss/lichen inorganic (3 PFTs)")
net = R["NET_F1_eq_sp"]; ax[1].axhspan(net - 0.02, net + 0.02, color="#1565c0", alpha=0.25, label="F1 net min 0.20 +-0.02 (closure band)"); ax[1].axhline(0.42, color="k", ls="--", label="expert net-min target 0.42")
for i, n in enumerate(names): ax[1].text(i, vi[i] + mi[i] + 0.01, "dORGN/dt\n%+.2f" % R["arms"][n]["dORGN_dt_if_NET_0p20"], ha="center", fontsize=8.5)
ax[1].set_xticks(x); ax[1].set_xticklabels([l.replace("moss x1.0", "moss 1").replace("moss x0.3", "moss 0.3").replace("NORG x", "NORG ") for l in lab], fontsize=8.5); ax[1].set_ylim(0, 0.78); ax[1].set_ylabel("g N m-2 yr-1"); ax[1].legend(fontsize=8.5, loc="upper left")
ax[1].set_title("(b) first-order inorganic uptake per arm vs net min (closure needs Uinorg = NET)", fontsize=10)
# (c) cost
C = R["cost"]; lbl = ["core grid\n6 builds+6 sp200", "follow-ups\n4+4", "both\n10+10"]; k = ["core", "follow", "both"]; cap = [C["cap_core"], C["cap_follow"], C["cap_both"]]
for i, kk in enumerate(k):
    lo, ce, hi = C[kk]; ax[2].bar(i, ce, color="#90caf9", width=0.5); ax[2].errorbar(i, ce, yerr=[[ce - lo], [hi - ce]], color="k", capsize=6); ax[2].plot([i - 0.32, i + 0.32], [cap[i]] * 2, color="r", lw=3)
    ax[2].text(i, hi + 0.015, "%.3f (%.3f-%.3f)\ncap %.2f" % (ce, lo, hi, cap[i]), ha="center", fontsize=9)
ax[2].set_xticks(range(3)); ax[2].set_xticklabels(lbl); ax[2].set_ylim(0, 0.85); ax[2].set_ylabel("core-h"); ax[2].set_title("(c) cost from sec 62 timings (144 s/build, 32 s/sp200); red = proposed cap", fontsize=10)
fig.suptitle("Fig 122 (sec 64 GRIDPLAN): fnloss coupling, first-order arm uptake split and cost of the 6-arm core grid + follow-ups (offline, 0 core-h)", fontsize=11); fig.tight_layout(); fig.savefig(O + "fig122_gridplan.png", dpi=120)
