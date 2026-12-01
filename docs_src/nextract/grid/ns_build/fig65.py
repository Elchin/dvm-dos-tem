import json, numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an65.json")); E = json.load(open(T + "dataN2/an65eq.json")); O = T + "dataN2/rebuild_figs/"; os.makedirs(O, exist_ok=True)
A = R["arms"]; TG = np.array(R["targets"]); L = {"B1": 1.0, "B2": 0.6, "B3": 0.35, "B4": 0.2, "B5": 1.0, "B6": 0.6, "B7": 0.35, "B8": 0.2}; arms = [k for k in A if k != "F1"]
off = [k for k in arms if k in ("B1", "B2", "B3", "B4")]; on = [k for k in arms if k in ("B5", "B6", "B7", "B8")]; F = A["F1"]
col = {"off": "#1565c0", "on": "#c62828"}
def lines(ax, key, fn=None):
    fn = fn or (lambda d, k: d[key])
    for grp, ks, mk in (("off", off, "o"), ("on", on, "s")):
        if ks: xs = [L[k] for k in ks]; ys = [fn(A[k], k) for k in ks]; o = np.argsort(xs); ax.plot(np.array(xs)[o], np.array(ys)[o], mk + "-", color=col[grp], label="moss " + grp.upper(), lw=2, ms=8)
fig, ax = plt.subplots(2, 3, figsize=(19, 10.2))
a = ax[0, 0]; lines(a, "net_min"); a.axhspan(0.3, 0.9, color="g", alpha=0.12, label="gate band 0.3-0.9"); a.axhline(0.42, color="k", ls="--", label="target 0.42"); a.axhline(F["net_min"], color="gray", ls=":", label="F1 (NIN 0.6) %.3f" % F["net_min"]); a.set_xscale("log"); a.minorticks_off(); a.invert_xaxis()
a.set_xlabel("NORG access scale L (a_p x L)"); a.set_ylabel("net min (g N m-2 yr-1), sp years 150-199"); a.set_title("(a) PRIMARY score: net min", fontsize=10); a.legend(fontsize=8); a.set_ylim(0, 0.95); a.set_xticks([1, 0.6, 0.35, 0.2]); a.set_xticklabels(["1.0", "0.6", "0.35", "0.20"])
a = ax[0, 1]; xs = np.arange(len(arms) + 1); names = ["F1"] + arms; d1 = [F["eq"]["dORGN_dt"]] + [A[k]["eq"]["dORGN_dt"] for k in arms]; d2 = [F["eq"]["NIN_minus_NLOST"]] + [A[k]["eq"]["NIN_minus_NLOST"] for k in arms]
a.bar(xs - 0.2, d1, 0.4, color="#6a1b9a", label="dORGN/dt (eq last 300 yr)"); a.bar(xs + 0.2, d2, 0.4, color="#ef6c00", label="NINPUT - NLOST"); a.axhspan(-0.02, 0.02, color="g", alpha=0.2, label="gate +-0.02"); a.set_xticks(xs); a.set_xticklabels(names); a.set_ylabel("g N m-2 yr-1"); a.legend(fontsize=8); a.set_title("(b) eq convergence of the N pool (F1 off scale, 0.13)", fontsize=10); a.set_ylim(-0.05, 0.16)
a = ax[0, 2]
for i, (n, lab) in enumerate((("Lichen", 4), ("Feather", 5), ("Sphag", 6))):
    for j, k in enumerate(["F1"] + arms): a.plot(j + (i - 1) * 0.22, A[k]["moss_ratio"][i], "o", color=["#8d6e63", "#2e7d32", "#1565c0"][i], ms=9, label=n if j == 0 else None)
a.axhspan(0.5, 2, color="g", alpha=0.15, label="within x2"); a.set_yscale("log"); a.set_xticks(range(len(arms) + 1)); a.set_xticklabels(names); a.set_ylabel("uptake / target (0.010, 0.033, 0.012)"); a.legend(fontsize=8); a.set_title("(c) moss/lichen N uptake vs targets", fontsize=10)
a = ax[1, 0]; lines(a, "AVLN"); a.axhspan(0.336, 0.624, color="g", alpha=0.12, label="0.48 +-30%"); a.axhline(F["AVLN"], color="gray", ls=":", label="F1"); a.set_xscale("log"); a.minorticks_off(); a.invert_xaxis(); a.set_xticks([1, 0.6, 0.35, 0.2]); a.set_xticklabels(["1.0", "0.6", "0.35", "0.20"]); a.set_xlabel("NORG access scale L"); a.set_ylabel("AVLN (g N m-2)"); a.legend(fontsize=8); a.set_title("(d) AVLN (predicted 0.60 / 0.43 / 0.15 for moss ON at L 1 / 0.6 / 0.35)", fontsize=9); a.set_ylim(0, 0.7)
a = ax[1, 1]; lines(a, "org_share_eco"); a.axhline(0.82, color="k", ls="--", label="0.82 check"); a.axhline(F["org_share_eco"], color="gray", ls=":", label="F1 %.3f" % F["org_share_eco"]); a.set_xscale("log"); a.minorticks_off(); a.invert_xaxis(); a.set_xticks([1, 0.6, 0.35, 0.2]); a.set_xticklabels(["1.0", "0.6", "0.35", "0.20"]); a.set_xlabel("NORG access scale L"); a.set_ylabel("organic share of plant N uptake"); a.legend(fontsize=8); a.set_title("(e) ecosystem organic share", fontsize=10)
a = ax[1, 2]; PF = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; bot = np.zeros(len(arms) + 1); cm = plt.cm.tab10
for i in range(7): v = np.array([F["pft_total"][i]] + [A[k]["pft_total"][i] for k in arms]); a.bar(range(len(arms) + 1), v, bottom=bot, color=cm(i), label=PF[i]); bot += v
a.axhline(2.275 + TG[4:].sum(), color="k", ls="--", label="target all PFT (2.33)"); a.set_xticks(range(len(arms) + 1)); a.set_xticklabels(names); a.set_ylabel("plant N uptake (g N m-2 yr-1)"); a.legend(fontsize=7, ncol=2); a.set_title("(f) uptake by PFT (vascular gate 2.275 +-35%)", fontsize=10)
fig.suptitle("Fig 123 (sec 65 GRID): revised core grid, bnf_asym 0.15, fnloss 0.0041; moss targets OFF/ON x NORG scale L; sp years 150-199 vs F1", fontsize=11); fig.tight_layout(); fig.savefig(O + "fig123_grid_scores.png", dpi=115)
# fig 124: eq trajectories
fig, ax = plt.subplots(2, 3, figsize=(19, 9)); ek = ["RBLD_F1"] + ["GRID_" + k for k in arms]; cc = {"RBLD_F1": "k", "GRID_B1": "#0d47a1", "GRID_B2": "#1976d2", "GRID_B3": "#64b5f6", "GRID_B4": "#bbdefb", "GRID_B5": "#b71c1c", "GRID_B6": "#e53935", "GRID_B7": "#ef9a9a", "GRID_B8": "#ff8a65"}
for a, key, ttl in ((ax[0, 0], "ORGN", "ORGN (g N m-2)"), (ax[0, 1], "NET", "net min (yearly, g N m-2 yr-1)"), (ax[0, 2], "AVLN", "AVLN (g N m-2)"), (ax[1, 0], "GPP", "GPP"), (ax[1, 1], "NIN", "NINPUT"), (ax[1, 2], "NLO", "NLOST")):
    for k in ek:
        s = np.asarray(E[k]["series"][key], float); y = np.arange(len(s)); w = 25; sm = np.convolve(np.nan_to_num(s), np.ones(w) / w, "valid"); a.plot(y[w - 1:] , sm, color=cc[k], label=k.replace("GRID_", "").replace("RBLD_", ""), lw=1.4)
    a.set_title(ttl + " (25-yr running mean)", fontsize=10); a.set_xlabel("eq year")
ax[0, 0].legend(fontsize=8, ncol=3); ax[0, 1].set_ylim(0, 0.45)
fig.suptitle("Fig 124 (sec 65 GRID): equilibrium trajectories of the builds (pr100 + eq1000), F1 for reference", fontsize=11); fig.tight_layout(); fig.savefig(O + "fig124_grid_eq.png", dpi=110)
