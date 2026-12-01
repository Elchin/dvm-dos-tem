import json, numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = os.path.expanduser("~/tem-dev/hg_t2/"); E = json.load(open(T + "dataN2/an62eq.json")); R = json.load(open(T + "dataN2/an62.json")); O = T + "dataN2/rebuild_figs/"; os.makedirs(O, exist_ok=True)
C = {"F1": "#d62728", "F0": "#1f77b4"}; LB = {"F1": "F1 layer_n_remap_fix 1", "F0": "F0 legacy (0)"}
rm = lambda a, k=20: np.convolve(np.asarray(a), np.ones(k) / k, mode="valid")
# ---- fig 118 eq trajectories
fig, ax = plt.subplots(2, 4, figsize=(19, 8)); ax = ax.ravel(); y = np.arange(1000)
for a in ("F1", "F0"):
    s = E[a]["series"]
    ax[0].plot(y, s["ORGN"], color=C[a], label=LB[a]); ax[1].plot(y[9:], rm(s["AVLN"], 10), color=C[a]); ax[2].plot(y[9:], rm(s["GPP"], 10), color=C[a]); ax[3].plot(y[19:], rm(s["NET"]), color=C[a])
    ax[4].plot(y, np.array(s["SOC"]) / 1e3, color=C[a]); ax[5].plot(y, s["SH"], color=C[a], ls="-", label="SHLWC" if a == "F1" else None); ax[5].plot(y, np.array(s["DE"]) / 5, color=C[a], ls="--", label="DEEPC/5" if a == "F1" else None)
    for i, ls in zip((0, 1, 2, 3), (":", "-", "--", "-.")): ax[6].plot(y[9:], rm(s["CN"][i], 10), color=C[a], ls=ls, label="L%d" % (i + 1) if a == "F1" else None)
    ax[7].plot(y[1:], np.cumsum(np.array(s["NIN"]) - np.array(s["NLO"]))[1:] - 0, color=C[a])
for i, t in enumerate(["a. total ORGN (g N m-2)", "b. AVLN (10-yr mean)", "c. GPP (10-yr mean)", "d. net N min (20-yr mean)", "e. SOC (layered pools) kg C", "f. SHLWC / DEEPC/5", "g. layer C:N L1-L4 (10-yr mean); L1 dotted, L2 solid, L3 dashed, L4 dash-dot", "h. cumulative NINPUT-NLOST"]):
    ax[i].set_title(t, fontsize=8); ax[i].axvline(700, color="#999", lw=0.6, ls=":"); ax[i].set_xlabel("eq year")
ax[0].legend(fontsize=7); ax[5].legend(fontsize=7); ax[6].legend(fontsize=6, ncol=4); ax[6].set_yscale("log"); ax[6].set_ylim(20, 400)
fig.suptitle("Fig 118 (sec 62 REBUILD): the two eq builds, pr100+eq1000, s53 B config, fresh restarts; dotted line = start of the 300-yr convergence window", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig118_rebuild_eq.png", dpi=120)
# ---- fig 119 convergence gates + sp200 scoring
fig, ax = plt.subplots(1, 4, figsize=(20, 5.2))
g = E["F1"]["gates"]; names = list(g.keys()); x = np.arange(len(names))
thr = {"ORGN_slope": 0.012, "ORGN_balance": 0.05, "SHLWC": 0.03, "DEEPC": 0.03, "MINEC": 0.03, "CN_L1": 0.03, "CN_L2": 0.03, "CN_L3": 0.03, "CN_L4": 0.06, "fibric_spread": 1.3, "net_blocks15pct": 15, "net_slope_le_1sd": 1, "GPP_alive": 100, "N_resid_1e-4": 1e-4}
for j, a in enumerate(("F1", "F0")):
    v = []
    for k in names:
        val = E[a]["gates"][k]["value"]; val = val[0] if isinstance(val, list) else val
        v.append(abs(val) / thr[k] if k != "GPP_alive" else thr[k] / val)
    ax[0].bar(x + (j - 0.5) * 0.4, v, 0.4, color=C[a], label=LB[a])
ax[0].axhline(1, color="k", lw=0.8); ax[0].set_yscale("log"); ax[0].set_xticks(x); ax[0].set_xticklabels(names, rotation=70, fontsize=7); ax[0].legend(fontsize=7); ax[0].set_title("a. s61 convergence gates: value / threshold (>1 fails; GPP: 100/GPP)", fontsize=8)
keys = [("base53B", "s53 B (old eq)", "#888"), ("remB", "s60 B (old eq, fix 1)", "#ff9896"), ("F0", "F0 rebuilt legacy", C["F0"]), ("F1", "F1 rebuilt fix 1", C["F1"])]
for j, (k, lb, c) in enumerate(keys[1:]):
    cn = [R["layers"][k][str(i)]["CN_mean"] for i in range(1, 5)]; ax[1].bar(np.arange(4) + (j - 1) * 0.27, cn, 0.27, color=c, label=lb)
ax[1].set_yscale("log"); ax[1].set_xticks(range(4)); ax[1].set_xticklabels(["L1", "L2", "L3", "L4"]); ax[1].set_title("b. layer C:N, sp years 150-199", fontsize=8); ax[1].legend(fontsize=7); ax[1].axhline(72, color="k", ls=":", lw=0.6)
for j, (k, lb, c) in enumerate(keys): ax[2].bar(j, R[k]["net_annual"], color=c); ax[2].text(j, R[k]["net_annual"] + 0.004, "%.3f" % R[k]["net_annual"], ha="center", fontsize=7)
ax[2].axhspan(0.36, 0.64, color="#2ca02c", alpha=0.15); ax[2].text(0.0, 0.5, "s56 first-order 0.36-0.64", fontsize=7); ax[2].set_xticks(range(4)); ax[2].set_xticklabels([k[1] for k in keys], rotation=20, fontsize=7); ax[2].set_ylim(0, 0.7); ax[2].set_title("c. net N min g N m-2 yr-1 (yr 150-199)", fontsize=8)
ax[3].axis("off"); rows = [("", "s53B", "s60B", "F0", "F1")]
f = lambda k, a, n=3: "%.*f" % (n, R[k][a]); lay = lambda k, i: "%.0f" % R["layers"][k][str(i)]["CN_mean"] if k in R["layers"] else "-"
for lb, fn in (("net min", lambda k: f(k, "net_annual")), ("net May-Oct", lambda k: f(k, "net_thaw_May_Oct")), ("org share", lambda k: f(k, "org_share_gram")), ("CN L1/L2/L3/L4", lambda k: "/".join(lay(k, i) for i in range(1, 5))), ("AVLN", lambda k: f(k, "AVLN")), ("NLOST", lambda k: f(k, "NLOST")), ("NPP", lambda k: f(k, "NPP", 1)), ("GPP", lambda k: f(k, "GPP", 1)), ("sphag NPP", lambda k: "%.2f" % R[k]["NPP_pft"][6]), ("SOC drift", lambda k: f(k, "SOC_drift", 1)), ("ORGN", lambda k: f(k, "ORGN", 0))):
    rows.append((lb,) + tuple(fn(k) for k, _, _ in keys))
tb = ax[3].table(cellText=rows, loc="center", cellLoc="center"); tb.auto_set_font_size(False); tb.set_fontsize(7); tb.scale(1, 1.35); ax[3].set_title("d. sp200 scores", fontsize=8)
fig.suptitle("Fig 119 (sec 62 REBUILD): convergence gates of the two rebuilt equilibria and sp200 scoring vs s53 B / s60", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig119_rebuild_scores.png", dpi=120); print(os.listdir(O))
