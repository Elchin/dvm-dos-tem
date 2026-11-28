import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, os
T = "/home/ejafarov/tem-dev/hg_t2/"; R = json.load(open(T + "dataN2/an60.json")); O = T + "dataN2/remap_figs/"; os.makedirs(O, exist_ok=True)
cA, cB, cE = "#1f77b4", "#d62728", "#888888"; Ly = R["layers"]; G = R["restart_geom"]
# ---- fig114 C:N by layer
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6)); x = np.arange(4); w = 0.26
eq = [43.36, 232.08, 46.88, 21.34]
ax[0].bar(x - w, eq, w, color=cE, label="eq restart (yr 0 input)"); ax[0].bar(x, [Ly["A"][str(i)]["CN_mean"] for i in (1, 2, 3, 4)], w, color=cA, label="A: remap_fix 0 (yr 150-199)")
ax[0].bar(x + w, [Ly["B"][str(i)]["CN_mean"] for i in (1, 2, 3, 4)], w, color=cB, label="B: remap_fix 1 (yr 150-199)")
ax[0].scatter([1, 2], [R["ref"]["s59_CN_star_L2"], R["ref"]["s59_CN_star_L3"]], marker="*", s=220, color="k", zorder=5, label="sec 59 first-order counterfactual (L2 59, L3 126)")
ax[0].axhline(72, color="k", ls=":", lw=0.8); ax[0].set_yscale("log"); ax[0].set_xticks(x); ax[0].set_xticklabels(["L1", "L2", "L3", "L4 (humic)"]); ax[0].set_ylabel("bulk C:N [EXACT, layered yearly SOM+ORGN]"); ax[0].legend(fontsize=6.5); ax[0].set_title("a. layer C:N", fontsize=9)
for i, c_ in zip((1, 2, 3, 4), ("#2ca02c", "#9467bd", "#ff7f0e", "#8c564b")):
    for k, ls_ in (("A", "-"), ("B", "--")):
        Lr = Ly[k][str(i)]; cn = np.array(Lr["C_series"]) / np.maximum(np.array(Lr["N_series"]), 1e-9); ax[1].plot(cn, ls_, color=c_, label="L%d %s" % (i, k) if True else None)
ax[1].set_yscale("log"); ax[1].set_xlabel("sp year"); ax[1].set_ylabel("C:N"); ax[1].legend(fontsize=6, ncol=2); ax[1].set_title("b. C:N by layer through the run (solid A, dashed B)", fontsize=9)
for k, off, c_ in (("A", -0.2, cA), ("B", 0.2, cB)):
    ax[2].bar(np.arange(4) + off, [Ly[k][str(i)]["N_mean"] for i in (1, 2, 3, 4)], 0.4, color=c_, label=k)
ax[2].bar(np.arange(4) - 0.0, [24.92, 5.36, 23.24, 114.45], 0.12, color=cE, label="eq")
ax[2].set_xticks(range(4)); ax[2].set_xticklabels(["L1", "L2", "L3", "L4"]); ax[2].set_ylabel("g N m$^{-2}$ (ORGN)"); ax[2].set_yscale("log"); ax[2].legend(fontsize=7); ax[2].set_title("c. layer organic N (yr 150-199 mean)", fontsize=9)
fig.suptitle("Fig 114 (sec 60 REMAP): with N following C the fibric stack sits at the stack-mean C:N (~64) from the first January", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig114_remap_cn.png", dpi=130); plt.close(fig)
# ---- fig115 net min
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6)); nm = {"s53 B (RHF_A)": R["base53B"], "A": R["A"], "B": R["B"]}
xs = np.arange(3); ax[0].bar(xs - 0.2, [v["net_annual"] for v in nm.values()], 0.4, color=[cE, cA, cB], label="annual"); ax[0].bar(xs + 0.2, [v["net_thaw_May_Oct"] for v in nm.values()], 0.4, color=[cE, cA, cB], alpha=0.5, hatch="//", label="May-Oct")
ax[0].axhspan(0.3, 0.9, color="g", alpha=0.08); ax[0].axhline(0.42, color="g", ls="--", lw=1); ax[0].axhspan(0.36, 0.64, xmin=0.0, xmax=1, color="orange", alpha=0.12)
ax[0].text(2.45, 0.43, "target 0.42 (band 0.3-0.9 green; sec 56 first-order 0.36-0.64 orange)", fontsize=6.5, ha="right", va="bottom"); ax[0].set_ylim(0, 0.7); ax[0].set_xticks(xs); ax[0].set_xticklabels(list(nm)); ax[0].set_ylabel("g N m$^{-2}$ yr$^{-1}$ (yr 150-199)"); ax[0].legend(fontsize=7); ax[0].set_title("a. net N mineralisation", fontsize=9)
for k, off, c_ in (("A", -0.2, cA), ("B", 0.2, cB)):
    ax[1].bar(np.arange(5) + off, R[k]["net_layer_annual_all"][1:6], 0.4, color=c_, label=k)
ax[1].set_xticks(range(5)); ax[1].set_xticklabels(["L1", "L2", "L3", "L4", "L5"]); ax[1].set_ylabel("g N m$^{-2}$ yr$^{-1}$ [EXACT layered]"); ax[1].legend(fontsize=7); ax[1].set_title("b. layered net min", fontsize=9)
for k, c_ in (("A", cA), ("B", cB)):
    s = R[k]["series"]; ax[2].plot(s["net"], color=c_, label="net min " + k); ax[2].plot(np.array(s["AVLN"]) * 0.5, color=c_, ls=":", label="AVLN x0.5 " + k)
ax[2].set_xlabel("sp year"); ax[2].set_ylabel("g N m$^{-2}$ (yr$^{-1}$)"); ax[2].legend(fontsize=7); ax[2].set_title("c. series (the first 5 years carry the N redistribution transient)", fontsize=9)
fig.suptitle("Fig 115 (sec 60 REMAP): net mineralisation +25 % (0.202 -> 0.253); A reproduces sec 53 B bit-for-bit", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig115_remap_netmin.png", dpi=130); plt.close(fig)
# ---- fig116 relative changes
a, b = R["A"], R["B"]
items = [("NPP total", a["NPP"], b["NPP"]), ("NPP Sedge", a["NPP_pft"][1], b["NPP_pft"][1]), ("NPP Grass", a["NPP_pft"][2], b["NPP_pft"][2]), ("NPP Forb", a["NPP_pft"][3], b["NPP_pft"][3]), ("NPP Sphagnum", a["NPP_pft"][6], b["NPP_pft"][6]),
         ("GPP", a["GPP"], b["GPP"]), ("N uptake total", a["uptake"], b["uptake"]), ("uptake Sedge", a["uptake_pft"][1], b["uptake_pft"][1]), ("uptake Sphagnum", a["uptake_pft"][6], b["uptake_pft"][6]),
         ("net min annual", a["net_annual"], b["net_annual"]), ("AVLN", a["AVLN"], b["AVLN"]), ("NLOST (leaching)", a["NLOST"], b["NLOST"]), ("ORGN total", a["ORGN"], b["ORGN"]), ("SOC", a["SOC"], b["SOC"]), ("RH som", a["rh_som"], b["rh_som"])]
rel = [100 * (v1 / v0 - 1) for _, v0, v1 in items]
fig, ax = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw=dict(width_ratios=[1.3, 1]))
ax[0].barh(range(len(items)), rel, color=["#d62728" if r_ > 0 else "#1f77b4" for r_ in rel]); ax[0].set_yticks(range(len(items))); ax[0].set_yticklabels([n for n, _, _ in items], fontsize=8); ax[0].invert_yaxis(); ax[0].axvline(0, color="k", lw=0.6)
for i, r_ in enumerate(rel): ax[0].text(r_, i, " %.1f%%" % r_, va="center", fontsize=7)
ax[0].set_xlabel("B (remap_fix 1) vs A (remap_fix 0), % change, yr 150-199 means"); ax[0].set_title("a. relative change", fontsize=9)
rows = [["", "A", "B"], ["org share (vasc.)", "%.3f" % a["org_share_gram"], "%.3f" % b["org_share_gram"]], ["SOC drift g C/yr", "%.2f" % a["SOC_drift"], "%.2f" % b["SOC_drift"]], ["C resid max", "%.3f" % a["C_resid_max"], "%.3f" % b["C_resid_max"]], ["N resid max", "%.1e" % a["N_resid_max"], "%.1e" % b["N_resid_max"]],
        ["veg give-ups (7 PFT)", str(a["summary"][0]), str(b["summary"][0])], ["soil safetynet ev.", str(a["summary"][1]), str(b["summary"][1])], ["integrator give-ups", str(a["summary"][2]), str(b["summary"][2])], ["net min thaw", "%.3f" % a["net_thaw_May_Oct"], "%.3f" % b["net_thaw_May_Oct"]], ["NLOST", "%.3f" % a["NLOST"], "%.3f" % b["NLOST"]]]
ax[1].axis("off"); t = ax[1].table(cellText=rows, loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.4); ax[1].set_title("b. gates and scores", fontsize=9)
fig.suptitle("Fig 116 (sec 60 REMAP): score summary, B vs A", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig116_remap_scores.png", dpi=130); plt.close(fig)
print(os.listdir(O)); print([(n, round(r_, 2)) for (n, _, _), r_ in zip(items, rel)])
