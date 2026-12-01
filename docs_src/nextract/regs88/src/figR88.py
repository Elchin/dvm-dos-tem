#!/usr/bin/env python3
"""§88 figures: 172 A0 rerun with no-DON control (differences from control); 173 B1 screen (25 LHS x 60 yr); 174 B1 confirms (pr100 + eq2000). usage: figR88.py DATA_DIR OUT_DIR"""
import json, sys, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D, O = sys.argv[1:3]; a = json.load(open(f"{D}/dataN88_a0.json")); W = ["y1-100", "y101-200", "y201-300"]
col = {"C": "k", "L": "tab:blue", "H": "tab:red"}; lab = {"C": "no-DON control", "L": "sol 0.022", "H": "sol 0.060"}
fig, ax = plt.subplots(2, 3, figsize=(15, 8)); t = np.arange(len(a["C"]["series"]["NLOST"])) * 5 + 1
for k in "CLH":
    ax[0, 0].plot(t, a[k]["series"]["DONLOST"], c=col[k], label=lab[k]); ax[0, 1].plot(t, a[k]["series"]["ORGN"], c=col[k]); ax[0, 2].plot(t, a[k]["series"]["NPP"], c=col[k])
ax[0, 0].axhline(0.048, c="b", ls=":"); ax[0, 0].axhline(0.12, c="r", ls=":"); ax[0, 0].set_title("DONLOST g N m-2 yr-1 (dotted: 0.048, 0.12)", fontsize=9); ax[0, 0].legend(fontsize=7)
ax[0, 1].set_title("ORGN g N m-2", fontsize=9); ax[0, 2].set_title("NPP g C m-2 yr-1 (every 5th yr)", fontsize=9)
for q in ax[0]: q.set_xlabel("continuation year"); q.grid(alpha=.3)
i = np.arange(3); w = 0.38
def diff(k, key): return [a[k][x][key] - a["C"][x][key] for x in W]
for q, key, ttl in ((ax[1, 0], "soilC_drift", "soil C drift minus control, points of %/100 yr"), (ax[1, 1], "gain_over_input", "gain/NINPUT minus control")):
    q.bar(i - w / 2, diff("L", key), w, color=col["L"]); q.bar(i + w / 2, diff("H", key), w, color=col["H"]); q.set_xticks(i); q.set_xticklabels(W, fontsize=8); q.set_title(ttl, fontsize=9); q.grid(alpha=.3); q.axhline(0, c="k", lw=.8)
q = ax[1, 2]; nm = {k: a[k]["netmin"]["L1_5_output"] for k in "CLH"}; q.bar([0, 1, 2], [nm[k] for k in "CLH"], color=[col[k] for k in "CLH"]); q.set_xticks([0, 1, 2]); q.set_xticklabels([lab[k] for k in "CLH"], fontsize=8)
for j, k in enumerate("CLH"): q.text(j, nm[k] + 0.002, "%.4f" % nm[k] + ("" if k == "C" else " (%+.4f)" % (nm[k] - nm["C"])), ha="center", fontsize=8)
q.set_title("L1-5 net min, output (locked rule), y200-299 (target 0.42)", fontsize=9); q.grid(alpha=.3, axis="y")
fig.suptitle("Fig 172 (§88 item 3): A0 rerun, DON sol 0.022 and 0.060 vs the no-DON control, 300-yr eq continuations from the §86 F1 restart. Realised DON y201-300: %.4f / %.4f (targets 0.048 / 0.12)" % (a["L"]["y201-300"]["DON"], a["H"]["y201-300"]["DON"]), fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig172_a0_rerun_control.png", dpi=130); plt.close(fig)
# fig 173 B1 screen
R = json.load(open(f"{D}/dataN88_b1_screen.json")); rk = json.load(open(f"{D}/dataN88_b1_rank.json")); K = R["K"]; tg = [t for t in R if t != "K"]
bnf = np.array([R[t]["rec"]["bnf_asym"] for t in tg]); fnf = np.array([R[t]["rec"]["fnloss_factor"] for t in tg]); top = rk["top3"]
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
sc = ax[0, 0].scatter(fnf, [R[t]["DIN"] for t in tg], c=bnf, cmap="viridis", s=45); ax[0, 0].set_xscale("log"); ax[0, 0].set_yscale("log"); ax[0, 0].axhline(0.02, c="r", ls=":"); ax[0, 0].axhline(K["DIN"], c="k", ls="--", lw=.8)
ax[0, 0].set_xlabel("fnloss factor (x 0.01)"); ax[0, 0].set_title("DIN export (= NLOST - DON), dotted 0.02; dashed = control K", fontsize=9); plt.colorbar(sc, ax=ax[0, 0], label="bnf_asym")
for t in tg:
    o = R[t]; ax[0, 0].annotate(t[1:], (o["rec"]["fnloss_factor"], o["DIN"]), fontsize=6, xytext=(2, 2), textcoords="offset points")
ax[0, 1].scatter([R[t]["NINPUT"] for t in tg], [R[t]["NLOST"] for t in tg], c=np.log10(fnf), cmap="plasma", s=45); ax[0, 1].plot([0.1, 0.25], [0.1, 0.25], c="0.5", ls=":"); ax[0, 1].axhspan(0.05, 0.07, color="g", alpha=.15); ax[0, 1].axvspan(0.10, 0.20, color="g", alpha=.10)
ax[0, 1].set_xlabel("NINPUT"); ax[0, 1].set_ylabel("NLOST (DIN + DON)"); ax[0, 1].set_title("input vs total export (green = provisional bands); colour log10 fnloss factor; gain = distance below 1:1", fontsize=8)
ax[0, 2].scatter(fnf, [R[t]["AVLN"] for t in tg], c=bnf, cmap="viridis", s=45); ax[0, 2].scatter(fnf, [R[t]["AVLN_eq_est"] if R[t]["AVLN_eq_est"] else np.nan for t in tg], marker="x", c="r", s=25, label="first-order eq estimate"); ax[0, 2].set_xscale("log"); ax[0, 2].set_yscale("log"); ax[0, 2].axhline(K["AVLN"], c="k", ls="--", lw=.8); ax[0, 2].set_xlabel("fnloss factor"); ax[0, 2].set_title("AVLN column g N m-2 (dots yr 41-60; x = estimate if DIN leaching stays proportional to AVLN)", fontsize=8); ax[0, 2].legend(fontsize=7)
nmv = [R[t]["netmin"]["L1_5_output"] for t in tg]; ax[1, 0].scatter(range(len(tg)), nmv, c="tab:red", s=30, label="output"); ax[1, 0].scatter(range(len(tg)), [R[t]["netmin"]["L1_5_net_raw"] for t in tg], c="salmon", s=30, label="net_raw"); ax[1, 0].axhline(0.42, c="b", ls=":"); ax[1, 0].axhline(K["netmin"]["L1_5_output"], c="k", ls="--", lw=.8)
ax[1, 0].set_xticks(range(len(tg))); ax[1, 0].set_xticklabels([t[1:] for t in tg], fontsize=6); ax[1, 0].set_title("L1-5 net min (target 0.42 dotted; K dashed): flat across all 25", fontsize=9); ax[1, 0].legend(fontsize=7)
ax[1, 1].scatter([R[t]["netmin"]["l3_jul_raw"] for t in tg], [R[t]["netmin"]["l3_jul_post"] for t in tg], c=bnf, cmap="viridis", s=40); ax[1, 1].scatter([K["netmin"]["l3_jul_raw"]], [K["netmin"]["l3_jul_post"]], c="k", marker="s")
ax[1, 1].set_xlabel("layer 3 July net_raw g N m-2 yr-1"); ax[1, 1].set_ylabel("output after limiter"); ax[1, 1].set_title("layer 3, July limiter: raw about -0.05 to -0.06 -> +0.003 in every sample (K = square)", fontsize=8)
ax[1, 2].scatter([R[t]["GPP"] / K["GPP"] for t in tg], [R[t]["NPP"] / K["NPP"] for t in tg], c=bnf, cmap="viridis", s=40); ax[1, 2].axvspan(0.9, 1.1, color="g", alpha=.12); ax[1, 2].axhspan(0.9, 1.1, color="g", alpha=.12)
for t in tg:
    o = R[t]; ax[1, 2].annotate(t[1:], (o["GPP"] / K["GPP"], o["NPP"] / K["NPP"]), fontsize=6, xytext=(2, 2), textcoords="offset points")
ax[1, 2].set_xlabel("GPP / K"); ax[1, 2].set_ylabel("NPP / K"); ax[1, 2].set_title("GPP, NPP vs control (green +-10 %); all pass; ALD fails S06, S13 (-7, -6 cm)", fontsize=8)
for q in ax.ravel(): q.grid(alpha=.3)
fig.suptitle("Fig 173 (§88 item 2, B1 screen): 25 LHS x 60 yr (bnf_asym 0.10-0.25 x fnloss factor 0.005-1, DON on sol 0.022); window yr 41-60; PROVISIONAL targets; top 3 = " + ", ".join(top), fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig173_b1_screen.png", dpi=130); plt.close(fig)
if os.path.exists(f"{D}/dataN88_b1_confirm.json"):
    C = json.load(open(f"{D}/dataN88_b1_confirm.json")); fig, ax = plt.subplots(2, 3, figsize=(15, 8.5)); cc = {"CS11": "tab:blue", "CS12": "tab:green", "CS21": "tab:red"}
    for t, o in C.items():
        n = o["n_years"]; x = np.arange(len(o["series5"]["NLOST"])) * 5 + 1; lb = "%s bnf %.3f fn x%.4f" % (t[1:], o["rec"]["bnf_asym"], o["rec"]["fnloss_factor"])
        ax[0, 0].plot(x, o["series5"]["NLOST"], c=cc[t], label=lb); ax[0, 0].plot(x, o["series5"]["DONLOST"], c=cc[t], ls="--"); ax[0, 1].plot(x, o["series5"]["AVLN"], c=cc[t]); ax[0, 2].plot(x, o["series5"]["ORGN"], c=cc[t])
        w = o["windows"]; ks = list(w); ax[1, 0].plot([int(k.split("-")[1][:-0] or 0) if False else int(k[1:].split("-")[1]) for k in ks], [w[k]["soilC_drift"] for k in ks], "o-", c=cc[t]); ax[1, 1].plot([int(k[1:].split("-")[1]) for k in ks], [w[k]["gain_over_input"] for k in ks], "o-", c=cc[t]); ax[1, 2].plot(x, o["series5"]["NPP"], c=cc[t])
    ax[0, 0].set_title("NLOST (solid) and DON (dashed), g N m-2 yr-1 (every 5th yr)", fontsize=9); ax[0, 0].legend(fontsize=7); ax[0, 1].set_title("AVLN g N m-2", fontsize=9); ax[0, 2].set_title("ORGN g N m-2", fontsize=9)
    ax[1, 0].axhspan(-0.5, 0.5, color="g", alpha=.15); ax[1, 0].set_title("soil C drift %/100 yr per 100-yr window (gate +-0.5)", fontsize=9); ax[1, 1].axhline(0.05, c="g", ls=":"); ax[1, 1].set_title("gain/NINPUT per window (converged <= 0.05)", fontsize=9); ax[1, 2].set_title("NPP g C m-2 yr-1", fontsize=9)
    for q in ax.ravel(): q.grid(alpha=.3)
    for q in ax[1]: q.set_xlabel("window end (eq yr)")
    for q in ax[0]: q.set_xlabel("eq year")
    fig.suptitle("Fig 174 (§88 item 2, B1 confirms): pr100 + eq2000 from scratch, top 3 of the screen (PROVISIONAL targets)", fontsize=10); fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig174_b1_confirm.png", dpi=130); plt.close(fig)
