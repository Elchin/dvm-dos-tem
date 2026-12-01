#!/usr/bin/env python3
"""§87 figures: 170 A0 DON calibration (two arms vs no-DON reference); 171 why mode-1 score is about 2x net_raw (limiter, by layer and month)."""
import json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D, O = sys.argv[1:3]; a = json.load(open(f"{D}/dataN87_a0.json")); x = json.load(open(f"{D}/dataN87_x.json")); ref = a["ref_mode1_noDON_y901-1000"]
W = ["y1-100", "y101-200", "y201-300"]; col = {"L": "tab:blue", "H": "tab:red"}; lab = {"L": "sol 0.020 (target DON 0.048)", "H": "sol 0.048 (target DON 0.12)"}
fig, ax = plt.subplots(2, 3, figsize=(15, 8)); t = np.arange(len(a["L"]["series"]["NLOST"])) * 5 + 1
for k in "LH":
    ax[0, 0].plot(t, a[k]["series"]["DONLOST"], c=col[k], label=lab[k]); ax[0, 1].plot(t, a[k]["series"]["ORGN"], c=col[k]); ax[0, 2].plot(t, a[k]["series"]["NPP"], c=col[k])
ax[0, 0].axhline(0.048, c="b", ls=":"); ax[0, 0].axhline(0.12, c="r", ls=":"); ax[0, 0].set_title("DONLOST, g N m-2 yr-1 (every 5th yr; dotted = targets)", fontsize=9); ax[0, 0].legend(fontsize=7)
ax[0, 1].axhline(a["L"]["series"]["ORGN"][0], c="0.6", ls=":"); ax[0, 1].set_title("ORGN, g N m-2 (start dotted)", fontsize=9); ax[0, 2].set_title("NPP, g C m-2 yr-1", fontsize=9)
for q in ax[0]: q.set_xlabel("continuation year"); q.grid(alpha=.3)
i = np.arange(3); w = 0.38
for q, key, ttl, rv in ((ax[1, 0], "gain_over_input", "gain / NINPUT (converged 0.05)", ref["gate"]["gain_over_input"]), (ax[1, 1], "soilN_drift", "soil N drift %/100 yr (gate 0.5)", ref["gate"]["soilN_drift"]), (ax[1, 2], "soilC_drift", "soil C drift %/100 yr (gate 0.5; no no-DON continuation)", ref["gate"]["soilC_drift"])):
    q.bar(i - w / 2, [a["L"][k][key] for k in W], w, color=col["L"]); q.bar(i + w / 2, [a["H"][k][key] for k in W], w, color=col["H"]); q.axhline(rv, c="k", ls="--", lw=1); q.text(2.45, rv, "M y901-1000", ha="right", va="bottom", fontsize=7)
    q.set_xticks(i); q.set_xticklabels(W, fontsize=8); q.set_title(ttl, fontsize=9); q.grid(alpha=.3)
ax[1, 0].axhline(0.05, c="g", ls=":"); ax[1, 1].axhspan(-0.5, 0.5, color="g", alpha=.15); ax[1, 2].axhspan(-0.5, 0.5, color="g", alpha=.15)
fig.suptitle("Fig 170 (§87 item 1): A0, existing n_don_leach calibrated, 300-yr eq continuations from the §86 mode-1 restart (BNF 0.6). DON target missed by -10 % / -20 %; N gate passes; soil C and 0.42 untouched", fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig170_a0_don_calibration.png", dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6)); ly = sorted(x["by_layer"], key=int); mo = sorted(x["by_month"], key=int); wd = 0.38
for q, keys, d, ttl, xl in ((ax[0], ly, x["by_layer"], "by layer (il)", "layer index"), (ax[1], mo, x["by_month"], "by month (0 = Jan)", "month index")):
    q.bar(np.arange(len(keys)) - wd / 2, [d[k][0] for k in keys], wd, color="salmon", label="net_raw"); q.bar(np.arange(len(keys)) + wd / 2, [d[k][1] for k in keys], wd, color="tab:red", label="output (post, scored)")
    q.set_xticks(range(len(keys))); q.set_xticklabels(keys); q.set_title("L1-5 net min " + ttl + ", g N m-2 yr-1", fontsize=9); q.set_xlabel(xl); q.legend(fontsize=7); q.grid(alpha=.3, axis="y")
q = ax[2]; v = [x["raw_positive_layers_sum"], x["post_in_raw_positive_layers"], x["raw_negative_layers_sum"], x["post_in_raw_negative_layers"]]
q.bar(range(4), v, color=["salmon", "tab:red", "salmon", "tab:red"]); q.set_xticks(range(4)); q.set_xticklabels(["raw>0 layer-months\nraw", "output", "raw<0 (%d layer-months)\nraw" % x["n_layer_months_raw_negative"], "output"], fontsize=7)
for j, y in enumerate(v): q.text(j, y + (0.004 if y >= 0 else -0.012), "%.4f" % y, ha="center", fontsize=8)
q.set_title("split by sign of net_raw: all of +%.3f is in raw<0 months" % x["delta_total"], fontsize=9); q.grid(alpha=.3, axis="y")
fig.suptitle("Fig 171 (§87 extra): why the mode-1 score (%.3f) is about 2x net_raw (%.3f): the per-layer AVLN limiter of immobilisation, concentrated in layer 3 in July; not a budget rescale" % (x["L1_5_post"], x["L1_5_raw"]), fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig171_mode1_limiter_breakdown.png", dpi=130); plt.close(fig)
