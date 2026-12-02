#!/usr/bin/env python3
"""§97 figures: fig193 item-5 paired sensitivity on gate 1 + gate-0 restatement; fig194 split-tau budget + n_sink_budget 2 short run."""
import csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# item 5 (printed scorer output, an97.py; JSON not written, see sec97 slips)
lab = ["T1 r=0.3\non gate1", "T1+T2+budget\non gate1", "gate1 ctl\nvs P0", "T1 r=0.3\n(gate0, §91/§96)", "T1+T2+budget\n(gate0, §95)"]
a = [2.53, -6.87, 10.39, 3.3, -1.4]; b = [0.933, 0.916, 0.898, 0.948, 0.923]; c = [1.269, 2.130, 1.296, 1.32, 1.98]
car = ["no (G2 DON)", "no ((a) worse)", "no (G2 DIN, G3 NPP)", "yes", "yes"]
col = ["#4878cf", "#4878cf", "#999999", "#6acc65", "#6acc65"]
fig, ax = plt.subplots(1, 3, figsize=(14, 4.6))
for k, (v, t, th) in enumerate([(a, "(a) implied uptake dU (%)", [-5, 5]), (b, "(b) CN_org ratio", [0.95, 1.05]), (c, "(c) org_ugg ratio", [1.10])]):
    ax[k].bar(range(5), v, color=col); [ax[k].axhline(x, ls="--", c="r", lw=0.8) for x in th]
    ax[k].set_xticks(range(5)); ax[k].set_xticklabels(lab, fontsize=7); ax[k].set_title(t, fontsize=10)
for i, s in enumerate(car): ax[0].text(i, min(a) - 1.5, s.replace(" (", "\n("), ha="center", fontsize=6)
ax[0].set_ylim(min(a) - 3, max(a) + 2)
fig.suptitle("§97 item 5: paired sensitivity on gate 1 (blue, ref = gate-1 control G1, yrs 201-300, §8) vs gate-0 scores (green, ref P0)\nNPP vs G1: T1 +2.2, T1+T2+budget +2.8 g C m-2 yr-1; G1 vs P0 +12.5", fontsize=10)
fig.tight_layout(); fig.savefig("hg_t2_fig193_s97_gate1_paired.png", dpi=130)
# fig194
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
tau = [0.1, 0.2, 0.5]; glob = [-0.7, -1.4, -7.8]; split = [0.54, -1.4, -14.57]
ax[0].plot(tau, glob, "o-", label="n_extract_tau changed globally (§96)"); ax[0].plot(tau, split, "s-", label="sink_budget_tau only (§97)")
ax[0].axhspan(-5, 5, color="g", alpha=0.1); ax[0].set_xlabel("tau (month fraction)"); ax[0].set_ylabel("(a) dU vs P0 (%)"); ax[0].legend(fontsize=7); ax[0].set_title("T1 r=0.3+T2+budget, 300 yr, yrs 201-300", fontsize=9)
r = list(csv.DictReader(open("data/dataN97_m2_sbdiag.csv"))); rx = np.array([float(x["rx_col"]) for x in r]) * 1e3; d2 = np.array([float(x["d2_col"]) for x in r]) * 1e3
t = np.arange(len(r)) / 12.0
ax[1].plot(t, rx, lw=0.8, label="unpaid extraction -> vegetation cut"); ax[1].plot(t, d2, lw=0.8, label="T2 refund (capped)")
ax[1].set_xlabel("year"); ax[1].set_ylabel("mg N m-2 month-1"); ax[1].legend(fontsize=7); ax[1].set_title("n_sink_budget 2, 25 yr: 3.65 + 0.54 mg N m-2 yr-1", fontsize=9)
ax[2].bar(["mode 1\n(B_ON)", "mode 2"], [111.95, 110.83], color=["#999", "#4878cf"]); ax[2].set_ylim(105, 114); ax[2].set_ylabel("NPP yrs 1-25 (g C m-2 yr-1)")
ax[2].set_title("closure closed both (res mean -3.1e-5 / -1.8e-5)\ngain 0.162 / 0.158 g N m-2 yr-1, 0 events", fontsize=9)
fig.suptitle("§97 items 3-4: split-tau budget (left) and n_sink_budget 2 short run (middle, right)", fontsize=10)
fig.tight_layout(); fig.savefig("hg_t2_fig194_s97_tau_split_mode2.png", dpi=130)
