#!/usr/bin/env python3
"""Section 44 figure (fig88): where the K3P2 year-197 October N goes. (a) per-layer litter N in vs soil N kept
(dORGN + dAVLN) for October of years 196 and 197; (b) monthly soil-integration N residual vs number of derivative
evaluations (step-size collapse) over all 2400 months."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/vegleak/"; F = "/workspace/hg/nloss/figs/"
c = "yr m nsl0 nsl1 S0 Yc2y Y0 Y1 Sy2c S1 ltr ain oin alost olost rtx rtxo ev imb0 imbmean imbmax tr0 trmean s2d0 s2ddel0 d2m0 d2mdel0 dlleft0 mlleft0 xtopdl0 deepthick ltrsum0 wdin0 dwd0".split()
s = dict(zip(c, np.loadtxt(D + "nsbs_VL2_K3P2.txt", usecols=range(1, 35)).T))
res = (s["Y1"] - s["Y0"]) - (s["ltr"] + s["ain"] + s["oin"] - s["alost"] - s["olost"] - s["rtx"] - s["rtxo"])
L = np.loadtxt(D + "nsbl_VL2_K3P2.txt", usecols=range(1, 24))
fig, ax = plt.subplots(1, 2, figsize=(15, 5.2))
for i, (y, lab) in enumerate([(195, "yr 196 Oct (closes)"), (196, "yr 197 Oct (leak)")]):
    S = L[(L[:, 0] == y) & (L[:, 1] == 9)]; S = S[S[:, 12] > 0]
    il = S[:, 2].astype(int); kept = (S[:, 10] - S[:, 8]) + (S[:, 11] - S[:, 9]); ltr = S[:, 12]
    x = np.arange(len(il)) + (i - 0.5) * 0.4
    ax[0].bar(x, ltr, 0.18, color="0.7" if i == 0 else "0.45", label=f"{lab}: litter N in" + (" (Σ %.4f)" % ltr.sum()))
    ax[0].bar(x + 0.18, kept, 0.18, color="C0" if i == 0 else "C3", label=f"{lab}: soil N kept (Σ %.4f)" % kept.sum())
    if i == 1:
        for xx, o0, k, l in zip(x, S[:, 8], kept, ltr):
            ax[0].text(xx + 0.09, max(k, l) + 0.002, f"{100*k/l:.0f}%\nORGN {o0:.0f}\nulp {np.spacing(np.float32(o0)):.0e}", ha="center", fontsize=6.5)
ax[0].set_xticks(np.arange(len(il))); ax[0].set_xticklabels([f"L{v}\n{'shlw' if t==1 else 'deep' if t==2 else 'min'}" for v, t in zip(il, S[:, 4].astype(int))])
ax[0].set_ylabel("g N m$^{-2}$ month$^{-1}$"); ax[0].set_title("K3P2 October: litter N in vs soil N kept, per layer"); ax[0].legend(fontsize=7)
ax[1].scatter(s["ev"], np.abs(res) + 1e-9, s=5, alpha=0.5)
k = np.argmax(np.abs(res)); ax[1].scatter([s["ev"][k]], [abs(res[k])], color="r", s=40, label=f"yr 197 Oct: {res[k]:.4f} g N, {int(s['ev'][k]):,} evaluations")
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("soil deltastate evaluations in the month (step-size collapse →)")
ax[1].set_ylabel("|soil-integration N residual| g N m$^{-2}$ (+1e-9)"); ax[1].set_title("Loss only inside adapt(); derivative imbalance ≤ 3e-17 every evaluation"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig88_vegleak2_float_absorption.png", dpi=130); plt.close(fig)
print("ev typical median", np.median(s["ev"]), "max", s["ev"].max(), "2nd max ev", np.sort(s["ev"])[-2], "res", res[k])
