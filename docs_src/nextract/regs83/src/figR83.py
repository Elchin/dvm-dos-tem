#!/usr/bin/env python3
"""§83 figures: fig162 N budget of the F1 eq chain (inputs vs losses, gain, ORGN); fig163 winter_nmin smoke (Jan-Apr change in layer net N mineralisation, NOT scored). reads data83/an83n.json, data83/an83w_{D2,E2,F2}.json"""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data83/"; F = "/workspace/hg/nloss/figs/"; L = lambda p: json.load(open(p))
R = L(D + "an83n.json"); B = R["blocks"]; t = [(b["years"][0] + b["years"][1]) / 2 for b in B]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
ax[0].plot(t, [b["NINPUT"] for b in B], "-o", ms=3, color="#2e6f9e", label="N input (BNF + deposition)"); ax[0].plot(t, [b["NLOST"] for b in B], "-s", ms=3, color="#c46a4a", label="N lost (leaching)")
ax[0].set_xlabel("eq year (block mid)"); ax[0].set_ylabel("g N m-2 yr-1"); ax[0].set_ylim(0.4, 0.65); ax[0].legend(fontsize=8); ax[0].set_title("input is constant, loss is 78 % of input and falling", fontsize=9)
ax[1].bar(t, [b["gain"] for b in B], width=70, color="#7fb069"); ax[1].set_ylim(0, 0.16); ax[1].set_xlabel("eq year (block mid)"); ax[1].set_ylabel("gain = input - loss, g N m-2 yr-1")
ax[1].set_title("gain does not decay (0.120 -> 0.130): budget not closing", fontsize=9)
a2 = ax[2]; a2.plot(t, [b["ORGN"] for b in B], "-o", ms=3, color="#444", label="ORGN"); a2.set_xlabel("eq year (block mid)"); a2.set_ylabel("ORGN g N m-2"); a3 = a2.twinx(); a3.plot(t, [b["VEGNTOT"] for b in B], "-^", ms=3, color="#2e8b57", label="VEGNTOT"); a3.set_ylabel("VEGNTOT g N m-2", color="#2e8b57")
a2.set_title("ORGN +%.0f g N in 1800 yr; ORGN+AVLN+VEGN closes every year" % (B[-1]["ORGN"] - B[0]["ORGN"]), fontsize=9)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig162_r83_nbudget.png", dpi=130); plt.close()
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), sharey=False)
for a, (k, ttl) in zip(ax, (("D2", "winter_nmin 2 (v1 demand)"), ("E2", "winter_nmin 1 (all frozen layers)"), ("F2", "winter_nmin 2 + max release"))):
    S = L(D + f"an83w_{k}.json"); ald = S["ald_by_year"]; Y = S["by_year"]; w = 0.27
    for j, y in enumerate("123"):
        v = Y[y]; d = np.array(v["janapr_dNET_by_layer"]); tops = np.array(v["tops"]); zt = max(ald[int(y)], ald[int(y) - 1])
        a.bar(np.arange(12) + (j - 1) * w, d, w, label=f"year {y} (table {zt:.2f} m)"); 
        if y == "2": a.axvspan(np.argmax(tops >= zt) - 0.5, 11.5, color="#ddd", alpha=0.5, zorder=0)
    a.axhline(0, color="k", lw=0.5); a.set_xlabel("layer (grey: top below the permafrost table of year 2)"); a.set_ylabel("Jan-Apr change in net N min., g N m-2"); a.set_title(ttl, fontsize=9); a.legend(fontsize=7)
fig.suptitle("winter_nmin smoke, 4 yr transient from the sp restart (active check only, not scored)", fontsize=9)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig163_r83_winn_smoke.png", dpi=130); plt.close(); print("ok")
