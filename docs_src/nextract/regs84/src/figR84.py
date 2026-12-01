#!/usr/bin/env python3
"""§84 figures: fig164 bin_v4 control + bnf_avln_cap 2 mechanical check; fig165 legacy AVLN rescale effect. reads data84/an84v.json, an84b.json, an84r.json, an84r2.json"""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data84/"; F = "/workspace/hg/nloss/figs/"; L = lambda n: json.load(open(D + n))
V = L("an84v.json"); B = L("an84b.json"); r = L("an84r.json"); r2 = L("an84r2.json")
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.5))
k = ["V4_vs_union", "V4_vs_X3", "union_vs_X3"]; lab = ["bin_v4 vs union\n(same restart file)", "bin_v4 vs X3\nin-process sp", "union vs X3\nin-process sp"]
ax[0].bar(range(3), [V[x]["n_identical"] for x in k], color=["#2e8b57", "#c46a4a", "#c46a4a"]); ax[0].axhline(63, color="k", ls=":"); ax[0].set_xticks(range(3)); ax[0].set_xticklabels(lab, fontsize=8); ax[0].set_ylabel("restart-sp.nc variables identical (of 63)")
ax[0].set_title("sp200: build is not the cause; the restart hand-over is", fontsize=9)
for i, x in enumerate([63, 32, 32]): ax[0].text(i, x + 1, str(x), ha="center", fontsize=9)
t = np.arange(1510, 1811, 10); s0 = B["baseline_F1SPIN"]["series"]; s1 = B["cap2"]["series"]
ax[1].plot(t, s0["NINPUT"], "-", color="#2e6f9e", label="N input, baseline"); ax[1].plot(t, s1["NINPUT"], "--", color="#2e6f9e", label="N input, cap 2"); ax[1].plot(t, s0["NLOST"], "-", color="#c46a4a", label="N lost, baseline"); ax[1].plot(t, s1["NLOST"], "--", color="#c46a4a", label="N lost, cap 2")
ax[1].set_xlabel("eq year"); ax[1].set_ylabel("g N m-2 yr-1"); ax[1].set_ylim(0.35, 0.65); ax[1].legend(fontsize=7, ncol=2); g0 = B["baseline_F1SPIN"]["y1711-1810"]["gain"]; g1 = B["cap2"]["y1711-1810"]["gain"]
ax[1].set_title("cap 2 lowers input 13 %% and loss 14 %%; gain %.3f vs %.3f" % (g1, g0), fontsize=9)
ax[2].plot(t, np.array(s0["ORGN"]) - s0["ORGN"][0], "-", color="#444", label="ORGN change, baseline"); ax[2].plot(t, np.array(s1["ORGN"]) - s1["ORGN"][0], "--", color="#444", label="ORGN change, cap 2"); ax[2].set_xlabel("eq year"); ax[2].set_ylabel("ORGN - ORGN(1510), g N m-2"); ax[2].legend(fontsize=8)
ax[2].set_title("ORGN drift %.3f vs %.3f %%/100 yr (yr 1711-1810)" % (B["cap2"]["y1711-1810"]["ORGN_drift"], B["baseline_F1SPIN"]["y1711-1810"]["ORGN_drift"]), fontsize=9)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig164_r84_v4ctl_cap2.png", dpi=130); plt.close()
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6)); arms = list(r); cl = ["same", "up", "down", "zeroed", "flipped"]; col = ["#ddd", "#e0a030", "#7fb069", "#c46a4a", "#6a4a9e"]; bot = np.zeros(len(arms))
for c, cc in zip(cl, col):
    v = np.array([100 * r[a]["classes"].get(c, 0) / r[a]["layer_months_with_flux"] for a in arms]); ax[0].bar(range(len(arms)), v, bottom=bot, color=cc, label=c); bot += v
ax[0].set_xticks(range(len(arms))); ax[0].set_xticklabels([a.replace("(", "\n(") for a in arms], fontsize=6.5, rotation=0); ax[0].set_ylabel("% of layer-months with net N flux"); ax[0].legend(fontsize=7); ax[0].set_title("legacy AVLN rescale: 13-24 % of layer-months with flux changed", fontsize=9)
ks = list(r2); w = 0.27
ax[1].bar(np.arange(len(ks)) - w, [r2[x]["all"]["mineralisation_removed"] for x in ks], w, color="#c46a4a", label="mineralisation removed"); ax[1].bar(np.arange(len(ks)), [r2[x]["all"]["mineralisation_added"] for x in ks], w, color="#e0a030", label="mineralisation added")
ax[1].bar(np.arange(len(ks)) + w, [r2[x]["all"]["immobilisation_relieved"] for x in ks], w, color="#7fb069", label="immobilisation relieved"); ax[1].set_xticks(range(len(ks))); ax[1].set_xticklabels(ks, fontsize=6.5, rotation=20); ax[1].axhline(0, color="k", lw=0.5)
ax[1].set_ylabel("net_post - net_raw, g N m-2 yr-1"); ax[1].legend(fontsize=7); ax[1].set_title("it relieves immobilisation (up to +0.09 in F1B); removes <= 0.003 of mineralisation", fontsize=9)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig165_r84_rescale.png", dpi=130); plt.close(); print("ok")
