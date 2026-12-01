#!/usr/bin/env python3
"""§92 figures 183 (item 1: safety-net events in T1 r=0.3+T2, 75 yr; yr-1 divergence chain) and 184 (item 3: fnloss_over_factor pre-screen), from the
dataN92_*.json written on calib-elchin (plotted on the box; no VM compute). NPP/GPP yr-1 monthly D1-D0 differences: VM query 23:16 UTC (18:16 ET), NPP/GPP_monthly_eq.nc."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = json.load(open("data/dataN92_diag.json")); F = json.load(open("data/dataN92_fnloss.json"))
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
k = list(D["by_month_layer"].keys()); v = [D["by_month_layer"][x] for x in k]
lab = [x.replace("_AVLN_negative_pool", "").replace("m5", "Jun").replace("m6", "Jul").replace("m7", "Aug") for x in k]
ax[0].bar(lab, v, color=["#1f77b4", "#2ca02c", "#d62728", "#9467bd"]); ax[0].set_title("(a) 114 give-ups in 75 yr (all AVLN negative_pool)\nJun L2 fibric / Jul L3 humic = T2 pool members; L4, L6 mineral")
for i, x in enumerate(v): ax[0].text(i, x + 1, str(x), ha="center")
E = D["events"]; c = {2: "#1f77b4", 3: "#2ca02c", 4: "#d62728", 6: "#9467bd"}
for L in (2, 3, 4, 6):
    ee = [e for e in E if e["layer"] == L]; ax[1].scatter([e["yr"] + 1 for e in ee], [e["t0"] for e in ee], s=14, c=c[L], label=f"L{L}")
ax[1].set_xlabel("continuation year"); ax[1].set_ylabel("t0 at give-up (fraction of month)"); ax[1].legend(fontsize=8)
ax[1].set_title("(b) AVLN hits 0 late in the month; at every event root\nextraction = 0.95 x month-start AVLN (fixed for the month)")
m = np.arange(12); l1, l0 = np.array(D["LAI_months_0_11"]["D1"]), np.array(D["LAI_months_0_11"]["D0"])
npp = np.zeros(12); npp[4:8] = [0.0, 0.02812, -0.23078, -0.05071]; gpp = np.zeros(12); gpp[4:8] = [0.0, 0.03418, -0.31541, -0.05141]
ax[2].bar(m - 0.2, gpp, 0.4, label="GPP D1-D0 (g C/m2/mo)"); ax[2].bar(m + 0.2, npp, 0.4, label="NPP D1-D0")
a2 = ax[2].twinx(); a2.plot(m, l1 - l0, "k-o", ms=4, label="LAI D1-D0"); a2.set_ylabel("LAI difference")
ax[2].axvline(6, color="r", ls="--"); ax[2].text(6.1, -0.3, "water/energy\nfirst differ\nday 181 = 1 Jul", color="r", fontsize=8)
ax[2].set_xticks(m); ax[2].set_xticklabels("JFMAMJJASOND"); ax[2].legend(fontsize=7, loc="lower right"); a2.legend(fontsize=7, loc="upper right")
ax[2].set_title("(c) year 1: GPP/NPP change in June, LAI unchanged until July,\nphysics from 1 July -> June signal is N->GPP, not LAI")
fig.tight_layout(); fig.savefig("figs/hg_t2_fig183_safetynet_diag_lai.png", dpi=110)
ks = ["ref", "N2_T_R92_F_F10", "N2_T_R92_F_F03", "N2_T_R92_F_F01"]; nm = ["off (P0)\nfactor 1", "0.1", "0.03", "0.01"]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
ax[0].bar(nm, [F[x]["DIN"] for x in ks], color="#1f77b4"); ax[0].axhline(0.02, color="r", ls="--"); ax[0].text(0, 0.03, "target 0.02", color="r"); ax[0].set_title("(a) DIN export g N/m2/yr, yrs 201-300")
ax[1].bar(nm, [F[x]["L0_AVLN"] for x in ks], color="#ff7f0e"); ax[1].set_yscale("log"); ax[1].set_title("(b) L0 (moss) AVLN g N/m2: the held-back N piles up in L0\n(above-PT AVLN > 2x off: gate G5 fails)")
w = 0.25; x = np.arange(4)
ax[2].bar(x - w, [F[k]["moss_uptake_L0_budget"] for k in ks], w, label="moss uptake (L0 budget)"); ax[2].bar(x, [F[k]["gain"] for k in ks], w, label="retained gain")
ax[2].bar(x + w, [F[k]["DON"] for k in ks], w, label="DON"); ax[2].set_xticks(x); ax[2].set_xticklabels(nm); ax[2].legend(fontsize=8); ax[2].set_title("(c) g N/m2/yr")
fig.tight_layout(); fig.savefig("figs/hg_t2_fig184_fnloss_prescreen.png", dpi=110); print("ok")
