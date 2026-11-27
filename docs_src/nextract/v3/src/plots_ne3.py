#!/usr/bin/env python3
"""Section 37 figures: fig74 N closure (Toolik-prod yearly |residual|, Hg Toolik mean), fig75 changes vs base (v2 vs v3)."""
import json, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else "/workspace/hg/nloss/data/nextract3/dataN3"; O = sys.argv[2] if len(sys.argv) > 2 else "/workspace/hg/nloss/figs"
R = json.load(open(f"{D}/an_ne3.json"))["tlk"]
def lj(p): t = open(p).read(); return json.loads(t[t.index("{"):])
H3 = lj(f"{D}/an_ne3_hg.txt"); H2 = lj(f"{D}/an_ne2_hg_v2.txt"); HG = {"base": H3["off2"], "v2": H2["v2"], "v3": H3["v3"]}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw=dict(width_ratios=[2.2, 1]))
col = dict(base="k", V2="tab:red", V3="tab:blue", V3G2="tab:cyan")
for a in ("base", "V2", "V3", "V3G2"):
    s = np.abs(np.array(R[a]["sp"]["closure"]["N_resid_series"])); s = np.maximum(s, 1e-9)
    ax[0].semilogy(np.arange(1, len(s) + 1), s, color=col[a], lw=0.9, alpha=0.85,
                   label=f"{a}: mean {R[a]['sp']['closure']['N_resid_mean']:+.2e}")
ax[0].axhline(1e-5, ls=":", color="gray"); ax[0].set_xlabel("spin-up year (sp200)"); ax[0].set_ylabel("|yearly N residual| (g N m$^{-2}$ yr$^{-1}$)")
ax[0].set_title("Toolik-prod: N closure, base vs v2 vs v3 (v2 + floor fix)"); ax[0].legend(fontsize=8, loc="center right")
ks = ["base", "v2", "v3"]; v = [HG[k]["closure"]["N_resid_mean_gm2yr"] for k in ks]
ax[1].bar(ks, np.abs(v), color=["k", "tab:red", "tab:blue"]); ax[1].set_yscale("log"); ax[1].axhline(1e-5, ls=":", color="gray")
for i, x in enumerate(v): ax[1].text(i, abs(x) * 1.3, f"{x:+.2e}", ha="center", fontsize=8)
ax[1].set_ylim(1e-7, 3e-2); ax[1].set_title("Hg Toolik tr1946-75: |mean N residual|"); ax[1].set_ylabel("g N m$^{-2}$ yr$^{-1}$")
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig74_ne3_closure.png", dpi=130)
# fig75 relative change vs base
T = {"NPP": "NPP", "GPP": "GPP", "uptake": "uptake_per_yr", "AVLN": "AVLN", "VEGN end": "VEGNTOT_end", "NETNMIN": "NETNMIN"}
def rel(x, b): return 100 * (x / b - 1)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3)); w = 0.38; x = np.arange(len(T))
for j, a in enumerate(("V2", "V3")):
    r = [rel(R[a]["sp"][k], R["base"]["sp"][k]) for k in T.values()]
    ax[0].bar(x + (j - .5) * w, r, w, color=col[a], label=a)
ax[0].set_xticks(x); ax[0].set_xticklabels(list(T)); ax[0].axhline(0, color="k", lw=.6); ax[0].set_ylabel("% vs base"); ax[0].legend(); ax[0].set_title("Toolik-prod sp200 means (VEGN = end of run)")
TH = {"NPP": ("C", "NPP"), "GPP last10": ("C", "GPP_last10"), "up vasc": ("N", "up_vasc"), "up nonvasc": ("N", "up_nonvasc"), "AVLN": ("N", "AVLN"), "VEGC": ("C", "VEGC"), "NETNMIN": ("N", "NETNMIN")}
x = np.arange(len(TH))
for j, a in enumerate(("v2", "v3")):
    r = [rel(HG[a][g][k], HG["base"][g][k]) for g, k in TH.values()]
    ax[1].bar(x + (j - .5) * w, r, w, color=["tab:red", "tab:blue"][j], label=a)
ax[1].set_xticks(x); ax[1].set_xticklabels(list(TH), fontsize=8); ax[1].axhline(0, color="k", lw=.6); ax[1].legend(); ax[1].set_title("Hg Toolik tr1946-75 means")
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig75_ne3_changes.png", dpi=130); print("ok")
