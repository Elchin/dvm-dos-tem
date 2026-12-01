#!/usr/bin/env python3
"""§80 figures (box side; reads data80/*.json). usage: figR80.py"""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data80/"; F = "/workspace/hg/nloss/figs/"
R = json.load(open(D + "an80.json")); Rb = json.load(open(D + "an80b.json")); Rt = json.load(open(D + "an80t.json")); Rt2 = json.load(open(D + "an80t2.json"))
starts = ["F1", "INITA", "B6"]; lab = [f"{s}\n{m}" for s in starts for m in ("A: mode 1 off", "B: mode 1 on")]
def get(k, t, q, sel="L1_5"): return R[k][t]["bageq"][sel][q][0]
x = np.arange(6); keys = [(s, t) for s in starts for t in ("A_off", "B_on")]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
w = 0.38; ax[0].bar(x - w / 2, [get(k, t, "gross_plain") for k, t in keys], w, label="gross min (decomposed C x N:C)", color="#4c9f70"); ax[0].bar(x + w / 2, [get(k, t, "immob_plain") for k, t in keys], w, label="microbial immobilisation", color="#c46a4a")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=8); ax[0].set_ylabel("g N m-2 (Aug-Aug, L1-5 mean of sp y21-39)"); ax[0].set_title("Gross mineralisation and immobilisation, plain split\n(model-effective split scaled by the N:C factor s: see notes)", fontsize=9); ax[0].legend(fontsize=8)
w = 0.27; nr = [get(k, t, "net_raw") for k, t in keys]; npst = [get(k, t, "net_post") for k, t in keys]
ax[1].axhspan(0.3, 0.9, color="#dddddd", alpha=0.5, label="pre-set band 0.3-0.9"); ax[1].axhline(0.42, color="k", ls="--", lw=1, label="obs 0.42-0.43 (Giblin 1991 / Shaver 2014 Tab 5.2)")
ax[1].bar(x - w / 2, nr, w, label="BAGEQ: net before the N-budget limit (net_raw)", color="#3b6fb6"); ax[1].bar(x + w / 2, npst, w, label="NETNMIN output (net_post)", color="#e0a030"); ax[1].axhline(0, color="k", lw=0.5)
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=8); ax[1].set_ylabel("g N m-2 yr-1"); ax[1].set_title("Bag-equivalent net vs the standard NETNMIN (organic horizon L1-5)", fontsize=9); ax[1].legend(fontsize=7, loc="upper left"); ax[1].set_ylim(-0.08, 0.95)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig154_r80_bageq_budget.png", dpi=130); plt.close()
fig, ax = plt.subplots(1, 3, figsize=(14, 4), sharey=True); mo = ["Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul"]
for a, s in zip(ax, starts):
    for t, c in (("A", "#3b6fb6"), ("B", "#c43b3b")):
        v = Rb[f"{s}_{t}"]["monthly_Aug2Jul"]; a.plot(mo, v["net_raw"], "-o", color=c, ms=3, label=f"{t}: net_raw (bag-eq)"); a.plot(mo, v["net_post"], "--", color=c, label=f"{t}: net_post (NETNMIN)")
    a.axhline(0, color="k", lw=0.5); a.set_title(f"{s}: organic L1-5, mean of sp y21-39", fontsize=9); a.tick_params(axis="x", labelsize=7)
ax[0].set_ylabel("g N m-2 month-1"); ax[0].legend(fontsize=7); plt.tight_layout(); plt.savefig(F + "hg_t2_fig155_r80_bageq_season.png", dpi=130); plt.close()
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2)); names = list(Rt.keys())
r = [Rt[k]["N_eq"]["ratio_to_ulp"] for k in names]; ax[0].bar(range(6), r, color="#6a8fc4"); ax[0].axhline(4, color="r", ls="--", label="k = 4 (tol_N = 4 ulp32 of ORGN)"); ax[0].axhline(1e-3 / 4.88e-4, color="gray", ls=":", label="old 1e-3 at ORGN 7.7 kg (2.05 ulp)")
ax[0].set_xticks(range(6)); ax[0].set_xticklabels(names, fontsize=8); ax[0].set_ylabel("max |N residual per yr| / ulp32(max ORGN)"); ax[0].set_title("N per-year closure in float32 ulps (eq)", fontsize=9); ax[0].legend(fontsize=7)
for i, k in enumerate(names):
    d = Rt2[k]; ax[1].bar(i - 0.2, d["MINEC"]["drift_pct_per_100yr"], 0.4, color="#9b7fc4", label="MINEC drift" if i == 0 else None); ax[1].bar(i + 0.2, d["soilN"]["drift_pct_per_100yr"], 0.4, color="#5aa5a0", label="soil N drift" if i == 0 else None)
ax[1].axhline(0.5, color="r", ls="--", label="L2 threshold 0.5 %/100 yr"); ax[1].set_xticks(range(6)); ax[1].set_xticklabels(names, fontsize=8); ax[1].set_ylabel("|drift| in the last 100 eq yr (% per 100 yr)"); ax[1].set_title("The L2 drift is mineral C spin-up drift, the same in A and B, switches or not", fontsize=9); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig156_r80_tol_rescore.png", dpi=130); plt.close(); print("figs ok")
