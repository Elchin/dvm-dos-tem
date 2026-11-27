#!/usr/bin/env python3
"""Section 38 figures. fig76: HPC/TVC main-run N closure (mean, max) base/V2/V3 and V3 change vs base (incl. leaf C as LAI proxy).
fig77: vegetation-integrator give-ups (all Toolik arms vs HPC/TVC) and Hg Toolik LAI by PFT (PFT 3 frozen in v3)."""
import json, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else "/workspace/hg/nloss/data/nextract3/dataN4"; O = sys.argv[2] if len(sys.argv) > 2 else "/workspace/hg/nloss/figs"
R = json.load(open(f"{D}/an_ne4.json"))["prod"]; X = json.load(open(f"{D}/an_ne4_extra.json"))
C = ["HPC_Warming_nfeed", "HPC_NoWarming_nfeed", "TVC_Warming_nfeed", "TVC_NoWarming_nfeed"]; lab = ["HPC W", "HPC NoW", "TVC W", "TVC NoW"]
col = dict(base="k", V2="tab:red", V3="tab:blue", V3G2="tab:cyan")
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4)); w = 0.2; x = np.arange(4)
for j, a in enumerate(("base", "V2", "V3", "V3G2")):
    cl = [R[c][a]["main"]["closure"] for c in C]
    ax[0].bar(x + (j - 1.5) * w, [abs(k["N_resid_mean"]) for k in cl], w, color=col[a], label=f"{a} |mean|")
    ax[0].scatter(x + (j - 1.5) * w, [k["N_resid_max_abs"] for k in cl], marker="_", s=160, color=col[a])
ax[0].set_yscale("log"); ax[0].set_xticks(x); ax[0].set_xticklabels(lab); ax[0].set_ylabel("g N m$^{-2}$ yr$^{-1}$")
ax[0].set_title("HPC/TVC main 75 yr: N residual |mean| (bars), max |annual| (ticks)"); ax[0].legend(fontsize=8)
K = {"NPP": "NPP", "GPP": "GPP", "uptake": "uptake_per_yr", "NETNMIN": "NETNMIN", "AVLN": "AVLN", "VEGN end": "VEGNTOT_end", "SOC end": "SOC_end", "leaf C max (LAI)": "LEAFC_annmax"}
xk = np.arange(len(K))
for j, c in enumerate(C):
    b = R[c]["base"]["main"]; v = R[c]["V3"]["main"]
    r = [np.clip(100 * (v[k] / b[k] - 1), -60, 60) for k in K.values()]
    ax[1].bar(xk + (j - 1.5) * w, r, w, label=lab[j])
ax[1].set_xticks(xk); ax[1].set_xticklabels(list(K), fontsize=8, rotation=15); ax[1].axhline(0, color="k", lw=.6)
ax[1].set_ylabel("% vs base (clipped ±60; AVLN HPC +250%)"); ax[1].set_title("V3 vs base, main 75 yr (V3 = V2 here)"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig76_ne4_hpctvc.png", dpi=130)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
G = X["giveups"]; names = list(G); months = {k: (200 if k.endswith("_S") or k.startswith(("NX_T", "N2_T")) else 75) * 12 for k in G}
vg = [G[k][1] / months[k] for k in names]
cs = ["k" if ("off2" in k or k == "NX_T_D") else ("tab:red" if "V2" in k or "v2" in k else "tab:blue") for k in names]
hp = [R[c][a]["main"]["veg_giveups"] / 900 for c in C for a in ("base", "V2", "V3")]
ax[0].bar(range(len(names)), np.maximum(vg, 1e-4), color=cs)
ax[0].bar(np.arange(len(hp)) + len(names) + 1, np.maximum(hp, 1e-4), color=["k", "tab:red", "tab:blue"] * 4)
ax[0].set_yscale("log"); ax[0].axhline(1, ls=":", color="gray")
ax[0].set_xticks(list(range(len(names))) + list(np.arange(len(hp)) + len(names) + 1))
ax[0].set_xticklabels(names + [f"{l} {a}" for l in lab for a in ("b", "v2", "v3")], rotation=90, fontsize=6)
ax[0].set_ylabel("veg integrator give-ups per month (all PFTs)"); ax[0].set_title("Veg give-ups: Toolik (left) vs HPC/TVC main (right); 1e-4 = none")
L = X["hg_lai_pft"]; yr = np.arange(len(L["v3"]))
for a, ls in (("off2", ":"), ("v2", "--"), ("v3", "-")):
    m = np.array(L[a]); ax[1].plot(yr, m[:, 3], ls, color="tab:green", label=f"PFT 3 {a}"); ax[1].plot(yr, m.sum(1), ls, color="k", lw=.8, label=f"total {a}")
ax[1].axvline(200, color="gray", lw=.6); ax[1].set_xlabel("year (sp200 then tr 1946-75)"); ax[1].set_ylabel("LAI")
ax[1].set_title("Hg Toolik LAI: PFT 3 stuck (constant, ~0.54-0.57) from sp year ~4 in v3"); ax[1].legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig77_ne4_vegfreeze.png", dpi=130); print("ok")
