#!/usr/bin/env python3
"""Section 35 figures (n_uptake_shared_cap test plan) from data/nextract2 (an_ne.json, an_ne_hg.json, pft_demand_hg.json)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/nextract2/"; F = "/workspace/hg/nloss/figs/"
R = json.load(open(D + "dataNE/an_ne.json")); Hg = json.load(open(D + "dataNE/an_ne_hg.json")); P = json.load(open(D + "pft_demand_hg.json"))
cases = [("HPC_Warming_nfeed", "HPC W"), ("HPC_NoWarming_nfeed", "HPC NoW"), ("TVC_Warming_nfeed", "TVC W"), ("TVC_NoWarming_nfeed", "TVC NoW")]
arms = [("base", "base", "0.6"), ("SC", "shared cap", "tab:blue"), ("SCG2", "shared cap + G2", "tab:orange")]
# fig68: give-ups and safety-net share
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4)); lab = []; x = 0; xt = []
groups = [(f"{n}\n{'spin 20y' if st == 'spin' else 'main 75y'}", [R["prod"][c][a][st] for a, _, _ in arms]) for c, n in cases for st in ("spin", "main")]
groups.append(("Toolik-prod\nsp 200y", [R["tlk"][a]["sp"] for a, _, _ in arms]))
groups.append(("Toolik Hg\nsp200+tr75", [dict(events_per_yr=(Hg[k].get("sp_events", 0) + Hg[k].get("tr_events", 0)) / 275., safetynet_share_of_uptake=np.nan) for k in ("off", "sc", "scg2")]))
for k, (key, yl) in enumerate([("events_per_yr", "safety-net give-ups per year"), ("safetynet_share_of_uptake", "safety-net N debit / plant N uptake")]):
    for i, (g, ss) in enumerate(groups):
        for j, s in enumerate(ss):
            v = s.get(key); v = np.nan if v is None else v
            ax[k].bar(i + (j - 1) * 0.27, v, 0.27, color=arms[j][2], label=arms[j][1] if i == 0 else None)
    ax[k].set_xticks(range(len(groups))); ax[k].set_xticklabels([g for g, _ in groups], fontsize=7); ax[k].set_ylabel(yl)
ax[0].legend(fontsize=8); ax[1].text(len(groups) - 1, 0.01, "n/a", ha="center", fontsize=7)
fig.suptitle("Fig 68  n_uptake_shared_cap: give-ups and safety-net share (29f26b5d + patch; Toolik Hg = feat/hg-nextract)", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig68_nextract_sc_giveups.png", dpi=130); plt.close(fig)
# fig69: relative change vs base
vars_ = ["NPP", "GPP", "uptake_per_yr", "NETNMIN", "AVLN", "VEGNTOT_end", "SOC_end"]
fig, ax = plt.subplots(figsize=(12, 4.6)); W = 0.8 / len(vars_)
sets = [(f"{n} main", R["prod"][c], "main") for c, n in cases] + [("Toolik-prod sp", R["tlk"], "sp")]
cols = plt.cm.tab10(np.arange(len(vars_)))
for i, (n, A, st) in enumerate(sets):
    b = A["base"][st]; s = A["SC"][st]
    for j, v in enumerate(vars_):
        if b.get(v) and s.get(v) is not None:
            ax.bar(i + (j - len(vars_) / 2 + 0.5) * W, 100 * (s[v] / b[v] - 1), W, color=cols[j], label=v if i == 0 else None)
i = len(sets); hb, hs = Hg["off"], Hg["sc"]
hv = {"NPP": (hb["C"]["NPP"], hs["C"]["NPP"]), "uptake_per_yr": (hb["N"]["up_vasc"] + hb["N"]["up_nonvasc"], hs["N"]["up_vasc"] + hs["N"]["up_nonvasc"]), "NETNMIN": (hb["N"]["NETNMIN"], hs["N"]["NETNMIN"]), "AVLN": (hb["N"]["AVLN"], hs["N"]["AVLN"])}
for j, v in enumerate(vars_):
    if v in hv: ax.bar(i + (j - len(vars_) / 2 + 0.5) * W, 100 * (hv[v][1] / hv[v][0] - 1), W, color=cols[j])
ax.axhline(0, color="k", lw=0.6); ax.set_xticks(range(len(sets) + 1)); ax.set_xticklabels([s[0] for s in sets] + ["Toolik Hg tr 1946-75"], fontsize=8)
ax.set_ylabel("shared cap vs base (%)"); ax.legend(fontsize=7, ncol=4, loc="lower left")
ax.set_title("Fig 69  Shared cap alone vs base (SC+G2 is within 0.3% of SC): TVC ~-1% NPP, HPC -46/-49%, Toolik -77/-82%", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig69_nextract_sc_change.png", dpi=130); plt.close(fig)
# fig70: why: demand proxy (innuptake) vs realised soil uptake by PFT, Toolik Hg ref
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); p = np.arange(7)
for k, a in enumerate(("ref", "sc")):
    q = P[a]; real = np.array(q["NUPTAKEST"]) + np.array(q["NUPTAKELAB"])
    ax[k].bar(p - 0.2, q["INNUPTAKE"], 0.4, color="tab:red", label="INNUPTAKE (claim used for pro-rata)")
    ax[k].bar(p + 0.2, real, 0.4, color="tab:green", label="realised soil uptake (ST+LAB)")
    ax[k].set_xticks(p); ax[k].set_xticklabels([f"PFT{i}\n{'vasc' if i < 4 else 'moss'}" for i in p], fontsize=8); ax[k].set_ylabel("g N m$^{-2}$ yr$^{-1}$")
    ax[k].set_title(("Toolik Hg base (NC_ref)" if a == "ref" else "with shared cap (NE_sc)") + ", tr 1946-75", fontsize=9)
ax[0].legend(fontsize=8)
fig.suptitle("Fig 70  The claim is potential uptake: moss claims 0.88 g/yr each but uses 0.03-0.10, so pro-rata starves the vascular PFTs", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig70_nextract_sc_claims.png", dpi=130); plt.close(fig)
print("ok")
