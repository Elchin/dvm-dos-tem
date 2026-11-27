#!/usr/bin/env python3
"""Section 36 figures (n_uptake_shared_cap v2 = actual-uptake scaling) from data/nextract3/dataN2 (an_ne2.json,
an_ne2_hg.json, hg_scsum.txt) and the v1 Hg analysis (data/nextract2/dataNE/an_ne_hg.json)."""
import json, re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/nextract3/dataN2/"; F = "/workspace/hg/nloss/figs/"
R = json.load(open(D + "an_ne2.json")); H2 = json.load(open(D + "an_ne2_hg.json")); H1 = json.load(open("/workspace/hg/nloss/data/nextract2/dataNE/an_ne_hg.json"))
cases = [("HPC_Warming_nfeed", "HPC W"), ("HPC_NoWarming_nfeed", "HPC NoW"), ("TVC_Warming_nfeed", "TVC W"), ("TVC_NoWarming_nfeed", "TVC NoW")]
arms = [("base", "base", "0.6"), ("SC", "v1 shared cap", "tab:blue"), ("V2", "v2 actual-uptake scaling", "tab:green"), ("V2G2", "v2 + G2", "tab:orange")]
hg = {"base": H2["off2"], "SC": H1["sc"], "V2": H2["v2"], "V2G2": H2["v2g2"]}
# fig71 give-ups + SN share
groups = [(f"{n}\n{'spin 20y' if st == 'spin' else 'main 75y'}", {a: R["prod"][c][a][st] for a, _, _ in arms}) for c, n in cases for st in ("spin", "main")]
groups.append(("Toolik-prod\nsp 200y", {a: R["tlk"][a]["sp"] for a, _, _ in arms}))
groups.append(("Toolik Hg\nsp200+tr75", {a: dict(events_per_yr=(hg[a].get("sp_events", 0) + hg[a].get("tr_events", 0)) / 275.) for a, _, _ in arms}))
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4)); w = 0.2
for k, (key, yl) in enumerate([("events_per_yr", "safety-net give-ups per year"), ("safetynet_share_of_uptake", "safety-net N debit / plant N uptake")]):
    for i, (g, ss) in enumerate(groups):
        for j, (a, lab, col) in enumerate(arms):
            v = ss[a].get(key); v = np.nan if v is None else v
            ax[k].bar(i + (j - 1.5) * w, v, w, color=col, label=lab if i == 0 else None)
    ax[k].set_xticks(range(len(groups))); ax[k].set_xticklabels([g for g, _ in groups], fontsize=7); ax[k].set_ylabel(yl)
ax[0].legend(fontsize=8); ax[1].text(len(groups) - 1, 0.01, "n/a", ha="center", fontsize=7)
fig.suptitle("Fig 71  n_uptake_shared_cap v2 (split by actual uptake): give-ups and safety-net share -> ~0 everywhere, as v1", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig71_nextract2_giveups.png", dpi=130); plt.close(fig)
# fig72 % change vs base, v1 vs v2
vars_ = [("NPP", "NPP"), ("GPP", "GPP"), ("uptake_per_yr", "N uptake"), ("NETNMIN", "NETNMIN"), ("AVLN", "AVLN"), ("VEGNTOT_end", "VEGN end"), ("SOC_end", "SOC end")]
sets = [(f"{n} main", R["prod"][c], "main") for c, n in cases] + [("Toolik-prod sp", R["tlk"], "sp")]
def hgv(r):
    return {"NPP": r["C"]["NPP"], "GPP": r["C"]["GPP_last10"], "uptake_per_yr": r["N"]["up_vasc"] + r["N"]["up_nonvasc"], "NETNMIN": r["N"]["NETNMIN"], "AVLN": r["N"]["AVLN"], "SOC_end": r["C"].get("SOC")}
fig, ax = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True); W = 0.8 / len(vars_); cols = plt.cm.tab10(np.arange(len(vars_)))
for r_, (arm, ttl) in enumerate([("SC", "v1 shared cap (section 35)"), ("V2", "v2 actual-uptake scaling (this section)")]):
    a = ax[r_]
    for i, (n, A, st) in enumerate(sets):
        b, s = A["base"][st], A[arm][st]
        for j, (v, lab) in enumerate(vars_):
            if b.get(v) and s.get(v) is not None:
                a.bar(i + (j - len(vars_) / 2 + 0.5) * W, 100 * (s[v] / b[v] - 1), W, color=cols[j], label=lab if i == 0 else None)
    i = len(sets); hb, hs = hgv(hg["base"]), hgv(hg[arm])
    for j, (v, lab) in enumerate(vars_):
        if v in hb and hb[v] and hs.get(v) is not None:
            a.bar(i + (j - len(vars_) / 2 + 0.5) * W, 100 * (hs[v] / hb[v] - 1), W, color=cols[j])
    a.axhline(0, color="k", lw=0.6); a.set_ylabel("vs base (%)"); a.set_title(ttl, fontsize=9); a.set_ylim(-100, 260)
ax[0].legend(fontsize=7, ncol=7, loc="upper right")
ax[1].set_xticks(range(len(sets) + 1)); ax[1].set_xticklabels([s[0] for s in sets] + ["Toolik Hg tr 1946-75"], fontsize=8)
fig.suptitle("Fig 72  Change vs base: v2 keeps HPC NPP (+4/+5%) and TVC (-0.5/-1.1%); Toolik loses the ORGN-booked N (NPP -33/-38%)", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig72_nextract2_change.png", dpi=130); plt.close(fig)
# fig73 fraction of extraction removed + N closure
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
lab, frac, bnd = [], [], []
for c, n in cases:
    z = R["prod"][c]["V2"]["main"]["scsum"][-1]; lab.append(n + " main"); frac.append(1 - z["alloc"] / z["demand"]); bnd.append(z["bound"] / z["months"])
z = R["tlk"]["V2"]["sp"]["scsum"][-1]; lab.append("Toolik-prod sp"); frac.append(1 - z["alloc"] / z["demand"]); bnd.append(z["bound"] / z["months"])
for l in open(D + "hg_scsum.txt"):
    if l.startswith("N2_v2_C"):
        m = re.search(r"months=(\d+) bound_months=(\d+) demand_gm2=(\S+) allocated_gm2=(\S+)", l); mo, bm, d, al = int(m[1]), int(m[2]), float(m[3]), float(m[4])
        lab.append("Toolik Hg tr"); frac.append(1 - al / d); bnd.append(bm / mo)
x = np.arange(len(lab)); ax[0].bar(x - 0.2, np.array(frac) * 100, 0.4, color="tab:green", label="share of actual extraction removed")
ax[0].bar(x + 0.2, np.array(bnd) * 100, 0.4, color="tab:gray", label="months with >= 1 layer scaled")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=7, rotation=15); ax[0].set_ylabel("%"); ax[0].legend(fontsize=8)
ax[0].set_title("v2 scaling: how much and how often", fontsize=9)
cl_lab, cl = [], {a: [] for a, _, _ in arms}
for c, n in cases:
    cl_lab.append(n)
    for a, _, _ in arms: cl[a].append(abs(R["prod"][c][a]["main"]["closure"]["N_resid_mean"]))
cl_lab.append("Toolik-prod")
for a, _, _ in arms: cl[a].append(abs(R["tlk"][a]["sp"]["closure"]["N_resid_mean"]))
cl_lab.append("Toolik Hg tr")
for a, _, _ in arms: cl[a].append(abs(hg[a]["closure"]["N_resid_mean_gm2yr"]))
x = np.arange(len(cl_lab))
for j, (a, l, col) in enumerate(arms): ax[1].bar(x + (j - 1.5) * 0.2, cl[a], 0.2, color=col, label=l)
ax[1].set_yscale("log"); ax[1].set_xticks(x); ax[1].set_xticklabels(cl_lab, fontsize=8); ax[1].set_ylabel("|mean yearly N residual| (g N m$^{-2}$ yr$^{-1}$)")
ax[1].axhline(1e-3, color="r", lw=0.6, ls="--"); ax[1].legend(fontsize=7); ax[1].set_title("N closure: v2 leaks 3-7e-3 at Toolik (open defect)", fontsize=9)
fig.suptitle("Fig 73  v2 removes 23-62% of the actual extraction; N closes at HPC/TVC, a small systematic soil-side gain at Toolik", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig73_nextract2_scaling_closure.png", dpi=130); plt.close(fig)
print("ok", dict(zip(lab, np.round(np.array(frac) * 100, 1))), dict(zip(lab, np.round(np.array(bnd) * 100, 1))))
