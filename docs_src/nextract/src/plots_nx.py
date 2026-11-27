#!/usr/bin/env python3
"""NEXTRACT figures 65-67 from data/nextract/an_nx.json (+ cap_est.json)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/nextract/"; F = "/workspace/hg/nloss/figs/"
R = json.load(open(D + "an_nx.json"))
P = [("TVC_W", "TVC_Warming_nfeed"), ("TVC_NW", "TVC_NoWarming_nfeed"), ("HPC_W", "HPC_Warming_nfeed"), ("HPC_NW", "HPC_NoWarming_nfeed")]
def g(arm, c, st): return R[arm][c][st] if c in R[arm] else None
# ---- fig 65
lab, sk, th, sh, skG1, shG1 = [], [], [], [], [], []
for n, c in P:
    for st in ("spin", "main"):
        s = g("base", c, st); s1 = g("G1", c, st)
        lab.append(f"{n}\n{st} {s['nyr']}y"); sk.append(s["skipped_month_frac_per_yr"]); th.append(100 * s["skipped_frac_of_thawed_season"])
        sh.append(100 * s["safetynet_share_of_uptake"]); skG1.append(s1["skipped_month_frac_per_yr"]); shG1.append(100 * s1["safetynet_share_of_uptake"])
t = R["tlk"]["D"]["sp"]; t1 = R["tlk"]["G1"]["sp"]
lab.append("Toolik-prod\nsp 200y"); sk.append(t["skipped_month_frac_per_yr"]); th.append(np.nan); sh.append(100 * t["safetynet_share_of_uptake"])
skG1.append(t1["skipped_month_frac_per_yr"]); shG1.append(100 * t1["safetynet_share_of_uptake"])
x = np.arange(len(lab)); fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
ax[0].bar(x - 0.2, sk, 0.4, label="production 29f26b5d (legacy give-up)", color="C3"); ax[0].bar(x + 0.2, skG1, 0.4, label="G1 n_extract_limiter 1 (copy)", color="C0")
for i, v in enumerate(th):
    if np.isfinite(v): ax[0].text(x[i] - 0.2, sk[i] + 0.01, f"{v:.0f}%", ha="center", fontsize=7, color="C3")
ax[0].set_ylabel("skipped soil month-fractions per yr  sum(1 - t0)/yr"); ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=7)
ax[0].set_title("(a) soil-integrator give-ups (label: % of thawed season)", fontsize=9); ax[0].legend(fontsize=7)
ax[1].bar(x - 0.2, sh, 0.4, color="C3", label="production 29f26b5d"); ax[1].bar(x + 0.2, shG1, 0.4, color="C0", label="G1 (copy)")
ax[1].set_ylabel("% of plant N uptake debited by the safety net (from ORGN)"); ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=7)
ax[1].set_title("(b) share of plant N uptake supplied by the safety net", fontsize=9); ax[1].legend(fontsize=7)
fig.suptitle("Fig 65 NEXTRACT: give-up frequency and safety-net N share in production v5q-gpp-fleaf2 29f26b5d (prod case set S22/S21H + Toolik CMT06 prod-format copy)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig65_nextract_prod_giveup.png", dpi=130); plt.close(fig)
# ---- fig 66
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
for c, col in (("HPC_Warming_nfeed", "C1"), ("HPC_NoWarming_nfeed", "C2")):
    r = R["D"][c]["main"]["diag_ratios"]; ax[0].hist(r, bins=np.linspace(0.8, 1.6, 33), alpha=0.6, color=col, label=f"{c} main (n={len(r)})")
r = R["tlk"]["D"]["sp"]["diag_ratios"]; ax[0].hist(r, bins=np.linspace(0.8, 1.6, 33), alpha=0.5, color="C4", label=f"Toolik-prod sp (n={len(r)})")
ax[0].axvline(1.0, color="k", ls="--"); ax[0].axvline(0.95, color="k", ls=":")
ax[0].text(1.32, ax[0].get_ylim()[1] * 0.55, "> 1: prepareIntegration falls back to the\nraw per-layer extraction (no layer limit)", fontsize=7)
ax[0].set_xlabel("month's total root+moss N extraction / month-start column AVLN (give-up months)"); ax[0].set_ylabel("events"); ax[0].legend(fontsize=7, loc="upper right")
ax[0].set_title("(a) extraction vs column AVLN at give-up (sum of per-PFT 0.95 caps can exceed 1)", fontsize=9)
mon = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
for k, (lab_, s, col) in enumerate((("HPC_W main", R["base"]["HPC_Warming_nfeed"]["main"], "C1"), ("HPC_NW main", R["base"]["HPC_NoWarming_nfeed"]["main"], "C2"), ("Toolik-prod sp", R["tlk"]["D"]["sp"], "C4"))):
    h = np.array([s["months_hist"][str(i)] for i in range(12)]) / s["nyr"]
    ax[1].bar(np.arange(12) + (k - 1) * 0.27, h, 0.27, color=col, label=lab_)
ax[1].set_xticks(range(12)); ax[1].set_xticklabels(mon); ax[1].set_ylabel("give-ups per yr"); ax[1].legend(fontsize=7)
ax[1].set_title("(b) month of give-up (legacy, production binary)", fontsize=9)
fig.suptitle("Fig 66 NEXTRACT: why production gives up: over-extraction against month-start AVLN (soil_giveup_diag 1, outputs bit-identical)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig66_nextract_overextraction.png", dpi=130); plt.close(fig)
# ---- fig 67
V = [("NPP", "NPP"), ("NPP_last10", "NPP last10"), ("GPP", "GPP"), ("VEGNTOT_end", "VEGN end"), ("ORGN_end", "SOILORGN end"), ("AVLN_end", "AVLN end"), ("RHSOM", "RH"), ("NETNMIN", "NETNMIN"), ("uptake_per_yr", "N uptake"), ("SOC_end", "SOC end")]
S = [(n, R["base"][c]["main"], R["G1"][c]["main"], R["G2"][c]["main"]) for n, c in P] + [("Toolik-prod", R["tlk"]["D"]["sp"], R["tlk"]["G1"]["sp"], R["tlk"]["G2"]["sp"])]
fig, ax = plt.subplots(1, 1, figsize=(14, 4.8)); w = 0.08; x = np.arange(len(V))
for k, (n, b, g1, g2) in enumerate(S):
    d1 = [100 * (g1[v] / b[v] - 1) if v in b and v in g1 and b[v] else np.nan for v, _ in V]
    d2 = [100 * (g2[v] / b[v] - 1) if v in b and v in g2 and b[v] else np.nan for v, _ in V]
    ax.bar(x + (2 * k - 4.5) * w, d1, w, color=f"C{k}", label=f"{n} G1")
    ax.bar(x + (2 * k - 3.5) * w, d2, w, color=f"C{k}", alpha=0.45, hatch="//", label=f"{n} G2+negpool")
ax.axhline(0, color="k", lw=0.6); ax.set_xticks(x); ax.set_xticklabels([l for _, l in V]); ax.set_ylabel("% change vs production legacy")
ax.set_ylim(-15, 55); ax.legend(fontsize=6, ncol=5)
ax.set_title("Fig 67 NEXTRACT: what removing the give-up changes (existing default-off switches on copies; prod main 75 y means / end, Toolik-prod sp 200 y)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig67_nextract_g1g2_effect.png", dpi=130); plt.close(fig)
print("ok")
