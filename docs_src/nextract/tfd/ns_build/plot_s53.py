#!/usr/bin/env python3
"""Section 53 figures (an53.json; K3P2 pair on the section 52 B config, A thawfrac_decomp 0 vs B 1, 200 sp years,
years 150-199). fig100: monthly net N mineralisation cycle and the annual series vs the 0.42 target / 0.3-0.9 band;
fig101: column summary A vs B, soil C pools and their drift."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/tfd/an53.json")); A, B = O["A"], O["B"]; F = "/workspace/hg/nloss/figs/"
cA, cB = "C3", "C0"; mo = "J F M A M J J A S O N D".split(); x = np.arange(12); yr = np.arange(200)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
ax[0].bar(x - 0.2, A["NETNMIN_monthly"], 0.4, color=cA, label=f"A thawfrac_decomp 0 (Nov-Apr {A['NETNMIN_winter']*1000:.2f} mg, {A['NETNMIN_winter_share']*100:.1f}%)")
ax[0].bar(x + 0.2, B["NETNMIN_monthly"], 0.4, color=cB, label=f"B thawfrac_decomp 1 (Nov-Apr {B['NETNMIN_winter']*1000:.2f} mg, {B['NETNMIN_winter_share']*100:.1f}%)")
ax[0].axvspan(-0.5, 3.5, color="0.92", zorder=0); ax[0].axvspan(9.5, 11.5, color="0.92", zorder=0)
ax[0].set_xticks(x); ax[0].set_xticklabels(mo); ax[0].set_ylabel("net N mineralisation g N m$^{-2}$ month$^{-1}$"); ax[0].legend(fontsize=7.5)
ax[0].set_title("Monthly net N min, years 150-199 (grey: Nov-Apr)\nB adds May, Sep-Oct (shoulder months), winter stays ~0", fontsize=9)
ax[1].plot(yr, A["NETNMIN_series"], color=cA, lw=0.8, label=f"A, mean {A['NETNMIN']:.3f}"); ax[1].plot(yr, B["NETNMIN_series"], color=cB, lw=0.8, label=f"B, mean {B['NETNMIN']:.3f}")
ax[1].axhspan(0.3, 0.9, color="g", alpha=0.12, label="target band 0.3-0.9"); ax[1].axhline(0.42, color="g", ls="--", label="target 0.42")
ax[1].axvspan(150, 199, color="y", alpha=0.15); ax[1].set_xlabel("sp year"); ax[1].set_ylabel("net N min g N m$^{-2}$ yr$^{-1}$"); ax[1].legend(fontsize=7.5); ax[1].set_ylim(0, 1.0)
ax[1].set_title(f"Annual net N min: A {A['NETNMIN']:.3f} -> B {B['NETNMIN']:.3f} ({(B['NETNMIN']/A['NETNMIN']-1)*100:+.0f}%), still below the band", fontsize=9)
ax[2].plot(yr, np.array(A["series"]["AVLN"]), color=cA, label="AVLN A"); ax[2].plot(yr, np.array(B["series"]["AVLN"]), color=cB, label="AVLN B")
a2 = ax[2].twinx(); a2.plot(yr, A["series"]["uptake"], color=cA, alpha=0.4, lw=0.8, label="veg uptake A"); a2.plot(yr, B["series"]["uptake"], color=cB, alpha=0.4, lw=0.8, label="veg uptake B")
ax[2].set_xlabel("sp year"); ax[2].set_ylabel("AVLN g N m$^{-2}$ (Dec)"); a2.set_ylabel("plant N uptake g N m$^{-2}$ yr$^{-1}$"); ax[2].legend(fontsize=7.5, loc="upper left"); a2.legend(fontsize=7.5, loc="lower right")
ax[2].set_title(f"AVLN {A['soil']['AVLN']:.3f} -> {B['soil']['AVLN']:.3f}; uptake {A['uptake']:.3f} -> {B['uptake']:.3f} (organic {A['NUPTAKEORG']:.3f} -> {B['NUPTAKEORG']:.3f})", fontsize=9)
fig.suptitle("Section 53 TFD: thawfrac_decomp, K3P2 Toolik-prod sp200 (section 52 B config: cnevena-0 copy, veg_rm_n_release 1, n_cut_cn_neutral 1); diagnostic, not adopted", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig100_tfd_netmin.png", dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
q = [("NPP tot/100", A["NPP_tot"] / 100, B["NPP_tot"] / 100), ("GPP tot/100", A["GPP_tot"] / 100, B["GPP_tot"] / 100), ("RH/100", A["RH"] / 100, B["RH"] / 100),
     ("uptake", A["uptake"], B["uptake"]), ("org uptake", A["NUPTAKEORG"], B["NUPTAKEORG"]), ("sedge upt", A["uptake_pft"][1], B["uptake_pft"][1]),
     ("sedge NPP/100", A["NPP_pft"][1] / 100, B["NPP_pft"][1] / 100), ("sphag NPP/10", A["NPP_pft"][6] / 10, B["NPP_pft"][6] / 10), ("net N min", A["NETNMIN"], B["NETNMIN"])]
for i, (n, a, b) in enumerate(q):
    ax[0].bar(i - 0.2, a, 0.4, color=cA, label="A" if i == 0 else None); ax[0].bar(i + 0.2, b, 0.4, color=cB, label="B" if i == 0 else None)
    ax[0].text(i + 0.2, b + 0.03, f"{b/a*100-100:+.1f}%", ha="center", fontsize=7)
ax[0].set_xticks(range(len(q))); ax[0].set_xticklabels([n for n, _, _ in q], fontsize=7, rotation=20); ax[0].legend(fontsize=8); ax[0].set_ylabel("g m$^{-2}$ yr$^{-1}$ (scaled where noted)")
ax[0].set_title(f"Years 150-199 (labels: B vs A). Organic share {A['org_share_gram']*100:.1f}% -> {B['org_share_gram']*100:.1f}%; give-ups {sum(A['giveups_pft'])}/{sum(B['giveups_pft'])}; debt 0", fontsize=9)
ks = ["SHLWC", "DEEPC", "MINEC", "SOMRAWC", "SOMA", "SOMPR", "SOMCR"]
for i, k in enumerate(ks):
    ax[1].bar(i - 0.2, A["soil"][k] / 1000, 0.4, color=cA, label="A" if i == 0 else None); ax[1].bar(i + 0.2, B["soil"][k] / 1000, 0.4, color=cB, label="B" if i == 0 else None)
    ax[1].text(i, max(A["soil"][k], B["soil"][k]) / 1000 + 1.5, f"{B['soil'][k]-A['soil'][k]:+.0f}", ha="center", fontsize=7)
ax[1].set_xticks(range(len(ks))); ax[1].set_xticklabels(ks, fontsize=8); ax[1].set_ylabel("kg C m$^{-2}$"); ax[1].legend(fontsize=8)
ax[1].set_title(f"Soil C pools (labels B - A, g C). Total {A['soil']['SOC_pools']/1000:.2f} -> {B['soil']['SOC_pools']/1000:.2f} kg", fontsize=9)
ax[2].plot(yr, np.array(A["series"]["SOC_pools"]) / 1000, color=cA, label=f"total SOC A (drift {A['drift']['SOC_pools']:+.1f} g/yr)"); ax[2].plot(yr, np.array(B["series"]["SOC_pools"]) / 1000, color=cB, label=f"total SOC B (drift {B['drift']['SOC_pools']:+.1f} g/yr)")
a2 = ax[2].twinx(); a2.plot(yr, np.array(A["series"]["MINEC"]) / 1000, color=cA, ls=":", label=f"MINEC A ({A['drift']['MINEC']:+.1f})"); a2.plot(yr, np.array(B["series"]["MINEC"]) / 1000, color=cB, ls=":", label=f"MINEC B ({B['drift']['MINEC']:+.1f})")
ax[2].axvspan(150, 199, color="y", alpha=0.15); ax[2].set_xlabel("sp year"); ax[2].set_ylabel("total SOC kg C m$^{-2}$ (solid)"); a2.set_ylabel("MINEC kg C m$^{-2}$ (dotted)")
ax[2].legend(fontsize=7.5, loc="upper right"); a2.legend(fontsize=7.5, loc="lower left")
ax[2].set_title(f"Max |annual residual| years 1-199: N A {A['Nres_max']:.1e} B {B['Nres_max']:.1e}; C eco A {A['Cres_eco_max']:.3f} B {B['Cres_eco_max']:.3f} g", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig101_tfd_summary.png", dpi=130); print("ok")
