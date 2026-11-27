#!/usr/bin/env python3
"""Section 42 figures (NORG runs): fig84 uptake vs targets + organic share, fig85 closure/debt, fig86 changes + T5."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/norg/an_ng.json"; F = "/workspace/hg/nloss/figs/"
R = json.load(open(D)); TL, HG, T5 = R["tlk"], R["hg"], R["t5"]
PFT = ["Decid", "Sedges", "Grasses", "Forbs", "Lichens", "Feather", "Sphag"]; TGT = {0: 0.04, 1: 1.76, 2: 0.38, 3: 0.09}
# ---- fig84 ----
cases = [("Toolik R", TL["NG_R"]), ("Toolik K3", TL["NG_K3"]), ("Toolik A5K3", TL["NG_A5K3"]), ("Hg R S", HG["ngRf"]["S"]), ("Hg R C", HG["ngRf"]["C"])]
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [2.2, 1]})
w = 0.15; x = np.arange(7)
for i, (nm, c) in enumerate(cases):
    up = np.array(c["uptake_pft"][:7]); org = np.array((c["norg_pft"] or [0] * 7)[:7] + [0] * (7 - len(c["norg_pft"][:7])))
    xx = x + (i - 2) * w
    ax[0].bar(xx, org, w, color=plt.cm.tab10(i), alpha=0.9, label=f"{nm} organic (total {c['uptake']:.2f})")
    ax[0].bar(xx, up - org, w, bottom=org, color=plt.cm.tab10(i), alpha=0.35, hatch="//", edgecolor="k", lw=0.3)
for k, t in TGT.items(): ax[0].plot([k - 0.4, k + 0.4], [t, t], "k-", lw=2.5)
ax[0].plot([], [], "k-", lw=2.5, label="target (total 2.33)"); ax[0].bar([], [], color="grey", alpha=0.35, hatch="//", label="mineral part (hatched)")
ax[0].set_xticks(x); ax[0].set_xticklabels(PFT); ax[0].set_ylabel("N uptake g N m$^{-2}$ yr$^{-1}$ (last 50 yr / tr mean)")
ax[0].set_title("NORG uptake per PFT vs Calibration-expert targets"); ax[0].legend(fontsize=7.5)
nm2 = [n for n, _ in cases]; sh = [c["org_share_gram"] for _, c in cases]
ax[1].axhspan(0.30, 0.70, color="g", alpha=0.15, label="gate 30-70%"); ax[1].bar(range(len(sh)), sh, color=[plt.cm.tab10(i) for i in range(len(sh))])
for i, s in enumerate(sh): ax[1].text(i, s + 0.01, f"{s:.2f}", ha="center", fontsize=8)
ax[1].set_xticks(range(len(sh))); ax[1].set_xticklabels(nm2, rotation=30, fontsize=8); ax[1].set_ylim(0, 1.1)
ax[1].set_title("Organic share of graminoid uptake"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig84_norg_uptake_share.png", dpi=130); plt.close(fig)
# ---- fig85 ----
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for nm, s, st in [("Hg R S (binNXNORG, no safety-net org debit)", HG["ngR"]["S"]["Nres_series"], "-"), ("Hg R S (binNXNORG2, fixed)", HG["ngRf"]["S"]["Nres_series"], "-"),
                  ("Toolik K3P2 (veg give-up yr 197)", TL["NG_K3P2"]["Nres_series"], "--"), ("Toolik R", TL["NG_R"]["Nres_series"], ":")]:
    ax[0].plot(np.arange(2, len(s) + 2), s, st, label=nm, lw=1.2)
ax[0].set_xlabel("spin-up year"); ax[0].set_ylabel("annual N residual g N m$^{-2}$ (dStock - (in - out))"); ax[0].set_title("N closure incl. organic uptake flux"); ax[0].legend(fontsize=8)
for nm, dd, st in [("Toolik NS3 (mode 3)", TL["NS3"]["debt"], "-"), ("Hg ns3 S", HG["ns3"]["S"]["debt"], "--"), ("Toolik NORG R", TL["NG_R"]["debt"], ":"), ("Hg NORG R S", HG["ngRf"]["S"]["debt"], "-.")]:
    for k in ["0", "2", "3"]:
        if k in dd: ax[1].plot(np.arange(1, len(dd[k]) + 1), dd[k], st, color=plt.cm.tab10(int(k)), label=f"{nm} {PFT[int(k)]}")
ax[1].set_xlabel("spin-up year"); ax[1].set_ylabel("per-PFT N debt g N m$^{-2}$"); ax[1].set_title("Debt: mode 3 grows (flagged); NORG stays 0"); ax[1].legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig85_norg_closure_debt.png", dpi=130); plt.close(fig)
# ---- fig86 ----
V = ["NPP", "GPP", "uptake", "NETNMIN", "AVLN", "ORGN", "VEGNTOT", "LAI"]
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
def rel(a, b, v): return 100 * (a[v] / b[v] - 1) if a.get(v) is not None and b.get(v) else np.nan
x = np.arange(len(V))
for i, (nm, a) in enumerate([("R", TL["NG_R"]), ("K3", TL["NG_K3"]), ("A5K3", TL["NG_A5K3"])]):
    ax[0].bar(x + (i - 1) * 0.27, [rel(a, TL["base"], v) for v in V], 0.27, label=f"Toolik {nm} vs base")
    ax[0].scatter(x + (i - 1) * 0.27, [rel(a, TL["NS3"], v) for v in V], color="k", marker="_" if i else "x", s=60, zorder=3, label="vs mode 3 (NS3)" if i == 0 else None)
ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xticks(x); ax[0].set_xticklabels(V, rotation=30); ax[0].set_ylabel("% change"); ax[0].set_title("Toolik-prod sp200: NORG vs base (bars) / mode 3 (marks)"); ax[0].legend(fontsize=7)
V2 = ["NPP", "uptake", "NETNMIN", "AVLN", "ORGN", "VEGNTOT", "LAI"]; x2 = np.arange(len(V2))
for i, st in enumerate(["S", "C"]):
    ax[1].bar(x2 + (i - 0.5) * 0.35, [rel(HG["ngRf"][st], HG["off2"][st], v) for v in V2], 0.35, label=f"Hg R {st} vs off2 (base)")
    ax[1].scatter(x2 + (i - 0.5) * 0.35, [rel(HG["ngRf"][st], HG["ns3"][st], v) for v in V2], color="k", marker="x", zorder=3, label="vs ns3" if i == 0 else None)
ax[1].axhline(0, color="k", lw=0.5); ax[1].set_xticks(x2); ax[1].set_xticklabels(V2, rotation=30); ax[1].set_yscale("symlog", linthresh=10); ax[1].set_title("Hg (CMT06, bnf 0.15): NORG R vs off2 / ns3"); ax[1].legend(fontsize=7)
V3 = ["NPP", "GPP", "ORGN", "AVLN", "VEGNTOT", "NETNMIN", "NUPTAKEST"]; x3 = np.arange(len(V3))
ax[2].bar(x3 - 0.2, [100 * T5["NORG_R"][v]["max_rel"] for v in V3], 0.4, label="NORG R: 120+80 restart vs 200")
ax[2].bar(x3 + 0.2, [100 * T5["mode3"][v]["max_rel"] for v in V3], 0.4, label="mode 3 alone (reference)")
ax[2].set_yscale("log"); ax[2].set_xticks(x3); ax[2].set_xticklabels(V3, rotation=30); ax[2].set_ylabel("max relative diff over last 80 yr, %"); ax[2].set_title("T5 fresh-start vs restart agreement (Toolik)"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig86_norg_changes_t5.png", dpi=130); plt.close(fig)
print("ok")
