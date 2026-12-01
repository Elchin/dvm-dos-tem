#!/usr/bin/env python3
"""Section 76 figures 144-146 (from data76/*.json)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data76/"; O = "/workspace/hg/nloss/figs/"
m = json.load(open(D + "mnpp76.json")); tu = json.load(open(D + "thermal76u.json"))
# fig144
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
mk = {"lichen": "o", "feather": "s", "sphag": "^"}; col = {"F1": "C0", "IM": "C1", "F1K": "C3"}
for s in m:
    if s not in col: continue
    for p in mk:
        y = m[s][p]["y21_40"]; ax[0].scatter(y["tau_implied_1_over_12cfall"], y["C_over_NPP_yr"], marker=mk[p], c=col[s], s=60, label=f"{s} {p}")
mx = 7; ax[0].plot([0, mx], [0, mx], "k--", lw=1); ax[0].set_xlabel("1/(12 cfall)  [yr], cfall is a monthly fraction"); ax[0].set_ylabel("model C / NPP  [yr] (y21-40)")
ax[0].set_title("residence time = 1/(12 cfall): 4% agreement"); ax[0].legend(fontsize=6, ncol=3)
for s, c in col.items():
    tot = sum(np.array(m[s][p]["C_by_year"]) for p in mk); ax[1].plot(range(1, 41), tot, c=c, label=s)
ax[1].set_xlabel("year of sp40"); ax[1].set_ylabel("moss C, 3 PFT sum [gC m-2]"); ax[1].set_title("F1K = cfall to field turnover 0.17 /yr"); ax[1].legend()
for s, c in col.items():
    tot = sum(np.array(m[s][p]["NPP_by_year"]) for p in mk); ax[2].plot(range(1, 41), tot, c=c, label=s)
ax[2].set_xlabel("year of sp40"); ax[2].set_ylabel("moss NPP, 3 PFT sum [gC m-2 yr-1]"); ax[2].set_title("NPP falls as C rises (Rm grows, GPP saturates)"); ax[2].legend()
plt.tight_layout(); plt.savefig(O + "hg_t2_fig144_moss_residence_cfall.png", dpi=130); plt.close()
# fig145 reconciliation
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6)); cf, d = 0.45, 0.02
rows = [("model C 17 (F1 total)", 17.5), ("model C 21", 21), ("F1K C 38", 38), ("Toolik wet sedge, 12 g DM", 12 * cf), ("Sag wet sedge, 140 g DM", 140 * cf), ("MAT low (112 g DM)", 112 * cf), ("MAT high (238 g DM)", 238 * cf)]
bd = [c / (cf * d * 1000) for _, c in rows]; y = np.arange(len(rows))
ax[0].barh(y, bd, color=["C0", "C0", "C3", "C2", "C2", "C4", "C4"]); ax[0].axvspan(14, 30, color="orange", alpha=0.3, label="literature live-moss 14-30 kg m-3")
ax[0].set_yticks(y); ax[0].set_yticklabels([r for r, _ in rows], fontsize=8); ax[0].set_xlabel("moss_bulkden that makes the 2 cm layer match [kg m-3]"); ax[0].legend(fontsize=7); ax[0].set_title("bulkden needed for 2 cm (cfrac 0.45)")
for i, b in enumerate(bd): ax[0].text(b + 0.3, i, f"{b:.1f}", va="center", fontsize=8)
for bk, c in zip((14, 20, 25, 30), ("C0", "C1", "C2", "C3")): ax[1].plot([1, 2, 3], [bk * cf * t * 10 for t in (1, 2, 3)], marker="o", c=c, label=f"{bk} kg m-3")
ax[1].axhspan(17, 21, color="grey", alpha=0.3, label="model moss C 17-21"); ax[1].set_xlabel("moss thickness [cm]"); ax[1].set_ylabel("moss C needed [gC m-2]"); ax[1].set_title("C needed for 1-3 cm of live moss"); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(O + "hg_t2_fig145_moss_bulkden_reconcile.png", dpi=130); plt.close()
# fig146 thermal
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); nm = {"U2D": "moss_dyn 2 default (0.1 cm)", "U0": "fixed 1 cm", "U22": "fixed 2 cm"}
ds = [0.02, 0.05, 0.10, 0.20, 0.30, 0.50]
for s in ("U2D", "U0", "U22"):
    ax[0].plot([tu[s]["T_JJA"][f"{x:.2f}"] for x in ds], [-x * 100 for x in ds], marker="o", label=nm[s]); ax[1].plot([tu[s]["T_annual"][f"{x:.2f}"] for x in ds], [-x * 100 for x in ds], marker="o", label=nm[s])
ax[0].set_title("JJA T below moss top, y21-40"); ax[1].set_title("annual-mean T"); [a.set_xlabel("T [C]") or a.set_ylabel("depth [cm]") for a in ax[:2]]; ax[0].legend(fontsize=7)
ald = [tu[s]["ALD_y21_40_m"] * 100 for s in ("U2D", "U0", "U22")]; ax[2].bar(range(3), ald, color=["C0", "C1", "C2"]); ax[2].set_xticks(range(3)); ax[2].set_xticklabels(["0.1 cm\n(moss_dyn 2)", "1 cm\nfixed", "2 cm\nfixed"]); ax[2].set_ylabel("ALD y21-40 [cm]"); ax[2].set_title("thaw depth (wt build, transient from F1 restart)")
for i, a in enumerate(ald): ax[2].text(i, a + 1, f"{a:.1f}", ha="center")
plt.tight_layout(); plt.savefig(O + "hg_t2_fig146_moss_thickness_thermal.png", dpi=130); plt.close()
print("ok")
