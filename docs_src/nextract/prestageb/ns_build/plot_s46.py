#!/usr/bin/env python3
"""Section 46 figures (read-only data, an46.json). fig90: model net N mineralisation vs the buried-bag obs (Shaver et al.
2014 Table 5.2: Sag River wet sedge 0.43, LTER acidic tussock 0.42, annual Aug-Aug): (a) column NETNMIN last-50-yr per
run, (b) Toolik-prod CS2_K3P2 bag-year (Aug yr-index 195 - Jul 196) net mineralisation by depth, (c) its monthly course.
fig91: sedge N: (a) per-PFT uptake vs Nuptake target, (b) Hg sedge compartment structural N vs VegStructuralNitrogen,
(c) sedge demand C:N actually used by the model (c2neven = (cnevenb + cnevena*EET/PET)*(1+0.000519*CO2)) vs target C:N."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/prestageb/an46.json")); F = "/workspace/hg/nloss/figs/"
A = O["A"]; cols = [k for k in A if "per layer" not in k]
fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))
v = [A[k]["NETNMIN"] for k in cols]; ax[0].barh(range(len(cols)), v, color=["C0"] * 5 + ["C2"] * 3)
for i, x in enumerate(v): ax[0].text(x + 0.005, i, f"{x:.3f} ({0.43/x:.1f}x below)", va="center", fontsize=8)
ax[0].axvline(0.43, color="k", ls="--", label="obs wet sedge 0.43 (Sag R., 1985-89)"); ax[0].axvline(0.42, color="0.5", ls=":", label="obs LTER acidic tussock 0.42")
ax[0].set_yticks(range(len(cols))); ax[0].set_yticklabels(cols, fontsize=8); ax[0].invert_yaxis(); ax[0].set_xlabel("net N mineralisation g N m$^{-2}$ yr$^{-1}$ (whole column, last 50 yr)")
ax[0].set_title("Column NETNMIN vs buried-bag annual net min"); ax[0].legend(fontsize=7.5, loc="lower right"); ax[0].set_xlim(0, 0.6)
P = A["CS2_K3P2 (L2) per layer"]; typ = np.array(P["layer_type"]); dz = np.array(P["layer_dz"]) * 100; zb = np.array(P["layer_ztop_below_moss"]) * 100; a = np.array(P["layer_annual"])
m = (typ > 0) & (zb < 70); colr = {1: "C1", 2: "C5", 3: "0.5"}
ax[1].barh(zb[m] + dz[m] / 2, a[m], height=dz[m] * 0.9, color=[colr[t] for t in typ[m]])
ax[1].invert_yaxis(); ax[1].set_ylabel("depth below moss (cm)"); ax[1].set_xlabel("bag-year net N min per layer, g N m$^{-2}$")
ax[1].set_title(f"Toolik-prod CS2_K3P2, bag year Aug-Jul\norganic {P['organic_total']:.3f}, 0-10 cm {P['top10']:.3f}, column {P['bag_year_column']:.3f} g N", fontsize=9)
for c in (10, 15, 20): ax[1].axhline(c, color="0.8", ls=":")
ax[1].text(0.35, 0.97, "orange shallow organic, brown deep organic, grey mineral\n(organic horizon 33.6 cm; moss layer excluded)", transform=ax[1].transAxes, va="top", fontsize=7.5)
mo = ["Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul"]
ax[2].bar(mo, P["monthly_col"], color=["C3" if x < 0 else "C0" for x in P["monthly_col"]])
ax[2].set_ylabel("column net N min, g N m$^{-2}$ month$^{-1}$"); ax[2].set_title("Monthly: zero Nov-May (getNetmin gate ts > 0)\nobs: net min mostly in winter, immobilisation in summer (Shaver 2014)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig90_netmin_buriedbag.png", dpi=130); plt.close(fig)
# fig91
B = O["B"]; T = O["targets"]; PFT = ["Decid", "Sedges", "Grasses", "Forbs", "Lichens", "Feather", "Sphag"]
fig, ax = plt.subplots(1, 3, figsize=(18, 5.4)); runs = ["Toolik-prod NORG R", "Toolik-prod CS2_K3P2 (L2, s45)", "Hg NORG R (sp200)", "Hg NORG K3 (sp200)"]
w = 0.18; x = np.arange(4)
for j, r in enumerate(runs):
    u = np.array(B[r]["uptake_total"][:4]); o = np.array(B[r]["NUPTAKEORG"][:4])
    ax[0].bar(x + (j - 1.5) * w, u, w, label=f"{r} (hatched: organic)", color=f"C{j}"); ax[0].bar(x + (j - 1.5) * w, o, w, color="none", hatch="///", edgecolor="k", lw=0)
ax[0].scatter(x, T["nup"][:4], marker="_", s=600, color="k", zorder=5, label="pyddt CMT06 Nuptake target")
ax[0].set_xticks(x); ax[0].set_xticklabels(PFT[:4]); ax[0].set_ylabel("N uptake g N m$^{-2}$ yr$^{-1}$ (ST+LAB; organic part hatched)"); ax[0].legend(fontsize=7); ax[0].set_title("Vascular uptake vs target (last 50 yr)")
H = B["Hg NORG R (sp200)"]; lab = ["leaf N", "root N"]; mv = [H["VEGNSTR_leaf"][1], H["VEGNSTR_root"][1]]; tv = [T["nl"][1], T["nr"][1]]
ax[1].bar(np.arange(2) - 0.2, tv, 0.4, color="0.6", label="target (VegStructuralNitrogen)"); ax[1].bar(np.arange(2) + 0.2, mv, 0.4, color="C2", label="Hg NORG R, last 50 yr")
for i in range(2): ax[1].text(i + 0.2, mv[i] + 0.05, f"{mv[i]:.2f} ({mv[i]/tv[i]:.1f}x)", ha="center", fontsize=8)
ax[1].set_xticks(range(2)); ax[1].set_xticklabels(lab); ax[1].set_ylabel("sedge structural N g N m$^{-2}$")
ax[1].set_title(f"Hg sedge: leaf C ≈ LAI/SLA = {H['leafC_from_LAI'][1]:.0f} (target 37.1), leaf C:N ≈ {H['leafCN_est'][1]:.0f} (target 50)\nNPP {H['NPP_derived'][1]:.0f} / INNPP {H['INNPP'][1]:.0f} (target 98.9 / 187); N reduction {H['Nred'][1]:.2f}", fontsize=9)
ax[1].legend(fontsize=8)
S = O["c2neven_sedge_sensitivity"]; ks = [k for k in S if "CO2=300" in k]; r = [float(k.split("=")[1].split()[0]) for k in ks]
ax[2].plot(r, [S[k]["leaf"] for k in ks], "o-", label="c2neven leaf"); ax[2].plot(r, [S[k]["root"] for k in ks], "s-", label="c2neven root")
ax[2].axhline(50.14, color="C0", ls="--", label="target leaf C:N 50.1 (37.1/0.74)"); ax[2].axhline(58.1, color="C1", ls="--", label="target root C:N 58.1 (161.3/2.776)")
ax2 = ax[2].twinx(); ax2.plot(r, [S[k]["uptake_for_target_NPP"] for k in ks], "k^:", label="uptake needed for target NPP 98.9"); ax2.axhline(1.758, color="k", lw=0.8); ax2.set_ylabel("g N m$^{-2}$ yr$^{-1}$ (black)")
ax[2].set_xlabel("annual EET/PET"); ax[2].set_ylim(40, 140); ax[2].set_ylabel("sedge demand C:N used by the model"); ax[2].legend(fontsize=7, loc="upper left"); ax2.legend(fontsize=7, loc="lower right")
ax[2].set_title("c2neven = (cnevenb + cnevena·EET/PET)·(1+0.000519·CO2)\ncnevena (56.4) = target whole-plant C:N, not an EET/PET slope", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig91_sedge_cn_uptake.png", dpi=130); plt.close(fig); print("ok")
