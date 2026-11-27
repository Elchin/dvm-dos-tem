#!/usr/bin/env python3
"""Section 48 figures (an48.json; K3P2 pair A = current CMT06 cnevena, B = CMT06 cnevena 0 on a parameter copy; Toolik-prod
sp200, last 50 yr). fig92: sedge demand C:N (exact end-of-run c2neven from each run's restart) and realised tissue C:N vs
target; sedge C and N by part vs pyddt targets; uptake per PFT (organic hatched) vs targets. fig93: NPP/GPP per PFT,
net N mineralisation column/organic vs buried-bag obs, N residual series."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/cnevena/an48.json")); F = "/workspace/hg/nloss/figs/"; A, B, T = O["A"], O["B"], O["targets"]
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; cA, cB = "C3", "C0"
fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
lab = ["leaf", "root"]; ix = [0, 2]; x = np.arange(2); w = 0.2; cnb = [O["target_CN_b"]["l"][1], O["target_CN_b"]["r"][1]]
ax[0].bar(x - 1.5 * w, [A["c2neven_end"][i][1] for i in ix], w, color=cA, label="A demand C:N (c2neven, end of run)")
ax[0].bar(x - 0.5 * w, [B["c2neven_end"][i][1] for i in ix], w, color=cB, label="B demand C:N (c2neven, end of run)")
ax[0].bar(x + 0.5 * w, [A["CN"][i][1] for i in ix], w, color=cA, alpha=0.4, hatch="//", label="A realised tissue C:N (VEGC/VEGNSTR)")
ax[0].bar(x + 1.5 * w, [B["CN"][i][1] for i in ix], w, color=cB, alpha=0.4, hatch="//", label="B realised tissue C:N")
ax[0].scatter(x, cnb, marker="_", s=900, color="k", zorder=5, label="target cnevenb (leaf 50.14, root 58.1)")
ax[0].set_xticks(x); ax[0].set_xticklabels(["sedge " + l for l in lab]); ax[0].set_ylabel("C:N"); ax[0].set_ylim(0, 225); ax[0].legend(fontsize=7, ncol=2, loc="upper center")
ax[0].set_title(f"Sedge demand vs realised C:N\nA: (cnevenb + 56.42·r)·{O['co2_factor']:.3f}, r≈1.43 (ed[0] EET/PET); B: cnevenb·{O['co2_factor']:.3f}", fontsize=9)
q = [("leaf C", A["C"][0][1], B["C"][0][1], T["cl"][1]), ("root C", A["C"][2][1], B["C"][2][1], T["cr"][1])]
qn = [("leaf N", A["N"][0][1], B["N"][0][1], T["nl"][1]), ("root N", A["N"][2][1], B["N"][2][1], T["nr"][1])]
for j, (n, a, b, t) in enumerate(q):
    ax[1].bar(j - 0.27, t, 0.27, color="0.6", label="target" if j == 0 else None); ax[1].bar(j, a, 0.27, color=cA, label="A" if j == 0 else None); ax[1].bar(j + 0.27, b, 0.27, color=cB, label="B" if j == 0 else None)
a2 = ax[1].twinx()
for j, (n, a, b, t) in enumerate(qn):
    k = j + 2; a2.bar(k - 0.27, t, 0.27, color="0.6"); a2.bar(k, a, 0.27, color=cA); a2.bar(k + 0.27, b, 0.27, color=cB)
    for xx, v in ((k, a), (k + 0.27, b)): a2.text(xx, v + 0.05, f"{v/t:.1f}x", ha="center", fontsize=7.5)
for j, (n, a, b, t) in enumerate(q):
    for xx, v in ((j, a), (j + 0.27, b)): ax[1].text(xx, v + 4, f"{v/t:.1f}x", ha="center", fontsize=7.5)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(["leaf C", "root C", "leaf N (right)", "root N (right)"]); ax[1].set_ylabel("sedge C g m$^{-2}$"); a2.set_ylabel("sedge structural N g m$^{-2}$")
ax[1].legend(fontsize=8, loc="upper left"); ax[1].set_title(f"Sedge pools by part vs pyddt CMT06 targets (last 50 yr)\nalloc to leaf: A {A['alloc'][0][1]:.2f}, B {B['alloc'][0][1]:.2f}, target cpartl 0.187", fontsize=9)
x = np.arange(4); w = 0.27
ax[2].bar(x - w, T["nup"][:4], w, color="0.6", label="pyddt Nuptake target")
for k, (R, c, n) in enumerate(((A, cA, "A"), (B, cB, "B"))):
    ax[2].bar(x + k * w, R["uptake_pft"][:4], w, color=c, label=f"{n} uptake ST+LAB (hatched organic)"); ax[2].bar(x + k * w, R["uptake_org_pft"][:4], w, color="none", hatch="///", edgecolor="k", lw=0)
ax[2].set_xticks(x); ax[2].set_xticklabels(PFT[:4]); ax[2].set_ylabel("N uptake g N m$^{-2}$ yr$^{-1}$"); ax[2].legend(fontsize=8)
ax[2].set_title(f"Vascular uptake: total A {A['uptake']:.2f}, B {B['uptake']:.2f}; organic share (graminoids) A {A['org_share_gram']*100:.0f}%, B {B['org_share_gram']*100:.0f}%", fontsize=9)
fig.suptitle("Section 48 CNEVENA: K3P2 Toolik-prod sp200, A = current CMT06 cnevena (C:N-sized), B = cnevena 0 (parameter copy); diagnostic, not adopted", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig92_cnevena_sedge_cn_uptake.png", dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.4)); x = np.arange(7); w = 0.2
ax[0].bar(x - 1.5 * w, T["npp"], w, color="0.6", label="pyddt NPP target")
ax[0].bar(x - 0.5 * w, A["NPP_pft"], w, color=cA, label=f"A NPP (tot {A['NPP_tot']:.0f})"); ax[0].bar(x + 0.5 * w, B["NPP_pft"], w, color=cB, label=f"B NPP (tot {B['NPP_tot']:.0f})")
ax[0].bar(x + 1.5 * w, B["INNPP_pft"], w, color="none", edgecolor=cB, ls="--", label="B INNPP (N-unlimited)")
ax[0].set_xticks(x); ax[0].set_xticklabels(PFT); ax[0].set_ylabel("g C m$^{-2}$ yr$^{-1}$"); ax[0].legend(fontsize=8)
ax[0].set_title(f"NPP per PFT; sedge CUE A {A['CUE_pft'][1]:.2f}, B {B['CUE_pft'][1]:.2f}; GPP tot A {A['GPP_tot']:.0f}, B {B['GPP_tot']:.0f}", fontsize=9)
v = [A["netmin_col"], B["netmin_col"], A["netmin_org"], B["netmin_org"]]; ax[1].bar(range(4), v, color=[cA, cB, cA, cB]); ax[1].axhline(0.43, color="k", ls="--", label="buried bags, wet sedge 0.43 (Shaver 2014)")
for i, y in enumerate(v): ax[1].text(i, y + 0.008, f"{y:.3f}\n({0.43/y:.1f}x low)", ha="center", fontsize=8)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(["A column", "B column", "A organic", "B organic"]); ax[1].set_ylabel("net N mineralisation g N m$^{-2}$ yr$^{-1}$ (last 50 yr)"); ax[1].legend(fontsize=8); ax[1].set_ylim(0, 0.5)
ax[1].set_title("Net N mineralisation vs obs", fontsize=9)
yr = np.arange(1, len(json.load(open("/workspace/hg/nloss/data/cnevena/an48.json"))["A"]["EETPET_series"]))
for R, c, n in ((A, cA, "A"), (B, cB, "B")):
    ax[2].plot(R.get("Nres_series_", []), color=c)
ax[2].bar([0, 1], [A["Nres_corr_last50_absmax"], B["Nres_corr_last50_absmax"]], color=[cA, cB]); ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(["A", "B"])
ax[2].set_ylabel("max |annual N residual|, last 50 yr (g N m$^{-2}$)"); ax[2].set_title(f"N closure (veg give-ups A {A['veg_giveups']}, B {B['veg_giveups']}; soil {A['soil_giveups']}/{B['soil_giveups']}; N debt 0/0)", fontsize=9)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig93_cnevena_npp_netmin.png", dpi=130); plt.close(fig); print("ok")
