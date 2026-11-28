#!/usr/bin/env python3
"""Section 56 figures from an56.json (read-only diagnosis, existing outputs; no model runs).
fig106: layer C:N eq restart vs sp200 end; litter C routed to layers 1-5 by source; layer 2-3 C:N across the N2_T_* run family.
fig107: first-order counterfactual (fixed states, layered model of s55): net min if layers 2-3 had C:N X, and the N needed."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/l23diag/an56.json")); F = "/workspace/hg/nloss/figs/"; cA, cB = "C3", "C0"
fig, ax = plt.subplots(1, 3, figsize=(20, 5.8)); L = np.arange(1, 6)
eq = O["A"]["eq_rows"]; w = 0.27
ax[0].bar(L - w, [r["CN"] for r in eq], w, color="0.55", label="eq restart_in (all N2_T runs, md5 identical)")
ax[0].bar(L, [r["CN_end"] for r in O["A"]["rows"]], w, color=cA, label="A end (yr 200)"); ax[0].bar(L + w, [r["CN_end"] for r in O["B"]["rows"]], w, color=cB, label="B end (yr 200)")
for i, (e, a, b) in enumerate(zip(eq, O["A"]["rows"], O["B"]["rows"])): ax[0].text(L[i], max(e["CN"], a["CN_end"], b["CN_end"]) + 6, f"N {e['N']:.0f}/{a['N_end']:.0f}/{b['N_end']:.0f} g", ha="center", fontsize=7)
ax[0].set_xticks(L); ax[0].set_xticklabels([f"L{l}\n{['fibric','fibric','fibric','humic','mineral'][l-1]}\ndz {O['A']['rows'][l-1]['dz_end']:.2f}" for l in L], fontsize=8); ax[0].set_ylabel("layer C:N (g/g)"); ax[0].legend(fontsize=7.5)
ax[0].set_title("Layer 2 is N-poor already in the equilibrium restart (C:N 232); layer 3 was 47 and became 175/155 during sp200\n(labels: ORGN g N eq/A/B)", fontsize=9)
cats = {"root (Sedge, Grass, Forb)": lambda k: k.startswith("root"), "above-ground vascular + Sphagnum": lambda k: k.startswith("above"), "moss death (Lichen, Feather)": lambda k: k.startswith("moss")}
bot = np.zeros(5)
for (cn, f), col in zip(cats.items(), ("C1", "C2", "C4")):
    v = np.array([sum(x for k, x in r["by_source"].items() if f(k)) for r in O["A"]["rows"]]); ax[1].bar(L, v, bottom=bot, color=col, label=cn); bot += v
for i, r in enumerate(O["A"]["rows"]): ax[1].text(L[i], bot[i] + 1.5, f"{r['Cin']:.1f} g C, litter C:N {r['ltr_cn']:.0f}\nroot share {r['rtlfalfrac']*100:.0f}%\nC {r['C_end']:.0f} / res. {r['C_resid_yr']:.0f} yr\nN {r['N_end']:.1f} / turn. {r['N_turn_yr']:.0f} yr", ha="center", fontsize=6.5)
ax[1].set_yscale("log"); ax[1].set_ylim(1, 400); ax[1].set_xticks(L); ax[1].set_xticklabels([f"L{l}" for l in L]); ax[1].set_ylabel("litter C input g C m$^{-2}$ yr$^{-1}$ (reconstructed from NPP, run A)"); ax[1].legend(fontsize=7, loc="upper left")
ax[1].set_title("Litter routing (Soil_Bgc.cpp 1693-1706): all above-ground + moss litter to the first fibric layer (L1);\nL2-L3 get root litter only (12% / 21% of root litter), C:N 72", fontsize=9)
runs = [r for r in O["runs"] if r["CN"][1] and r["CN"][2]]
for r in runs:
    j = (hash(r["run"]) % 7 - 3) * 1.5; col = "C3" if r["norg"] == 1 else "C0"
    ax[2].scatter(r["years"] + j, r["CN"][1], marker="o", s=22, color=col, alpha=0.6); ax[2].scatter(r["years"] + j, r["CN"][2], marker="^", s=22, color=col, alpha=0.6)
for k, yv in (("L2", 232), ("L3", 47)): ax[2].axhline(yv, color="0.5", ls=":", lw=1); ax[2].text(5, yv * 1.04, f"eq restart {k}", fontsize=7, color="0.4")
cur = O["A"]["rows"]; ax[2].scatter([200], [cur[1]["CN_end"]], marker="o", s=110, facecolor="none", edgecolor="k", lw=1.6); ax[2].scatter([200], [cur[2]["CN_end"]], marker="^", s=110, facecolor="none", edgecolor="k", lw=1.6)
ax[2].set_yscale("log"); ax[2].set_xlabel("sp years of the run"); ax[2].set_ylabel("C:N (circle = L2, triangle = L3)")
ax[2].set_title("End-state layer C:N in the N2_T_* family (red: organic-N uptake on; blue: off; black ring: s53/s54 A).\nL3 rises with run length and with NORG; L2 starts at 232 in every run", fontsize=9)
fig.suptitle("Section 56 L23DIAG: what feeds the N-poor layers 2-3 (read-only diagnosis from existing restarts/outputs and code rules; 0 core-h)", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig106_l23_inputs.png", dpi=130); plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6)); cns = [40, 50, 60, 80, 100, 150]
for k, col in (("A", cA), ("B", cB)):
    cf = O[k]["counterfactual_layers23"]
    for d, ls in (("uni", "-"), ("avln", "--")):
        ax[0].plot(cns, [cf[f"{d}_cn{c}"]["net_thaw_cf"] for c in cns], ls, color=col, marker="o", label=f"{k} layered variant '{d}'")
    ax[0].plot([cur[2]["CN_end"] if k == "A" else O["B"]["rows"][2]["CN_end"]], [cf["uni_cn60"]["net_thaw_base"]], "k*", ms=11)
ax[0].axhspan(0.3, 0.9, color="g", alpha=0.08); ax[0].axhline(0.42, color="g", ls=":"); ax[0].set_xlabel("C:N assigned to layers 2 AND 3 (currently 254/175 in A, 263/155 in B; star = current net min)"); ax[0].set_ylabel("May-Oct net N min, g N m$^{-2}$ (first order, fixed states)")
ax[0].legend(fontsize=7.5); ax[0].set_title("Offline first-order: net min if layers 2-3 were less N-poor\n(branch switch of the layers at C:N ~ 1/(kappa*imm) makes the curve steep; magnitudes uncertain by x2-3)", fontsize=9)
rows = O["A"]["rows"]; x = np.arange(5)
ax[1].bar(x - 0.2, [r["N_end"] for r in rows], 0.4, color=cA, label="ORGN now (A)"); need = [max(0, r["C_end"] / 60 - r["N_end"]) for r in rows]
ax[1].bar(x + 0.2, need, 0.4, color="C2", label="N added to reach C:N 60")
for i, v in enumerate(need): ax[1].text(x[i] + 0.2, v + 2, f"{v:.0f} g", ha="center", fontsize=8)
ax[1].set_xticks(x); ax[1].set_xticklabels([f"L{l}" for l in range(1, 6)]); ax[1].set_ylabel("g N m$^{-2}$"); ax[1].legend(fontsize=8)
ax[1].set_title(f"The N gap of layers 2-3 is only {need[1]+need[2]:.0f} g N (1.2% of the 2491 g ORGN) but carries the layer-2/3 immobilisation", fontsize=9)
fig.suptitle("Section 56 L23DIAG: first-order value of the N-poor layers (offline, not model runs; not adopted)", fontsize=10); fig.tight_layout(); fig.savefig(F + "hg_t2_fig107_l23_counterfactual.png", dpi=130); print("ok")
