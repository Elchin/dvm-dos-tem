import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = "/home/ejafarov/tem-dev/hg_t2/"; R = json.load(open(T + "dataN2/an59.json")); O = T + "dataN2/l23mech_figs/"
import os; os.makedirs(O, exist_ok=True)
G = R["geom"]; B = R["budget"]; E = R["effin"]; BR = R["burial_range"]
c = dict(eq="#888888", A="#1f77b4", B="#d62728")
# ---- fig111: geometry pins layer C; N is left behind
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
x = np.arange(3); w = 0.26
for k, (key, lab) in enumerate((("eq", "eq (yr 0)"), ("A", "A yr 200"), ("B", "B yr 200"))):
    ax[0].bar(x + (k - 1) * w, G[key]["C_dec"], w, color=c[key], label=lab + " Dec C")
    ax[0].scatter(x + (k - 1) * w, G[key]["prof_C"], marker="_", s=420, color="k", zorder=5, label="Jan profile C (Yi-type C(T), a=0.0652 b=0.708)" if k == 0 else None)
ax[0].set_xticks(x); ax[0].set_xticklabels(["L1 (0.02 m)", "L2 (0.04 m)", "L3 (rest)"]); ax[0].set_ylabel("g C m$^{-2}$"); ax[0].set_title("a. layer C [EXACT restart] vs thickness-C profile [DERIVED]\nL1,L2 C sit on the profile; L3 = stack total - C(0.06 m)", fontsize=9); ax[0].legend(fontsize=7)
ax[1].bar(np.arange(3) - 0.2, [G[k]["F12"] for k in ("eq", "A", "B")], 0.4, color="#2ca02c", label="F12: C pushed L1->L2 each January")
ax[1].bar(np.arange(3) + 0.2, [G[k]["F23"] for k in ("eq", "A", "B")], 0.4, color="#9467bd", label="F23: C pushed L2->L3")
ax[1].set_ylim(0, 40); ax[1].set_xticks(range(3)); ax[1].set_xticklabels(["eq", "A (yr200)", "B (yr200)"]); ax[1].set_ylabel("g C m$^{-2}$ yr$^{-1}$, carries NO N (layer_n_remap_fix 0)"); ax[1].legend(fontsize=7)
ax[1].set_title("b. January re-division C shift = Dec C - profile C [DERIVED from snapshot]", fontsize=9)
for k, key in enumerate(("eq", "A", "B")):
    L = R["layers"][key]; cn = [L["CN"][i] for i in (1, 2, 3, 4)]; ax[2].bar(np.arange(4) + (k - 1) * w, cn, w, color=c[key], label=key)
ax[2].set_yscale("log"); ax[2].set_xticks(range(4)); ax[2].set_xticklabels(["L1", "L2", "L3", "L4 (humic)"]); ax[2].axhline(72, color="k", ls=":"); ax[2].text(3.2, 76, "root litter 72", fontsize=7, ha="right")
ax[2].set_ylabel("bulk C:N"); ax[2].set_title("c. layer C:N [EXACT restart]", fontsize=9); ax[2].legend(fontsize=7)
fig.suptitle("Fig 111 (sec 59): fibric-layer C is set by geometry each January, N stays at the layer index", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig111_l23mech_geometry.png", dpi=130); plt.close(fig)
# ---- fig112: C and N budgets L1-L3 (run A)
fig, ax = plt.subplots(2, 3, figsize=(15, 7.6))
for i in range(3):
    lo = BR[str(i + 1)]
    labs = ["litter in", "geometry in\n(from above)", "geometry out\n(to below)", "RH thaw\n(potential)", "burial\n(residual)"]
    Fin = [0, B["F12_gC"], B["F23_gC"]][i]; Fout = [B["F12_gC"], B["F23_gC"], 0][i]
    vals = [B["Cin"][i], Fin, Fout, B["RH_derived_mid"][i], 0.5 * (lo["B_hi"] + lo["B_lo"])]
    ax[0, i].bar(range(5), vals, color=["#2ca02c", "#17becf", "#9467bd", "#ff7f0e", "#8c564b"]); ax[0, i].errorbar([3], [lo["RH_lo"]], yerr=[[0], [lo["RH_hi"] - lo["RH_lo"]]], color="k", capsize=4)
    ax[0, i].errorbar([4], [0.5 * (lo["B_hi"] + lo["B_lo"])], yerr=0.5 * (lo["B_hi"] - lo["B_lo"]), color="k", capsize=4)
    ax[0, i].set_xticks(range(5)); ax[0, i].set_xticklabels(labs, fontsize=7); ax[0, i].set_title("L%d C budget, g C/yr (in-year dC %.1f)" % (i + 1, B["dC_in_year"][i]), fontsize=9)
    nl = ["litter N in", "NORG draw\n[OFFLINE]", "burial N\n(bulk C:N)", "net min", "N that would follow shifted C\n(+in / -out, fix) [OFFLINE]"]
    fx = [-R["fixcf"]["N_follow_C_L1_to_L2_end"], R["fixcf"]["N_follow_C_L1_to_L2_end"], R["fixcf"]["N_follow_C_L2_to_L3_end"]][i]
    nv = [B["Nin"][i], B["norg_offline"][i], 0.5 * (lo["BN_hi"] + lo["BN_lo"]), B["netmin"][i], fx]
    ax[1, i].bar(range(5), nv, color=["#2ca02c", "#e377c2", "#8c564b", "#bcbd22", "#17becf"]); ax[1, i].errorbar([2], [nv[2]], yerr=0.5 * (lo["BN_hi"] - lo["BN_lo"]), color="k", capsize=4)
    ax[1, i].set_xticks(range(5)); ax[1, i].set_xticklabels(nl, fontsize=7); ax[1, i].set_title("L%d N budget, g N/yr (N pool %.1f -> eq %.1f)" % (i + 1, R["layers"]["A"]["N"][i + 1], R["layers"]["eq"]["N"][i + 1]), fontsize=9)
fig.suptitle("Fig 112 (sec 59): L1-L3 annual C and N terms, run A. Error bars: RH thaw-only..all-year scaling; NORG per-layer split and burial are OFFLINE", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig112_l23mech_budgets.png", dpi=130); plt.close(fig)
# ---- fig113: effective input C:N, release stoichiometry, layered net min
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
lab = ["eq", "A", "B"]; x = np.arange(3); w = 0.2
for j, (L, key) in enumerate((("L2", "L2"), ("L3", "L3"))):
    pass
ax[0].bar(x - 0.3, [E[k]["L2_litter_only"] for k in lab], 0.15, color="#2ca02c", label="L2 litter only")
ax[0].bar(x - 0.15, [E[k]["L2_legacy"] for k in lab], 0.15, color="#1f77b4", label="L2 all C in / litter N (legacy)")
ax[0].bar(x + 0.0, [E[k]["L2_N_follows_C"] for k in lab], 0.15, color="#17becf", label="L2 if N followed C")
ax[0].scatter(x - 0.0, [E[k]["obs_CN_L2"] for k in lab], marker="D", color="k", zorder=5, label="L2 observed C:N")
ax[0].bar(x + 0.2, [E[k]["L3_legacy"] for k in lab], 0.15, color="#9467bd", label="L3 all C in / litter N (legacy)")
ax[0].scatter(x + 0.2, [E[k]["obs_CN_L3"] for k in lab], marker="s", color="r", zorder=5, label="L3 observed C:N")
ax[0].set_xticks(x); ax[0].set_xticklabels(["eq", "A yr200", "B yr200"]); ax[0].set_ylabel("C:N"); ax[0].legend(fontsize=6); ax[0].set_title("a. effective C:N of the C+N that enters each layer [DERIVED]", fontsize=9)
st = R["stoich"]; ls = ["1", "2", "3", "4"]
ax[1].bar(np.arange(4) - 0.2, [st[l]["a_NC"] for l in ls], 0.4, color="#7f7f7f", label="stored N:C (a)")
ax[1].bar(np.arange(4) + 0.2, [st[l]["N_released_per_C"] for l in ls], 0.4, color="#ff7f0e", label="N net-released per C respired (w(a-kap imm)) [thawed]")
ax[1].set_yscale("log"); ax[1].set_xticks(range(4)); ax[1].set_xticklabels(["L1", "L2", "L3", "L4"]); ax[1].set_ylabel("g N / g C"); ax[1].legend(fontsize=6)
ax[1].set_title("b. respiration releases N slower than C: it lowers C:N [EXACT a, imm; DERIVED w]", fontsize=9)
mo = np.arange(12); nm = np.array(R["netmin"]["net_monthly_L"]); im = np.array(R["netmin"]["imm_monthly_L"])
for i in range(3): ax[2].plot(mo + 1, nm[i], marker="o", label="net min L%d" % (i + 1))
ax[2].set_ylabel("g N m$^{-2}$ month$^{-1}$ (MICB_B yr124-173 mean) [EXACT]"); ax[2].set_xlabel("month"); ax[2].legend(fontsize=7); ax[2].set_title("c. layered monthly NETNMIN: L2, L3 ~ +0.005, +0.011 g N/yr", fontsize=9)
fig.suptitle("Fig 113 (sec 59)", fontsize=10); fig.tight_layout(); fig.savefig(O + "fig113_l23mech_stoich.png", dpi=130); plt.close(fig)
print(os.listdir(O))
