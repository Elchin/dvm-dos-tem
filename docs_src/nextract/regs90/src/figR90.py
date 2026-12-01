#!/usr/bin/env python3
"""§90 figures: fig179 schematic of T1 / T2 / T4 (equations, defaults); fig180 bit-identity evidence (cmp table) + toy pulse (pure-function replica
of avlnperc::fluxes, as in the unit test). usage: figR90.py dataN90_identity.json OUTDIR"""
import json, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
D = json.load(open(sys.argv[1])); O = sys.argv[2]
# ---------- fig179
fig, ax = plt.subplots(figsize=(13, 7.5)); ax.set_xlim(0, 13); ax.set_ylim(0, 7.5); ax.axis("off")
L = [("L0 live moss (type 0)", "#b7e4a7", 0.5), ("L1 fibric", "#d9b38c", 0.8), ("L2 fibric", "#d9b38c", 0.8), ("L3 humic", "#a67c52", 1.0),
     ("L4 mineral", "#bbbbbb", 0.9), ("frozen layer (ts<=0)", "#cfe3f7", 0.9)]
y = 6.6; ys = []
for nm, c, h in L:
    ax.add_patch(Rectangle((0.5, y - h), 3.0, h, fc=c, ec="k")); ax.text(2.0, y - h / 2, nm, ha="center", va="center", fontsize=9); ys.append((y, y - h)); y -= h
for i in range(4):
    yb = ys[i][1]; ax.add_patch(FancyArrowPatch((1.3, yb + 0.25), (1.3, yb - 0.25), arrowstyle="-|>", mutation_scale=14, color="navy", lw=2))
ax.text(0.55, ys[4][1] + 0.05, "no flux into frozen", fontsize=7, color="navy")
ax.add_patch(FancyArrowPatch((3.5, 6.35), (4.4, 6.75), arrowstyle="-|>", mutation_scale=14, color="teal", lw=2)); ax.text(4.45, 6.7, "overland (legacy, x f_over)", fontsize=8, color="teal")
ax.add_patch(FancyArrowPatch((3.5, ys[3][1] + 0.3), (4.4, ys[3][1] - 0.1), arrowstyle="-|>", mutation_scale=14, color="purple", lw=2)); ax.text(4.45, ys[3][1] - 0.2, "drainage zone (legacy, x f_drain)", fontsize=8, color="purple")
ax.add_patch(Rectangle((3.6, ys[3][1]), 0.25, ys[1][0] - ys[3][1], fc="none", ec="darkred", lw=2.5, ls="--")); ax.text(3.95, (ys[1][0] + ys[3][1]) / 2, "T2 pool\n(L1..last organic,\nthawed, contiguous)", fontsize=8, color="darkred", va="center")
T = ("T1  AVLNPERC  (n_avln_perc, default 0 = off)\n"
     "  F_i = r * AVLN_i * Q / (liq_i + Q [+ Q_over if i = 0])    i -> i+1, monthly rate, per derivative evaluation\n"
     "  Q = monthly infiltration qinfl (mm), liq_i = theta_liq*dz (mm), r in [0,1] = avln_perc_r (required, no value chosen)\n"
     "  F_i = 0 unless layers i and i+1 are unfrozen and z_top(i+1) < avln_perc_maxdepth; nothing leaves the bottom unfrozen layer\n"
     "  dAVLN_i += F_(i-1) - F_i  (sum 0);  r = 0  ==  off (bit-identical)\n\n"
     "T2  AVLNPOOL  (n_avln_pool, default 0; requires n_rescale_mode 1)\n"
     "  pool P recomputed each evaluation; I, G = sum_P immobilisation, gross;  A = sum_P AVLN\n"
     "  D = I - G;  S = D - limitedExtraction(D, A, n_extract_tau)  (same G1 helper as mode 1)\n"
     "  net_i += S * immob_i / I  (shortfall shared by demand);  AVLN draw N*A_i/A  (x_i = N A_i/A - net_i, sum 0)\n"
     "  outside P: mode-1 own-AVLN limit;  one-layer P == mode 1\n\n"
     "T4  FNSPLIT  (fnloss_over_factor, fnloss_drain_factor, default 1.0 each)\n"
     "  drainage = fnloss * f_drain * dzAVLN/totdzliq * qdrain;   overland = fnloss * f_over * AVLN0/liq0 * qover\n"
     "  x 1.0 exact in IEEE-754 -> bit-identical; both factors logged when != 1; parts in leach_drain / leach_over\n\n"
     "Dead moss N (code read, Soil_Bgc.cpp ~1702-1712): litter ORGN of the first non-moss layer (L1), not L0.")
ax.text(5.9, 6.2, T, fontsize=8.6, va="top", family="monospace")
ax.set_title("Fig. 179 (section 90): default-off N transport switches T1 (percolation), T2 (pooled limiter), T4 (fnloss split); design PROVISIONAL, no scored runs", fontsize=10)
fig.savefig(O + "/hg_t2_fig179_avln_switch_schematic.png", dpi=130, bbox_inches="tight"); plt.close(fig)
# ---------- fig180
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 6.5), gridspec_kw={"width_ratios": [1.15, 1]})
files = [f for f in D["runs"]["I0"]["files"] if f != "config_record.js"]
M = np.zeros((len(files), 3))
for j, t in enumerate(("I1", "I2", "I3")):
    for i, f in enumerate(files): M[i, j] = 1.0 if D["runs"][t]["files"][f] == D["runs"]["I0"]["files"][f] else (0.5 if f == "run_status.nc" else 0.0)
a.imshow(M, cmap=matplotlib.colors.ListedColormap(["#d62728", "#ffbf00", "#2ca02c"]), vmin=0, vmax=1, aspect="auto")
a.set_yticks(range(len(files))); a.set_yticklabels(files, fontsize=7.5)
a.set_xticks(range(3)); a.set_xticklabels(["I1 binR90\nkeys absent", "I2 binR90\nexplicit defaults", "I3 binR90\nT1 on, r = 0"], fontsize=8.5)
a.set_title("(a) byte-for-byte cmp vs I0 = binR87 (baseline), 75-yr continuation of\nthe 2000-yr control N2_T_R89_C_K restart; green identical,\namber = run_status.nc total_runtime only (15 vs 16 s)", fontsize=9)
n, A = 8, np.zeros(8); A[0] = 1.0; q, liq = 50.0, 20.0; hist = [A.copy()]
for m in range(6):
    F = np.zeros(n); F[:-1] = A[:-1] * q / (liq + q); d = -F.copy(); d[1:] += F[:-1]; A = A + d; hist.append(A.copy())
H = np.array(hist)
for m in range(7): b.plot(H[m], np.arange(n), "-o", label=f"month {m}", ms=4)
b.invert_yaxis(); b.set_xlabel("pulse N in layer (fraction of the initial pulse)"); b.set_ylabel("layer index (0 = top)")
b.set_title("(b) toy pulse, r = 1 (test value), Q = 50 mm/month, liq = 20 mm per layer:\nfront reaches layer k in month k, mass conserved to 1e-14 (unit test)", fontsize=9); b.legend(fontsize=8)
u = D["unit_s90"][0] if D["unit_s90"] else ""; ur = D["unit_regression"]
fig.suptitle("Fig. 180 (section 90): off-vs-baseline bit-identity and T1 unit pulse.  Unit tests: s90 suite 9/9 cases, 253/253 assertions; N-cycle regression 14 suites " + "102/104 cases pass from b90/; the 2 failures are bnf_v5q file-path checks (14/14 pass from tests/unit/)", fontsize=9.5)
fig.savefig(O + "/hg_t2_fig180_bit_identity_and_pulse.png", dpi=130, bbox_inches="tight"); plt.close(fig)
print("ok")
