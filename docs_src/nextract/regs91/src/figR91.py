#!/usr/bin/env python3
"""§91 figures (read-only): fig181 300-yr pre-screen (yr 201-300, vs off arm P0 = CK continuation); fig182 output-only checks (ORGN gain by layer type,
C:N trend; CK + B1 confirms) and the T4 NLSPLIT closure. usage: figR91.py PRE.json CHECKS.json SPLIT.csv OUTDIR"""
import sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2])); sp = pd.read_csv(sys.argv[3]); O = sys.argv[4]
tags = ["P0", "R01", "R03", "R10", "T2", "R03T2"]; lab = ["off (CK)", "T1 r=0.1", "T1 r=0.3", "T1 r=1.0", "T2", "T1 r=0.3\n+T2"]; col = ["k", "#9ecae1", "#4292c6", "#08306b", "#d94801", "#6a3d9a"]
fig, ax = plt.subplots(2, 3, figsize=(16, 9)); x = np.arange(len(tags))
a = ax[0, 0]; a.bar(x, [R[t]["l3_jul_bind_frac"] for t in tags], color=col); a.axhline(0.5, ls="--", c="r"); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title("A1: layer-3 July limiter binds (fraction of years)\npass <= 0.5", fontsize=9)
a = ax[0, 1]; a.bar(x, [R[t]["l3_jul_forgive"] for t in tags], color=col); a.axhline(0.5 * R["P0"]["l3_jul_forgive"], ls="--", c="r"); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title("A2: layer-3 July mode-1 forgiveness (g N m-2 yr-1)\npass <= half of off (dashed)", fontsize=9)
a = ax[0, 2]; a.bar(x, [R[t]["L0_share_L0_4"] for t in tags], color=col); a.axhline(0.5, ls="--", c="r"); a.set_ylim(0, 1); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title("B: L0 share of L0-4 AVLN, pass <= 0.5", fontsize=9)
a = ax[1, 0]
for t, l, c in zip(tags, lab, col): a.semilogx(np.maximum(R[t]["AVLN_layers"][:8], 1e-5), np.arange(8), "-o", c=c, label=l.replace("\n", " "), ms=4)
a.invert_yaxis(); a.set_ylabel("layer (0 moss, 1-2 fibric, 3 humic, 4+ mineral)"); a.set_xlabel("AVLN g N m-2 (yr 201-300 mean)"); a.legend(fontsize=7); a.set_title("AVLN by layer", fontsize=9)
a = ax[1, 1]; w = 0.25
a.bar(x - w, [R[t]["NPP"] / R["P0"]["NPP"] * 100 - 100 for t in tags], w, label="NPP %", color="g"); a.bar(x, [R[t]["DIN"] / R["P0"]["DIN"] * 100 - 100 for t in tags], w, label="DIN (overland) %", color="b"); a.bar(x + w, [R[t]["DON"] / R["P0"]["DON"] * 100 - 100 for t in tags], w, label="DON %", color="brown")
a.axhline(10, ls=":", c="g"); a.axhline(-10, ls=":", c="g"); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.legend(fontsize=7); a.set_title("change vs off (%), NPP gate +-10 % dotted; DIN abs 0.34-0.47 >> 0.02 in every arm", fontsize=9)
a = ax[1, 2]; a.axis("off")
rows = [["arm", "gates*", "A", "B", "org ug/g", "netmin out", "safety-net\nevents"]]
for t, l in zip(tags, lab):
    o = R[t]; rows.append([l.replace("\n", " "), "fail" if not o["all_gates"] else "pass", "yes" if o["A"] else "no", "yes" if o["B"] else "no", "%.2f" % o["org_ugg"], "%.3f" % o["netmin_L1_5_output"], {"R03T2": "418", "R01": "1"}.get(t, "0")])
tb = a.table(cellText=rows, loc="center", cellLoc="center"); tb.auto_set_font_size(False); tb.set_fontsize(8); tb.scale(1, 1.6)
a.set_title("* every arm incl. off fails G2 (DIN <= 0.02) and G5 band (organic L1-3 < 2 ug/g);\nT1/T2 arms also differ in ALD (vegetation feedback, not a bug). Net min report only.", fontsize=8)
fig.suptitle("Fig. 181 (section 91): 300-yr pre-screen from the CK restart, yr 201-300 vs off arm; Calibration-expert rule PROVISIONAL. T1 alone worsens A (more AVLN raises L3 demand); only T1+T2 meets A, with 418 integrator safety-net events", fontsize=10)
fig.tight_layout(); fig.savefig(O + "/hg_t2_fig181_prescreen_t1_t2.png", dpi=120); plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
for k, c in (("CK", "k"), ("S11", "#1b9e77"), ("S12", "#d95f02"), ("S21", "#7570b3")):
    W = C[k]["windows"]; xs = np.arange(len(W)) * 100 + 50
    ax[0].plot(xs, [w["ORGN_org"] for w in W.values()], "--", c=c); ax[0].plot(xs, [w["ORGN_min"] for w in W.values()], "-", c=c, label=k)
    ax[1].plot(xs, [w["CN_bulk"] for w in W.values()], "-", c=c, label=k + " bulk"); ax[1].plot(xs, [w["CN_org"] for w in W.values()], "--", c=c); ax[1].plot(xs, [w["CN_min"] for w in W.values()], ":", c=c)
ax[0].set_title("ORGN by layer type (100-yr means): mineral solid, organic dashed;\nthe whole gain lands in the mineral layers, organic N falls", fontsize=9); ax[0].set_xlabel("eq year"); ax[0].set_ylabel("g N m-2"); ax[0].legend(fontsize=8)
ax[1].axhline(41.3, c="olive", lw=2, label="litter C:N lcclnc 41.3"); ax[1].axhline(29.73, c="gray", lw=2, label="SOM C:N nmincnsoil 29.7")
ax[1].set_title("C:N: bulk solid, organic dashed, mineral dotted\nbulk and mineral fall toward litter C:N, organic rises away", fontsize=9); ax[1].set_xlabel("eq year"); ax[1].legend(fontsize=7)
s = sp.over + sp.drain; ax[2].loglog(np.maximum(sp.avlnlost, 1e-9), np.maximum(s, 1e-9), ".", ms=3); ax[2].plot([1e-6, 1], [1e-6, 1], "r-", lw=0.8)
ax[2].set_xlabel("monthly AVLN loss, integrator state (g N m-2)"); ax[2].set_ylabel("NLSPLIT over + drain"); ax[2].set_title("T4 output (nleach_split.csv), 75-yr check: max |diff| %.1e;\noverland share %.4f; other 25 outputs bit-identical" % ((s - sp.avlnlost).abs().max(), sp.over.sum() / s.sum()), fontsize=9)
fig.suptitle("Fig. 182 (section 91): output-only checks on CK and the B1 confirms (2000-yr eq) and the T4 overland / drainage output", fontsize=10)
fig.tight_layout(); fig.savefig(O + "/hg_t2_fig182_orgn_gain_cn_t4split.png", dpi=120); plt.close(fig); print("ok")
