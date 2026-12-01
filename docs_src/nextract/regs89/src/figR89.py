import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
D = Path("/workspace/hg/nloss/data89"); O = Path("/workspace/hg/nloss/figs")
d1 = json.load(open(D/"dataN89_diag1.json")); d2 = json.load(open(D/"dataN89_diag2.json")); wd = json.load(open(D/"dataN89_wd1.json")); wm = json.load(open(D/"dataN89_wd2.json")); ct = json.load(open(D/"dataN89_ctrl.json"))["K"]
R = dict(d1); R["CK"] = d2["CK"]; cols = {"MA": "#444", "CK": "#1b7837", "CS11": "#d95f02", "CS12": "#7570b3", "CS21": "#e7298a"}
names = {"MA": "F1 y900-999 (BNF 0.6, no DON)", "CK": "control CK y1900-1999 (BNF 0.6, DON)", "CS11": "S11", "CS12": "S12", "CS21": "S21"}
runs = ["MA", "CK", "CS11", "CS12", "CS21"]
# ---- fig175: where the AVLN sits and what drains layer 0
f, ax = plt.subplots(1, 3, figsize=(17, 5))
w = 0.27
for k, s in enumerate(["MA", "CK", "CS11"]):
    a = [l["AVLN"] for l in R[s]["layers"][:6]]; ax[0].bar(np.arange(6) + (k - 1) * w, a, w, color=cols[s], label=names[s])
ax[0].set_yscale("log"); ax[0].set_xticks(range(6)); ax[0].set_xticklabels(["L0 moss\n1 cm", "L1\nfibric", "L2\nfibric", "L3\nhumic", "L4\nmin", "L5\nmin"]); ax[0].set_ylabel("mean AVLN (g N m-2)"); ax[0].legend(fontsize=7); ax[0].set_title("(a) AVLN by layer: L0 holds 85-87% of L0-4")
x = np.arange(len(runs)); ug = [R[s]["organic_L1_3"]["ugN_g_by_layer"] for s in runs]
for i in range(3): ax[1].bar(x + (i - 1) * w, [u[i] for u in ug], w, label=["L1 fibric", "L2 fibric", "L3 humic"][i])
ax[1].set_xticks(x); ax[1].set_xticklabels(runs); ax[1].set_ylabel("AVLN, ug N per g soil"); ax[1].legend(fontsize=7)
ax[1].set_title("(b) organic layers only (excl. L0): 0.3-7 ug N/g\n(L0 itself: 610-1480 ug N/g, a 1-cm layer)")
Din = {"MA": R["MA"]["DIN_leach"], "CK": ct["DIN"], "CS11": R["CS11"]["DIN_leach"], "CS12": R["CS12"]["DIN_leach"], "CS21": R["CS21"]["DIN_leach"]}
inp = {s: R[s]["NINPUT"] for s in runs}; up = [inp[s] - Din[s] for s in runs]; lc = [Din[s] for s in runs]
ax[2].bar(x, up, 0.55, color="#66a61e", label="implied moss uptake (input - leaching)"); ax[2].bar(x, lc, 0.55, bottom=up, color="#1f78b4", label="leaching (overland term >99.9%)")
for i, s in enumerate(runs): ax[2].text(i, inp[s] + 0.01, "%.0f%% to\nmoss" % (100 * up[i] / inp[s]), ha="center", fontsize=8)
ax[2].set_xticks(x); ax[2].set_xticklabels(runs); ax[2].set_ylabel("layer-0 inorganic N input (g N m-2 yr-1)"); ax[2].legend(fontsize=7, loc="upper right"); ax[2].set_ylim(0, 0.72)
ax[2].set_title("(c) fate of the N put into L0 (all of it)")
plt.tight_layout(); plt.savefig(O/"hg_t2_fig175_moss_avln_where_n_sits.png", dpi=130); plt.close()
# ---- fig176: leaching channel and fnloss regime
f, ax = plt.subplots(1, 2, figsize=(13, 4.8))
mo = ["May", "Jun", "Jul", "Aug"]; Ko = [wm["MA"][str(m)]["Ko_month"] for m in (5, 6, 7, 8)]; ww = 0.2
for i, (fn, c, lab) in enumerate([(0.01, "#444", "fnloss 0.01 (F1, K, CK)"), (4.74e-4, "#7570b3", "4.7e-4 (S12)"), (7.63e-5, "#d95f02", "7.6e-5 (S11)")]):
    ax[0].bar(np.arange(4) + (i - 1) * ww, [fn * k for k in Ko], ww, color=c, label=lab)
ax[0].axhline(1, color="k", ls="--", lw=1); ax[0].text(3.45, 1.1, "pool flushed in a month", ha="right", fontsize=8)
ax[0].set_yscale("log"); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(mo); ax[0].set_ylabel("fnloss x sum(qover / L0_liq) per month"); ax[0].legend(fontsize=7)
ax[0].set_title("(a) overland term on L0 AVLN: fnloss 0.01 saturates (May 2.5);\nconfirm values stay <0.12 (S12 May)")
for i, s in enumerate(["MA", "A0C", "K", "CS11", "CS12", "CS21"]):
    r = wd[s]; ax[1].bar(i - 0.2, r["pred_over"], 0.35, color="#1f78b4", label="overland (L0 only)" if i == 0 else None); ax[1].bar(i + 0.2, r["pred_drain"], 0.35, color="#e31a1c", label="drainage term (all layers)" if i == 0 else None)
ax[1].set_yscale("log"); ax[1].set_xticks(range(6)); ax[1].set_xticklabels(["F1", "A0C", "K60", "S11", "S12", "S21"]); ax[1].set_ylabel("predicted AVLN leaching (g N m-2 yr-1)\nfnloss x K x window-mean AVLN"); ax[1].legend(fontsize=8)
ax[1].set_title("(b) Ko 460/yr vs Kd 0.20/yr (qover 220 vs qdrain 15 mm/yr):\noverland ~99.9% of predicted loss (level 1.6-3x booked: cap)")
plt.tight_layout(); plt.savefig(O/"hg_t2_fig176_leaching_channel_fnloss.png", dpi=130); plt.close()
# ---- fig177: layer 3 July
f, ax = plt.subplots(1, 3, figsize=(17, 4.8))
for s in ["MA", "CK", "CS11"]:
    j = R[s]["july"]["3"]; ax[0].plot(range(4, 10), [j[str(m)]["net_raw"] for m in range(4, 10)], "o-", color=cols[s], label=names[s])
ax[0].axhline(0, color="k", lw=0.6); ax[0].set_xticks(range(4, 10)); ax[0].set_xticklabels(["May", "Jun", "Jul", "Aug", "Sep", "Oct"]); ax[0].set_ylabel("layer-3 raw net min (g N m-2 month-1)"); ax[0].legend(fontsize=7); ax[0].set_title("(a) layer 3 (humic) turns net-immobilising in July (m=6)\nevery year (100/100 MA, 89/100 S11)")
x = np.arange(len(runs)); g = [R[s]["july"]["3"]["6"]["gross_eff"] for s in runs]; im = [R[s]["july"]["3"]["6"]["immob_eff"] for s in runs]
ax[1].bar(x - 0.2, g, 0.38, color="#66a61e", label="gross min (supply)"); ax[1].bar(x + 0.2, im, 0.38, color="#e6550d", label="immobilisation demand")
ax[1].plot(x, [R[s]["layers"][3]["AVLN"] for s in runs], "k_", ms=22, mew=2, label="L3 AVLN pool (annual mean)"); ax[1].set_xticks(x); ax[1].set_xticklabels(runs); ax[1].set_ylabel("g N m-2 (July)"); ax[1].legend(fontsize=7); ax[1].set_title("(b) July demand/supply 1.3-1.5; L3 pool covers ~30-40% of the gap")
dfc = [-R[s]["july"]["3"]["6"]["net_raw"] for s in runs]; l0 = [R[s]["layers"][0]["AVLN"] for s in runs]; l3 = [R[s]["layers"][3]["AVLN"] for s in runs]
ax[2].bar(x - 0.27, dfc, 0.26, color="#e6550d", label="L3 July deficit (raw)"); ax[2].bar(x, l3, 0.26, color="#7570b3", label="L3 AVLN"); ax[2].bar(x + 0.27, l0, 0.26, color="#1f78b4", label="L0 AVLN (unreachable: no transport)")
ax[2].set_xticks(x); ax[2].set_xticklabels(runs); ax[2].set_ylabel("g N m-2"); ax[2].legend(fontsize=7); ax[2].set_title("(c) L0 pool = 5-10x the July deficit; L3 pool = 0.3-0.4x")
plt.tight_layout(); plt.savefig(O/"hg_t2_fig177_layer3_july_starvation.png", dpi=130); plt.close()
# ---- fig178: control vs confirms
ks = [k for k in R["CK"]["series100"]]; xm = np.arange(len(ks)) * 100 + 50
f, ax = plt.subplots(2, 2, figsize=(14, 9)); ax = ax.ravel()
for s in ["CK", "CS11", "CS12", "CS21"]:
    sr = R[s]["series100"]
    ax[0].plot(xm, [sr[k]["NPP"] for k in ks], "-", color=cols[s], label=names[s] if s != "CK" else "control CK (no B1 change)")
    ax[1].plot(xm, [sr[k]["AVLN_L1_7"] for k in ks], "-", color=cols[s]); ax[2].plot(xm, [sr[k]["AVLN_moss"] for k in ks], "-", color=cols[s])
npp_f1 = R["MA"]["series100"]["y901-1000"]["NPP"]; ax[0].axhline(npp_f1, color="#444", ls=":", lw=1); ax[0].text(1900, npp_f1 + 0.5, "F1 y901-1000 %.1f" % npp_f1, ha="right", fontsize=8)
ax[0].set_ylabel("NPP (g C m-2 yr-1)"); ax[0].legend(fontsize=7); ax[0].set_title("(a) NPP, 100-yr means"); ax[1].set_ylabel("AVLN layers 1-7 (g N m-2)"); ax[1].set_title("(b) rooting-zone AVLN: control -42%, confirms -49 to -54%")
ax[2].set_ylabel("AVLN layer 0 (g N m-2)"); ax[2].set_title("(c) moss-layer AVLN: control flat (0.30 -> 0.29), confirms -27 to -34% (input-limited)"); ax[2].set_xlabel("eq year")
cs = ["CS11", "CS12", "CS21"]; kS, kE = "y901-1000", "y1901-2000"; don = (R["CK"]["series100"][kS]["NPP"] - npp_f1) / npp_f1 * 100
tim = (R["CK"]["series100"][kE]["NPP"] - R["CK"]["series100"][kS]["NPP"]) / npp_f1 * 100; b1 = [(R[s]["series100"][kE]["NPP"] - R["CK"]["series100"][kE]["NPP"]) / npp_f1 * 100 for s in cs]
b = np.arange(3)
ax[3].bar(b, [don] * 3, 0.55, color="#9e9ac8", label="DON switched on (K vs F1 at y901-1000)"); ax[3].bar(b, [tim] * 3, 0.55, bottom=[don] * 3, color="#74c476", label="time trend of the no-change control, y901-1000 -> y1901-2000")
ax[3].bar(b, b1, 0.55, bottom=[don + tim] * 3, color="#fd8d3c", label="B1 effect at y1901-2000 (S vs control)")
tot = [(R[s]["series100"][kE]["NPP"] - npp_f1) / npp_f1 * 100 for s in cs]
for i in range(3): ax[3].text(i, tot[i] - 1.2, "%.1f%%" % tot[i], ha="center", fontsize=9)
ax[3].set_xticks(b); ax[3].set_xticklabels(cs); ax[3].set_ylabel("NPP change vs F1 y901-1000 (% of F1)"); ax[3].legend(fontsize=7, loc="lower left"); ax[3].set_ylim(-20, 1); ax[3].set_title("(d) the 14-17% NPP drop split into DON / time / B1")
plt.tight_layout(); plt.savefig(O/"hg_t2_fig178_control_vs_confirm_npp.png", dpi=130); plt.close()
print("dons %.2f time %.2f b1 %s tot %s" % (don, tim, [round(x, 2) for x in b1], [round(x, 2) for x in tot]))
