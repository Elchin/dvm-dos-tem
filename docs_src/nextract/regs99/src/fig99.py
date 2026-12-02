#!/usr/bin/env python3
"""§99 figures: fig197 T5/ALD gate 3 vs the gate-0 CK reference (§79 bands); fig198 T1 candidates on gate 3 vs P0 and paired vs the gate-3 CK."""
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = json.load(open("data/dataN99_t5.json"))
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
k = ["T005_JJA", "T005_DJF", "T005_ann", "T050_ann", "T100_ann"]; v = [T[x]["d"] for x in k]
ax[0].bar(range(5), v, color="#4878cf"); ax[0].axhspan(-0.1, 0.1, color="g", alpha=0.15); ax[0].axhspan(0.1, 0.5, color="y", alpha=0.15); ax[0].axhspan(-0.5, -0.1, color="y", alpha=0.15)
ax[0].set_xticks(range(5)); ax[0].set_xticklabels(["T5 JJA", "T5 DJF", "T5 ann", "T50 ann", "T100 ann"], fontsize=8); ax[0].set_ylim(-0.6, 0.6); ax[0].set_ylabel("gate 3 - CK (K)")
ax[0].set_title("yrs 201-300: all pass (|d| <= 0.1 K; REVIEW 0.1-0.5 shaded)", fontsize=9)
ax[1].bar([0], [T["ALD"]["d_cm"]], color="#4878cf"); ax[1].axhspan(-2, 2, color="g", alpha=0.15); ax[1].axhspan(2, 5, color="y", alpha=0.15); ax[1].axhspan(-5, -2, color="y", alpha=0.15)
ax[1].set_xticks([0]); ax[1].set_xticklabels(["ALD"]); ax[1].set_ylim(-6, 6); ax[1].set_ylabel("gate 3 - CK (cm)"); ax[1].set_title("ALD +0.22 cm (pass)", fontsize=9)
fig.suptitle("§99 item 1: gate-3 first check completed against a gate-0 CK reference with layer temperatures (= P0 bitwise for ALD, ORGN): PASS", fontsize=10)
fig.tight_layout(); fig.savefig("hg_t2_fig197_s99_gate3_T5.png", dpi=130)
P = json.load(open("data/dataN99_s8_vsP0.json")); Q = json.load(open("data/dataN99_s8_vsG3.json")); G = json.load(open("data/dataN99_g98.json"))
arms = [("N2_T_R98_G_G3T", "CK gate 3"), ("N2_T_R99_V_R03G3", "T1 r=0.3\ngate 3"), ("N2_T_R99_V_TTBG3", "T1+T2+budget\ngate 3")]
def sc(D, s, key): return D[s]["score8"][key] if s in D else None
fig, ax = plt.subplots(1, 4, figsize=(17, 4.3))
for j, (key, t, th) in enumerate([("a_dU_rel", "(a) implied uptake dU (%)", [-5, 5]), ("b_CNorg_ratio", "(b) CN_org ratio", [0.95, 1.05]), ("c_orgugg_ratio", "(c) org_ugg ratio", [1.10])]):
    x = range(3); vp = [sc(P, s, key) * (100 if j == 0 else 1) for s, _ in arms]
    vq = [(sc(Q, s, key) * (100 if j == 0 else 1)) if s in Q else 0 for s, _ in arms]
    ax[j].bar([i - 0.2 for i in x], vp, 0.4, label="vs P0 (carry ref)", color="#999999"); ax[j].bar([i + 0.2 for i in x], vq, 0.4, label="paired vs CK gate 3", color="#4878cf")
    [ax[j].axhline(h, ls="--", c="r", lw=0.8) for h in th]; ax[j].set_xticks(list(x)); ax[j].set_xticklabels([a for _, a in arms], fontsize=8); ax[j].set_title(t, fontsize=9)
ax[0].legend(fontsize=7)
npp = [G[s]["NPP_201_300"] for s, _ in arms]; ax[3].bar(range(3), npp, color="#4878cf"); ax[3].axhline(G["N2_T_R91_P_P0"]["NPP_201_300"] * 1.1, ls="--", c="r", lw=0.8)
ax[3].axhline(G["N2_T_R91_P_P0"]["NPP_201_300"], c="k", lw=0.8); ax[3].set_ylim(100, 130); ax[3].set_xticks(range(3)); ax[3].set_xticklabels([a for _, a in arms], fontsize=8)
ax[3].set_title("NPP yrs 201-300 (P0 black, +10 % red)", fontsize=9)
fig.suptitle("§99 item 2: on gate 3, vs P0 both T1 arms fail G3 NPP (+12.4 / +13.3 %), not carried; paired vs CK gate 3 both carried, 0 events", fontsize=10)
fig.tight_layout(); fig.savefig("hg_t2_fig198_s99_gate3_candidates.png", dpi=130)
