#!/usr/bin/env python3
"""§98 figures: fig195 gate-3 first check (vs P0 and G1); fig196 FRZRH: never-thawed layers (gate 1 vs gate 1 + option i) and option ii held pool."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G = json.load(open("data/dataN98_gate3.json")); F = json.load(open("data/dataN98_frz_i.json")); F2 = json.load(open("data/dataN98_frz_ii.json"))
P, G1, G3 = G["N2_T_R91_P_P0"], G["N2_T_R96_G_G1"], G["N2_T_R98_G_G3T"]
lab = ["P0\n(gate 0)", "G1\n(gate 1)", "G3T\n(gate 3)"]; col = ["#999999", "#d65f5f", "#4878cf"]
fig, ax = plt.subplots(1, 5, figsize=(17, 4.2))
items = [("ALD yrs 201-300 (m)", [r["ALD_201_300"] for r in (P, G1, G3)], (0.6, 0.71)),
         ("organic thickness 201-300 (m)", [r["organic_thick_201_300"] for r in (P, G1, G3)], (0.23, 0.28)),
         ("organic N end (g N m-2)", [r["organic_N_end"] for r in (P, G1, G3)], (90, 135)),
         ("NPP yrs 201-300", [r["NPP_201_300"] for r in (P, G1, G3)], (100, 128))]
for k, (t, v, yl) in enumerate(items):
    ax[k].bar(range(3), v, color=col); ax[k].set_xticks(range(3)); ax[k].set_xticklabels(lab, fontsize=8); ax[k].set_title(t, fontsize=9); ax[k].set_ylim(*yl)
ax[0].axhspan(P["ALD_201_300"] - 0.02, P["ALD_201_300"] + 0.02, color="g", alpha=0.15); ax[0].axhspan(P["ALD_201_300"] + 0.02, P["ALD_201_300"] + 0.05, color="y", alpha=0.15); ax[0].axhspan(P["ALD_201_300"] - 0.05, P["ALD_201_300"] - 0.02, color="y", alpha=0.15)
ax[1].axhline(P["organic_thick_201_300"] + 0.005, ls="--", c="r", lw=0.8); ax[2].axhline(P["organic_N_end"] * 1.02, ls="--", c="r", lw=0.8)
for r, c, l in ((P, col[0], "P0"), (G1, col[1], "G1"), (G3, col[2], "G3T")):
    ax[4].plot([f["il"] for f in r["never_thawed"]], [f["dN_g_per_m_yr"] * 1000 for f in r["never_thawed"]], "o-", c=c, label=l)
ax[4].set_title("never-thawed mineral layers: dN (mg N m-1 yr-1)", fontsize=9); ax[4].set_xlabel("layer"); ax[4].legend(fontsize=7)
fig.suptitle("§98 item 1: gate 3 first check, 300 yr from the CK restart. ALD +0.2 cm (pass); thickness +0.17 cm (pass); organic N +14.7 % (PLAN limit +2 %: fails); "
             "NPP +9.5 %; L9-L18 N gain 0; N and C budgets closed; T5 vs CK not available (P0 has no TLAYER)", fontsize=9)
fig.tight_layout(); fig.savefig("hg_t2_fig195_s98_gate3_check.png", dpi=130)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
g1 = G1["never_thawed"]; fi = F["N2_T_R98_F_I"]["never_thawed"]
ax[0].plot([f["il"] for f in g1], [f["dC_g_per_m_yr"] for f in g1], "o-", c=col[1], label="gate 1"); ax[0].plot([f["il"] for f in fi], [f["dC_g_per_m_yr"] for f in fi], "s-", c=col[2], label="gate 1 + rh_deep_frozen_mode 1")
ax[0].axhline(0, c="k", lw=0.5); ax[0].set_title("never-thawed layers: dC (g C m-1 yr-1)", fontsize=9); ax[0].legend(fontsize=7); ax[0].set_xlabel("layer")
ax[1].plot([f["il"] for f in g1], [f["dN_g_per_m_yr"] * 1e3 for f in g1], "o-", c=col[1]); ax[1].plot([f["il"] for f in fi], [f["dN_g_per_m_yr"] * 1e3 for f in fi], "s--", c=col[2])
ax[1].set_title("never-thawed layers: dN (mg N m-1 yr-1): 0 in both", fontsize=9); ax[1].set_xlabel("layer")
L = [l.split() for l in open("data/dataN98_frz_ii_FRZN.txt")]; y = np.array([int(l[1]) for l in L]); H = np.array([float(l[2]) for l in L]); fin = np.array([float(l[3]) for l in L])
ax[2].plot(y, H, label="held N at year end"); ax[2].plot(y[1:], fin[1:], label="N into hold per yr"); ax[2].set_xlabel("year"); ax[2].set_ylabel("g N m-2 (yr-1)"); ax[2].legend(fontsize=7)
r = F2["N2_T_R98_F_II"]; ax[2].set_title("rh_frozen_nrelease 1 (gate 1, 100 yr): closed with hold\nres %.1e (max %.1e); without hold max %.3f" % (r["resH_mean"], r["resH_max_abs"], r["res_max_abs"]), fontsize=9)
fig.suptitle("§98 item 3: pre-registered check (gate 1 + option i: dC = dN = 0 in never-thawed layers: PASS) and option ii closure", fontsize=10)
fig.tight_layout(); fig.savefig("hg_t2_fig196_s98_frozen_rh.png", dpi=130)
