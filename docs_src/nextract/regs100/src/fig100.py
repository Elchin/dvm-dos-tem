#!/usr/bin/env python3
"""§100 figures (box): fig199 item 1 (gate 3 + stop-below-table vs the gate-3 CK), fig200 item 2 (hold-until-thaw v2: held pool, closure, chain check)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = json.load(open("data/dataN100_fig.json")); I = json.load(open("data/dataN100_i_G3I.json")); B = json.load(open("data/dataN100_b2a.json"))
g, c = F["N2_T_R100_I_G3I"], F["N2_T_R98_G_G3T"]; y = np.arange(1, 301)
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
a = ax[0, 0]; a.plot(y, np.array(c["ALD"]) * 100, lw=.8, label="gate-3 CK (G3T)"); a.plot(y, np.array(g["ALD"]) * 100, lw=.8, label="gate 3 + stop-below-table (G3I)"); a.axvspan(201, 300, color="0.9"); a.set_ylabel("ALD (cm)"); a.set_title("(a) ALD, mean 201-300: %.1f vs %.1f cm (Δ %.2f, %s)" % (I["ALD"] * 100, I["ALD_ref"] * 100, I["dALD_cm"], I["ALD_band"]), fontsize=9); a.legend(fontsize=8)
a = ax[0, 1]; a.plot(y, c["NPP"], lw=.6, label="G3T"); a.plot(y, g["NPP"], lw=.6, label="G3I"); a.axvspan(201, 300, color="0.9"); a.set_ylabel("NPP (g C m$^{-2}$ yr$^{-1}$)"); a.set_title("(b) NPP, 201-300: %.2f vs %.2f (%+.2f %%)" % (I["NPP"], I["NPP_ref"], I["dNPP_pct"]), fontsize=9); a.legend(fontsize=8)
a = ax[1, 0]; nt = I["never_thawed"]; z = [f["z"] for f in nt]
a.barh(np.arange(len(nt)) - .2, [f["dC_g_per_m_yr"] for f in nt], .4, label="dC"); a.barh(np.arange(len(nt)) + .2, [f["dN_g_per_m_yr"] * 1000 for f in nt], .4, label="dN x1000")
a.text(0, (len(nt) - 1) / 2, "all 10 layers: dC = dN = 0 exactly\n(bars have zero length)", ha="center", fontsize=10); a.set_yticks(range(len(nt))); a.set_yticklabels(["L%d %.2f m" % (f["il"], f["z"]) for f in nt], fontsize=7); a.invert_yaxis(); a.set_xlim(-1, 1); a.legend(fontsize=8)
a.set_title("(c) never-thawed layers (top >= max ALD), change vs CK start, per m per yr:\nmax |dC| = %g, max |dN| = %g (exact zero)" % (I["nt_max_abs_dC"], I["nt_max_abs_dN"]), fontsize=9)
a = ax[1, 1]; k = ["T005_JJA", "T005_DJF", "T005_ann"]; d = [I[x]["d"] for x in k]
a.bar(range(3), d, color=["C0" if I[x]["band"] == "pass" else "C3" for x in k]); a.axhspan(-.1, .1, color="g", alpha=.12); a.set_xticks(range(3)); a.set_xticklabels(["T5 JJA", "T5 DJF", "T5 annual"]); a.set_ylabel("G3I - G3T (K)")
a.set_title("(d) T5 (5 cm) vs the gate-3 CK, yrs 201-300; green = pass band ±0.1 K\nN closure: %s (residual mean %.1e)" % (I["Nclosure"]["closure"], I["Nclosure"]["residual_mean"]), fontsize=9)
fig.suptitle("Fig 199 (§100 item 1): gate 3 + stop-below-table (rh_deep_frozen_mode 1) vs the gate-3 CK, 300 yr from the CK end state (binR98)", fontsize=10); fig.tight_layout()
fig.savefig("hg_t2_fig199_s100_gate3_stop.png", dpi=110)
v = F["N2_T_R100_V_V2C"]; yy = np.arange(1, 101)
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
a = ax[0, 0]; a.plot(yy, v["H"], label="held pool H (year end)"); a.plot(yy, v["hin"], lw=.7, label="into H (net min.)"); a.plot(yy, v["hout"], lw=.7, label="out of H (thaw + immob.)"); a.set_ylabel("g N m$^{-2}$ (yr$^{-1}$)"); a.legend(fontsize=8); a.set_title("(a) v2 held pool, V2C (gate 3 + rh_frozen_nrelease 2), 100 yr", fontsize=9)
a = ax[0, 1]; a.plot(yy[1:], v["res"], lw=.7, label="residual without H"); a.plot(yy[1:], v["resH"], lw=.9, label="residual with ΔH"); a.set_ylabel("dS - (NINPUT - NLOST)"); a.legend(fontsize=8); a.set_title("(b) N closure: with H mean %.1e, max |.| %.1e" % (np.mean(v["resH"]), np.max(np.abs(v["resH"]))), fontsize=9)
a = ax[1, 0]; a.plot(yy, v["imm_hold"], lw=.7, label="immob. from H"); a.plot(yy, v["imm_avln"], lw=.7, label="immob. from AVLN"); a.plot(yy, v["imm_short"], lw=.7, label="immob. demand not met (cap)"); a.legend(fontsize=8); a.set_ylabel("g N m$^{-2}$ yr$^{-1}$"); a.set_title("(c) frozen-part immobilisation (FRZI lines)", fontsize=9)
a = ax[1, 1]; y2 = np.arange(51, 101)
for k, lab in (("N2_T_R100_B_B0", "B0 (no v2) - G3T"), ("N2_T_R100_B_B2", "B2 (v2) - V2C")): a.plot(y2, np.array(F[k]["dALD"]) * 100, lw=.8, label=lab)
a.axhline(0, color="k", lw=.5); a.set_ylabel("ΔALD (cm), 2nd leg vs continuous"); a.legend(fontsize=8)
a.set_title("(d) 50+50 chain: NOT bitwise, in the control (no v2) as well;\nv2 sidecar carries H exactly (0.0273363181037 both ways)", fontsize=9)
fig.suptitle("Fig 200 (§100 item 2): hold-until-thaw v2 (net release, held pool in restart sidecar), binR100", fontsize=10); fig.tight_layout()
fig.savefig("hg_t2_fig200_s100_frz_v2.png", dpi=110); print("ok")
