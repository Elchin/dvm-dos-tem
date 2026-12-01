import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/"; S = json.load(open(D + "data78/ser78.json")); R = json.load(open(D + "data78/an78b_FA_FB.json")); O = D + "figs/"
def sm(x, n=20): x = np.array(x, float); return np.convolve(x, np.ones(n) / n, mode="valid")
fig, ax = plt.subplots(2, 3, figsize=(15, 8)); c = {"FA": "tab:blue", "FB": "tab:red"}; lab = {"FA": "A: mode 1 off", "FB": "B: nimmob_thawshare 1"}
for k in ("FA", "FB"):
    e, s = S[k]["eq"], S[k]["sp"]
    ax[0, 0].plot(e["ORGN"], c=c[k], label=lab[k]); ax[0, 1].plot(np.arange(len(sm(e["NETNMIN"]))) + 10, sm(e["NETNMIN"]), c=c[k]); ax[0, 2].plot(np.arange(len(sm(e["NPP"]))) + 10, sm(e["NPP"]), c=c[k])
    ax[1, 0].plot(s["ALD"], c=c[k], lw=.8); ax[1, 1].plot(s["T5_JJA"], c=c[k], lw=.8); ax[1, 2].plot(s["nlayers"], c=c[k], lw=1)
ax[0, 0].set_title("ORGN (gN m-2), eq 1000 yr"); ax[0, 1].set_title("NETNMIN (gN m-2 yr-1), 20-yr mean, eq"); ax[0, 2].set_title("NPP (gC m-2 yr-1), 20-yr mean, eq")
ax[1, 0].set_title("ALD (m), sp 200 yr (layer-quantised)"); ax[1, 1].set_title("T(5 cm) JJA (C), sp"); ax[1, 2].set_title("layer count, sp (A switches 4x, B 0x)")
ax[0, 0].legend(); [a.set_xlabel("model year") for a in ax.flat]; fig.suptitle("§78 R4: CMT06 F1 chain, union build, config as written. A = mode 1 off, B = on (identical thermal config)"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig148_r78_arms.png", dpi=110); plt.close()
# fig149: ALD / T5 reproduction of X3
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
pts = [("record binary P71\nlegacy thermal\n(F1, sp40, §76)", 0.794, 6.13, "gray"), ("union as-written A\n(F1, sp y21-40)", R["N2_T_R78_FA"]["therm_sp_21_40"]["ALD"], R["N2_T_R78_FA"]["therm_sp_21_40"]["T005_JJA"], "tab:blue"),
       ("union as-written B\n(mode 1)", R["N2_T_R78_FB"]["therm_sp_21_40"]["ALD"], R["N2_T_R78_FB"]["therm_sp_21_40"]["T005_JJA"], "tab:red"), ("X3 fl0.03 'win'\n(own params, tr window)", 0.5598, 4.35, "tab:green"), ("X3 fl0.03 'late'", 0.7768, 5.09, "darkgreen")]
for i, (n, a, t, col) in enumerate(pts): ax[0].bar(i, a, color=col); ax[1].bar(i, t, color=col)
for a_, t_ in zip(ax, ("ALD (m)", "JJA T(5 cm) (C)")): a_.set_xticks(range(5)); a_.set_xticklabels([p[0] for p in pts], fontsize=7); a_.set_title(t_)
ax[0].set_ylim(0.4, 0.85); ax[1].set_ylim(3, 6.5); fig.suptitle("§78 ALDGAP / X3: which thermal scheme set reproduces X3?  (X3 used thermal_solver 1, moss_water 1, moss_tc 2: the as-written keys)"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig149_r78_x3_thermal.png", dpi=110); plt.close()
# fig150: mode-1 effect, record lineage vs as-written
fig, ax = plt.subplots(1, 2, figsize=(9, 4)); rec = dict(off=(0.1999, 134.24), on=(0.2560, 147.45)); aw = dict(off=(R["N2_T_R78_FA"]["gate_eq_900_999"]["NETNMIN"], R["N2_T_R78_FA"]["gate_eq_900_999"]["NPP"]), on=(R["N2_T_R78_FB"]["gate_eq_900_999"]["NETNMIN"], R["N2_T_R78_FB"]["gate_eq_900_999"]["NPP"]))
for j, t in enumerate(("NETNMIN (gN m-2 yr-1), eq yr 900-999", "NPP (gC m-2 yr-1), eq yr 900-999")):
    ax[j].bar([0, 1, 3, 4], [rec["off"][j], rec["on"][j], aw["off"][j], aw["on"][j]], color=["lightgray", "gray", "lightblue", "tab:red"]); ax[j].set_xticks([0, 1, 3, 4]); ax[j].set_xticklabels(["record\nlegacy off", "record\nlegacy mode 1", "as-written\noff", "as-written\nmode 1"], fontsize=8); ax[j].set_title(t, fontsize=9)
ax[0].axhline(0.42, ls="--", c="k"); ax[0].text(0, 0.43, "target ~0.42", fontsize=7); fig.suptitle("§78: mode-1 effect on net min and NPP depends on the thermal scheme set (F1 start)"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig150_r78_mode1_effect.png", dpi=110)
