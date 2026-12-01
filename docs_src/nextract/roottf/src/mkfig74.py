import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data74/"; L = lambda n: json.load(open(D + n + ".json"))
a = L("an74a")["arms"]; b = L("an74b"); c = L("an74c"); pl = L("pl74"); td = L("td74"); tb = L("td74b"); mb = L("m1res74b"); ms = L("ms74")
# ---------------- figure 140
f, ax = plt.subplots(2, 2, figsize=(14, 10))
A = ax[0, 0]; ks = ["A1", "A01", "A05", "A20"]; xs = [0, 0.01, 0.05, 0.2]
A.plot(xs, [b[k]["avln_sp"]["unrooted"] for k in ks], "o-", c="#d62728", label="unrooted AVLN (sp 150-199, g N m-2)")
A.plot(xs, [b[k]["avln_sp"]["rooted_soil"] for k in ks], "s-", c="#2ca02c", label="rooted soil AVLN")
A.axhline(b["M1"]["avln_sp"]["unrooted"], c="#1f77b4", ls=":", label="mode 1 (no ROOTTF): unrooted %.3f" % b["M1"]["avln_sp"]["unrooted"]); A.axhline(b["F1"]["avln_sp"]["unrooted"], c="#888", ls=":", label="F1: %.3f" % b["F1"]["avln_sp"]["unrooted"])
A.set_xscale("symlog", linthresh=0.01); A.set_xlabel("roottf_access a (0 = off)"); A.set_ylabel("AVLN (g N m-2)"); A.set_ylim(0, 3.3)
A2 = A.twinx(); A2.plot(xs, [a[k]["net_min"] for k in ks], "^--", c="#9467bd", label="net min, whole soil"); A2.plot(xs, [sum(a[k]["layer_net"][1:6]) for k in ks], "v--", c="#ff7f0e", label="net min, O horizon (layers 1-5)")
A2.set_ylabel("net N mineralisation (g N m-2 yr-1)"); A2.set_ylim(0.2, 0.5); h1, l1 = A.get_legend_handles_labels(); h2, l2 = A2.get_legend_handles_labels(); A.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper right")
A.set_title("a  ROOTTF sweep (INITA recipe, no mode 1)\nunrooted pool 1.98 -> 0.92 g, net min +4 %, deep C:N -1 %", fontsize=9)
B = ax[0, 1]; lay = np.arange(5, 11)
for k, o, col in (("A1", -0.27, "#888"), ("A05", 0, "#d62728"), ("A20", 0.27, "#8c1c13")):
    v = np.array(pl[k]["y20-39"]["nextract_by_layer"])[5:11]; B.bar(lay + o, np.maximum(v, 1e-5), 0.26, color=col, label="a = %s: layers 5-10 extraction" % {"A1": "0", "A05": "0.05", "A20": "0.2"}[k])
    r = np.array(pl[k]["y20-39"]["nextract_rtf_by_layer"])[5:11]
    if r.sum() > 0: B.bar(lay + o, np.maximum(r, 1e-5), 0.26, color="none", edgecolor="k", hatch="//", label="  of which through the ROOTTF gate" if k == "A20" else None)
B.set_yscale("log"); B.set_xlabel("soil layer (0.7 m = L9 top; pool layer L9 holds %.2f g AVLN)" % pl["A1"]["y20-39"]["avln_mean"][9]); B.set_ylabel("N extraction (g N m-2 yr-1, log), pr100 + eq40 years 20-39"); B.legend(fontsize=7)
B.set_title("b  per-layer uptake: gate open in %d of 240 months in L9, %d in L8;\nvia the gate %.4f / %.4f of %.2f g N m-2 yr-1" % (pl["A05"]["y20-39"]["rtf_gate_months_by_layer"][9], pl["A05"]["y20-39"]["rtf_gate_months_by_layer"][8], pl["A05"]["y20-39"]["total_rtf"], pl["A20"]["y20-39"]["total_rtf"], pl["A05"]["y20-39"]["total"]), fontsize=8)
C = ax[1, 0]; x = np.arange(4); w = 0.26
for k, o, col, lab in (("A1", -w, "#d62728", "INITA - F1"), ("A05", 0, "#ff7f0e", "INITA + ROOTTF 0.05 - F1"), ("M05", w, "#1f77b4", "INITA + mode 1 + ROOTTF 0.05 - F1")):
    v = [td[k][m] - td["F1"][m] for m in ("T_0307_annual", "T_0307_Aug", "T_0307_Oct", "T_0307_Dec")]; C.bar(x + o, v, w, color=col, label=lab)
C.set_xticks(x); C.set_xticklabels(["annual", "Aug", "Oct", "Dec"]); C.axhline(0, c="k", lw=.6); C.set_ylabel("T difference at 0.3-0.7 m (K), sp years 150-199")
C.set_title("c  thermal drift: ROOTTF < 0.03 K; INITA vs F1 summer -0.15, winter +0.15, annual +0.03 K;\nALD %.3f vs %.3f m" % (td["A1"]["ALD_mean"], td["F1"]["ALD_mean"]), fontsize=8); C.legend(fontsize=7)
D_ = ax[1, 1]; arms = list(mb["per_arm"]); obs = []; exp = []; lab = []
for k in arms:
    for st in ("eq", "sp"): obs.append(mb["per_arm"][k][st]["observed"]); exp.append(mb["per_arm"][k][st]["rms_expected"]); lab.append(k + " " + st)
obs = np.array(obs); exp = np.array(exp); D_.errorbar(range(len(obs)), np.zeros(len(obs)), yerr=exp, fmt="none", ecolor="#bbb", elinewidth=9, label="+-1 sigma if every pool is rounded to float32 once a month")
D_.plot(range(len(obs)), obs, "o", c="#d62728", label="observed double-precision residual (restart store change - sum(NINPUT - NLOST))"); D_.axhline(0, c="k", lw=.6)
D_.set_xticks(range(len(obs))); D_.set_xticklabels(lab, rotation=60, fontsize=7); D_.set_ylabel("g N"); D_.legend(fontsize=7, loc="upper right")
D_.set_title("d  M1RES: INITM eq 3.1e-3 g = 0.6 sigma of the float32 rounding bound;\nrms z = %.2f over 10 budgets, no mode 1 dependence" % np.sqrt(np.mean(np.array(mb["z"]) ** 2)), fontsize=8)
plt.tight_layout(); plt.savefig("/workspace/hg/nloss/figs/hg_t2_fig140_roottf_thermal_m1res.png", dpi=125)
# ---------------- figure 141
f, ax = plt.subplots(1, 2, figsize=(13, 5))
A = ax[0]; names = ["legacy fixed\n(all arms)", "moss_dyn 2, default\n25 kg m-3, from the\nCMT06 moss C of\nF1 / INITA", "observed live moss\nImnavait WET\n(U11B, 2.0 +- 1.0)", "observed live moss\nImnavait MAT\n(U11C, 2.5 +- 1.1)", "DOS-TEM dmax\nlowland (moss_dyn 1)"]
vals = [1.0, 100 * ms["INITA_eq"]["mode2_thick_m"], 2.0, 2.5, 6.0]; err = [0, 0, 1.0, 1.1, 0]; cols = ["#888", "#d62728", "#2ca02c", "#2ca02c", "#1f77b4"]
A.bar(range(5), vals, yerr=err, color=cols, capsize=4); A.set_xticks(range(5)); A.set_xticklabels(names, fontsize=7); A.set_ylabel("live moss thickness (cm)")
for i, v in enumerate(vals): A.text(i, v + 0.15 + err[i], "%.2f" % v, ha="center", fontsize=8)
A.set_title("a  moss thickness: the model's moss C would give 0.15-0.19 cm, observed live moss is ~2 cm", fontsize=9)
B = ax[1]; keys = ["F1_eq", "INITA_eq", "INITM_eq", "A05_eq"]; bottom = np.zeros(len(keys)); colr = {4: "#aaa", 5: "#2ca02c", 6: "#1f77b4"}; lab = {4: "lichens (PFT 4)", 5: "feather moss (5)", 6: "Sphagnum (6)"}
for ip in (4, 5, 6):
    v = np.array([ms[k]["C_moss_parts"][str(ip)] for k in keys]); B.bar(range(len(keys)), v, bottom=bottom, color=colr[ip], label=lab[ip]); bottom += v
B.axhline(112.5, c="k", ls="--", lw=.8); B.text(3.4, 117, "112.5 gC m-2 = 1 cm (mode 2 default)", fontsize=7, ha="right"); B.axhline(115 * 0.45, c="#2ca02c", ls=":"); B.text(3.4, 55, "Toolik MNT moss biomass 115 g m-2 x 0.45 = 52 gC m-2 (Riedel 2005)", fontsize=7, ha="right", color="#2ca02c")
B.set_xticks(range(len(keys))); B.set_xticklabels(["F1 eq", "INITA eq", "INITM eq", "A05 eq"]); B.set_ylabel("live moss C of the nonvascular PFTs (gC m-2)"); B.legend(fontsize=7, loc="center right"); B.set_title("b  model moss C (17-21 gC m-2) vs thickness target", fontsize=9)
plt.tight_layout(); plt.savefig("/workspace/hg/nloss/figs/hg_t2_fig141_moss_scope.png", dpi=125); print("ok")
