#!/usr/bin/env python3
"""S115 fig 219: L4-L6 SOC attribution. Left: L4-L6 SOC to yr 300 (REF/RI/C45/C46 chains). Middle: cumulative y1-150 L4-L6 C budget differences (an115b). Right: summary table."""
import json, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"; R = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs115/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
def s46(sites): return np.concatenate([sum(m(nc.Dataset(D + s + "/output/%s_yearly_eq.nc" % v)[v][:])[:, 4:7, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")).sum(1) for s in sites])
A = {"REF": (["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"], "k"), "RI": (["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "C0"), "C45": (["N2_T_R113_S_C45", "N2_T_R113_E_C45x"], "C3"), "C46": (["N2_T_R114_S_C46", "N2_T_R114_E_C46x"], "C1")}
f, (a, b, c) = plt.subplots(1, 3, figsize=(19, 5.6), gridspec_kw={"width_ratios": [1, 1.1, 1.1]})
ref = s46(A["REF"][0])
for k, (ss, col) in A.items(): x = s46(ss); a.plot(np.arange(1, len(x) + 1), (x / ref - 1) * 100, color=col, label=k, lw=2)
a.axhline(-5, color="r", ls="--", lw=1, label="deep-SOC gate -5%"); a.set_xlabel("year"); a.set_ylabel("L4-L6 SOC vs REF (%)"); a.legend(fontsize=8); a.set_title("deep (L4-L6) SOC vs REF")
J = json.load(open(R + "an115b.json")); terms = [("i_root_litter", "(i) root litter in"), ("ii_rate_litterCN", "(ii) kd(litter C:N) rate"), ("ii_poolsize_other", "(ii) Rh pool-size/other"), ("iii_d2m", "(iii) d2m delivery"), ("dS", "net dS")]
cmp = ["RI_vs_REF", "C45_vs_REF", "C45_vs_RI"]; x = np.arange(len(terms)); w = 0.27
for i, k in enumerate(cmp): b.bar(x + (i - 1) * w, [J[k][t] for t, _ in terms], w, label=k.replace("_", " "))
b.set_xticks(x); b.set_xticklabels([l for _, l in terms], rotation=20, fontsize=8); b.axhline(0, color="k", lw=.6); b.set_ylabel("cumulative gC m-2, y1-150"); b.legend(fontsize=8); b.set_title("L4-L6 C budget differences (diag reruns, RHSOM by layer)")
rows = [["term (y1-150)", "RI vs REF", "C45 vs RI"], ["net dS L4-L6", "%.0f" % J["RI_vs_REF"]["dS"], "%.0f" % J["C45_vs_RI"]["dS"]], ["(i) root litter in", "%+.0f" % J["RI_vs_REF"]["i_root_litter"], "%+.0f" % J["C45_vs_RI"]["i_root_litter"]],
        ["(ii) Rh net", "%+.0f" % J["RI_vs_REF"]["ii_rh_total"], "%+.0f" % J["C45_vs_RI"]["ii_rh_total"]], ["  of which kd(litter C:N)", "%+.0f (x%.3f)" % (J["RI_vs_REF"]["ii_rate_litterCN"], J["RI_vs_REF"]["kd_factor"]), "%+.0f (x%.3f)" % (J["C45_vs_RI"]["ii_rate_litterCN"], J["C45_vs_RI"]["kd_factor"])],
        ["(iii) d2m delivery", "%+.0f" % J["RI_vs_REF"]["iii_d2m"], "%+.0f" % J["C45_vs_RI"]["iii_d2m"]], ["(iv) root NPP / alloc", "%+.1f%% / %+.1f%%" % (J["RI_vs_REF"]["iv_rootNPP_pct"], J["RI_vs_REF"]["iv_alloc_pct"]), "%+.1f%% / %+.1f%%" % (J["C45_vs_RI"]["iv_rootNPP_pct"], J["C45_vs_RI"]["iv_alloc_pct"])],
        ["dominant", "(iii) d2m respire (RI design)", "(ii) kd ~ litterCN^-0.784 (direct + donor)"], ["y300 L4-L6 SOC vs REF", "-4.5%", "C45 -7.1% / C46 -6.8%"], ["lever screen", "-", "none run: (i)+(iv) can recover <~0.4 pt"]]
c.axis("off"); t = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.45); c.set_title("S115 verdict: deep-SOC loss of the root C:N lever is set by litter-C:N-dependent decomposition", fontsize=9)
f.tight_layout(); f.savefig("/home/ejafarov/tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig219_s115_deepsoc_attr.png", dpi=100); print("saved")
