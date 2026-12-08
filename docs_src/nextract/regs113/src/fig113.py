#!/usr/bin/env python3
"""S113 fig 217: litter C:N lever (CMT06 sedge/grass cnevenbr copies). Left: bulk L1-L3 C:N per year; middle: L3; right: y201-300 table vs REF300."""
import json, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"; R = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs113/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
def traj(sites):
    C = np.concatenate([sum(m(nc.Dataset(D + s + "/output/%s_yearly_eq.nc" % v)[v][:])[:, 1:4, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in sites])
    N = np.concatenate([m(nc.Dataset(D + s + "/output/ORGN_yearly_eq.nc")["ORGN"][:])[:, 1:4, 0, 0] for s in sites]); return C.sum(1) / N.sum(1), C[:, 2] / N[:, 2]
A = {"REF (R111+R112)": (["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"], "k"), "RI cont. F1-F5 (cnevenbr 58.1)": (["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "C0"),
     "C50": (["N2_T_R113_S_C50"], "C2"), "C45 (300 yr)": (["N2_T_R113_S_C45", "N2_T_R113_E_C45x"], "C3"), "C40": (["N2_T_R113_S_C40"], "C4")}
f, (a, b, c) = plt.subplots(1, 3, figsize=(18, 5.4), gridspec_kw={"width_ratios": [1, 1, 1.25]})
J = json.load(open(R + "an113_300.json")); Js = json.load(open(R + "an113_screen.json"))
for lab, (ss, col) in A.items():
    x, x3 = traj(ss); t = np.arange(1, len(x) + 1); a.plot(t, x, color=col, label=lab, lw=2 if "300" in lab or "cont" in lab else 1); b.plot(t, x3, color=col, lw=2 if "300" in lab or "cont" in lab else 1)
for ax, ttl in ((a, "bulk L1-L3 C:N"), (b, "L3 C:N")):
    ax.axhline(79, color="r", ls="--", lw=1); ax.axhline(36, color="r", ls="--", lw=1); ax.set_xlabel("year from CK restart (RI re-init to 55 at y0)"); ax.set_ylabel("C:N"); ax.set_title(ttl); ax.set_ylim(50, 102)
a.legend(fontsize=8)
fa = lambda d, k: "%.1f / %.0f" % (d[k]["fit"]["A"], d[k]["fit"]["tau"]); fl = lambda d, k: "%.1f" % max(x["A"] for x in d[k]["fit_layers"])
rows = [["y201-300 vs REF300", "RI (cont.)", "C45"], ["root/litter C:N L2-6", "%.0f" % J["RI300c"]["litter"]["layerCN_12mo"][2], "%.0f" % J["C45_300"]["litter"]["layerCN_12mo"][2]],
        ["L1-L3 y300", "/".join("%.1f" % v for v in J["RI300c"]["cn_end"][:3]), "/".join("%.1f" % v for v in J["C45_300"]["cn_end"][:3])],
        ["bulk fit A / tau (yr)", fa(J, "RI300c"), fa(J, "C45_300")], ["max layer fit A", fl(J, "RI300c"), fl(J, "C45_300")], ["exit >79 projected", "none", "none"],
        ["G1-G5", "pass", "pass"], ["(a) uptake (output)", "+2.1% neutral", "+11.6% improved"], ["(b) CN_org ratio", "0.791 improved", "0.753 improved"], ["(c) org_ugg ratio", "1.34 improved", "1.44 improved"],
        ["carry (locked rule)", "CARRIED", "CARRIED"], ["NPP / GPP", "%+.1f%% / %+.1f%%" % (J["RI300c"]["npp_vs_ref_pct"], J["RI300c"]["gpp_vs_ref_pct"]), "%+.1f%% / %+.1f%%" % (J["C45_300"]["npp_vs_ref_pct"], J["C45_300"]["gpp_vs_ref_pct"])],
        ["ALD (an102)", "0.698 (ref 0.683)", "0.701"], ["L4-L6 SOC", "%+.1f%%" % J["RI300c"]["soc46_vs_ref_pct"], "%+.1f%%" % J["C45_300"]["soc46_vs_ref_pct"]],
        ["N drift %/100 yr", "%.2f" % J["RI300c"]["Ndrift_pct_per100"], "%.2f" % J["C45_300"]["Ndrift_pct_per100"]], ["SN / give-up", "0 / 0", "0 / 0"],
        ["screen y51-150 vs REF200", "G2 DIN +2.3% FAIL", "CARRIED (G2 +1.8%)"]]
c.axis("off"); tb = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); tb.auto_set_font_size(False); tb.set_fontsize(8); tb.scale(1, 1.35)
c.set_title("S113 litter C:N lever: CMT06 sedge+grass cnevenbr 58.1 -> 45 (param copies)", fontsize=9)
f.tight_layout(); f.savefig("/home/ejafarov/tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig217_s113_litter_cn.png", dpi=100); print("saved")
