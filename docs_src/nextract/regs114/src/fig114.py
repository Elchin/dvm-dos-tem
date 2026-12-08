#!/usr/bin/env python3
"""S114 fig 218: cnevenbr 45-52 screen (y51-150 vs REF200) + 300-yr C46 vs C45 vs RI. Left: L1-L3 bulk C:N to yr 300; middle: screen trade-off (G2 DIN %, NPP %, L4-L6 SOC %) vs cnevenbr; right: table."""
import json, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"; R = "/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs114/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
def traj(sites):
    C = np.concatenate([sum(m(nc.Dataset(D + s + "/output/%s_yearly_eq.nc" % v)[v][:])[:, 1:4, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in sites])
    N = np.concatenate([m(nc.Dataset(D + s + "/output/ORGN_yearly_eq.nc")["ORGN"][:])[:, 1:4, 0, 0] for s in sites]); return C.sum(1) / N.sum(1)
A = {"REF": (["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"], "k"), "RI (58.1)": (["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "C0"), "C45": (["N2_T_R113_S_C45", "N2_T_R113_E_C45x"], "C3"), "C46": (["N2_T_R114_S_C46", "N2_T_R114_E_C46x"], "C1"),
     "C47 (150)": (["N2_T_R114_S_C47"], "C5"), "C48 (150)": (["N2_T_R114_S_C48"], "C6"), "C52 (150)": (["N2_T_R114_S_C52"], "C7")}
f, (a, b, c) = plt.subplots(1, 3, figsize=(19, 5.6), gridspec_kw={"width_ratios": [1, 1, 1.3]})
for lab, (ss, col) in A.items():
    x = traj(ss); a.plot(np.arange(1, len(x) + 1), x, color=col, label=lab, lw=2 if lab in ("C46", "C45", "RI (58.1)") else 1)
a.axhline(79, color="r", ls="--", lw=1); a.axhline(36, color="r", ls="--", lw=1); a.set_ylim(50, 102); a.set_xlabel("year from CK restart (re-init to 55 at y0)"); a.set_ylabel("bulk L1-L3 C:N"); a.legend(fontsize=7); a.set_title("organic C:N to yr 300 (cnevenbr sedge+grass)")
S = json.load(open(R + "an102_s114_screen.json")); B = json.load(open(R + "an114_screen.json")); r = S["ref"]
pts = []
for k, v in S.items():
    if not k.startswith("N2") or k.endswith("REF200"): continue
    tag = k.split("_S_")[1]; cn = 58.1 if tag == "RIc" else float(tag[1:]); pts.append((cn, (v["DIN"] / r["DIN"] - 1) * 100, B[tag]["npp_vs_ref_pct"], B[tag]["soc46_vs_ref_pct"], v["score8"]["carried"]))
pts.sort()
b.plot([p[0] for p in pts], [p[1] for p in pts], "o-", color="C0", label="G2 DIN % vs REF (limit 2, expert 1.8)"); b.plot([p[0] for p in pts], [p[2] for p in pts], "s-", color="C2", label="NPP % vs REF")
b.plot([p[0] for p in pts], [p[3] for p in pts], "^-", color="C3", label="L4-L6 SOC % vs REF (limit -5)")
for p in pts: b.annotate("carry" if p[4] else "no", (p[0], p[1]), fontsize=7, xytext=(0, 5), textcoords="offset points", ha="center")
b.axhline(2.0, color="C0", ls=":"); b.axhline(1.8, color="C0", ls="--", lw=.6); b.axhline(-5, color="C3", ls=":"); b.axhline(-3, color="C2", ls=":"); b.set_xlabel("cnevenbr (sedge+grass), RI = 58.1"); b.legend(fontsize=7); b.set_title("screen y51-150 vs REF200")
J = json.load(open(R + "an114_300.json")); K = json.load(open(R + "an102_s114_300.json")); kk = {"RI": "N2_T_R113_E_RIcx", "C45": "N2_T_R113_E_C45x", "C46": "N2_T_R114_E_C46x"}; Rf = K["ref"]
g2 = lambda t: "%+.2f%%" % ((K[kk[t]]["DIN"] / Rf["DIN"] - 1) * 100); lf = lambda t: "/".join("%.1f" % x["A"] for x in J[t]["fit_layers"]); ce = lambda t: "/".join("%.1f" % x for x in J[t]["cn_end"][:3])
rt = json.load(open(R + "root114.json"))
rows = [["y201-300 vs REF300", "RI", "C45", "C46"], ["L1-L3 y300", ce("RI"), ce("C45"), ce("C46")], ["layer fit A L1/L2/L3", lf("RI"), lf("C45"), lf("C46")], ["L3 margin below 79 (>=5)", "0.3 FAIL", "10.3", "8.7"],
        ["G2 DIN (limit 2; expert 1.8)", g2("RI"), g2("C45") + " (1.8 fail)", g2("C46") + " FAIL"], ["G1/G3/G4/G5", "pass", "pass", "pass"], ["(a)/(b)/(c)", "neutral/0.791/1.34", "neutral/0.753/1.44", "neutral/0.762/1.42"],
        ["locked carry", "yes", "yes", "NO (G2 only)"], ["NPP / GPP vs REF", "%+.1f / %+.1f%%" % (J["RI"]["npp_vs_ref_pct"], J["RI"]["gpp_vs_ref_pct"]), "%+.1f / %+.1f%%" % (J["C45"]["npp_vs_ref_pct"], J["C45"]["gpp_vs_ref_pct"]), "%+.1f / %+.1f%%" % (J["C46"]["npp_vs_ref_pct"], J["C46"]["gpp_vs_ref_pct"])],
        ["L4-L6 SOC (limit +-5)", "%+.1f%%" % J["RI"]["soc46_vs_ref_pct"], "%+.1f%% FAIL" % J["C45"]["soc46_vs_ref_pct"], "%+.1f%% FAIL" % J["C46"]["soc46_vs_ref_pct"]],
        ["sedge root C stock gC/m2 (REF %.0f)" % rt["REF300"]["root_C_sedge"], "%.0f" % rt["RI"]["root_C_sedge"], "%.0f" % rt["C45"]["root_C_sedge"], "%.0f" % rt["C46"]["root_C_sedge"]],
        ["live sedge root C:N (obs tussock root 34+-5)", "67.0", "%.1f" % rt["C45"]["liveroot_CN_sedge"], "%.1f" % rt["C46"]["liveroot_CN_sedge"]], ["50+50 chain vs continuous", "identical (S111)", "-", "identical (131 vars)"], ["unit suite", "", "", "664/664"]]
c.axis("off"); t = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(7.5); t.scale(1, 1.35); c.set_title("S114: C46 chosen from screen; fails G2 by 0.00x% at 300 yr; deep SOC gate fails for C45/C46", fontsize=9)
f.tight_layout(); f.savefig("/home/ejafarov/tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig218_s114_cnevenbr.png", dpi=100); print("saved")
