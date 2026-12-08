# §132b: NPP of the RI/REF chains (y201-300), existing-arm table for organic AVLN, ugg-vs-C:N relation, figure 231. Existing output only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"; R = H / "tem-dev/hg_t2/regr132"
d = json.load(open(R / "an132a.json")); scan = json.load(open(R / "scan132.json"))
def npp(ss):
    out = []
    for s in ss:
        a = nc.Dataset(S / s / "output/NPP_monthly_eq.nc")["NPP"][:]; a = np.ma.filled(a.astype(float), 0.0); a[np.abs(a) > 1e20] = 0.0
        a = a.reshape(a.shape[0], -1).sum(axis=1) if a.ndim > 1 else a; out.append(a.reshape(-1, 12).sum(axis=1))
    return np.concatenate(out)
o = {}
for arm, ss in (("RI", ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"]), ("REF", ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"])):
    n = npp(ss); o["NPP_" + arm] = {k: float(n[a:b].mean()) for k, (a, b) in {"y1-10": (0, 10), "y91-100": (90, 100), "y201-300": (200, 300)}.items()}
o["NPP_RI_over_REF_y201-300_pct"] = (o["NPP_RI"]["y201-300"] / o["NPP_REF"]["y201-300"] - 1) * 100; print(o)
# ugg vs organic C:N (RI and REF windows)
pts = [(d[a][k]["CN_org"], d[a][k]["org_mean_ugg"], a, k) for a in ("RI", "REF") for k in ("y1-10", "y91-100", "y191-200", "y291-300")]
x = np.log([p[0] for p in pts]); y = np.log([p[1] for p in pts]); pf = np.polyfit(x, y, 1); o["ugg_vs_CN"] = dict(exponent=float(pf[0]), A=float(np.exp(pf[1])), r2=float(1 - np.sum((y - np.polyval(pf, x)) ** 2) / np.sum((y - y.mean()) ** 2)))
for cn in (36, 45, 50, 55, 56, 60, 69, 79, 100): o["ugg_at_CN_%d" % cn] = float(np.exp(np.polyval(pf, np.log(cn))))
print(o["ugg_vs_CN"], {k: round(v, 2) for k, v in o.items() if k.startswith("ugg_at")})
# existing arms (last 100 yr or as stated), organic ugg from scan132 (an102 conversion, CMT06 bulk density); reference noted
arms = [
 ("CK-era (binR91-R99), ref P0 0.70", None, None),
 ("P0 (T1 off)", "N2_T_R91_P_P0", "#888"), ("T1 r=0.1 (R01)", "N2_T_R91_P_R01", "#4c72b0"), ("T1 r=0.3 (R03)", "N2_T_R91_P_R03", "#4c72b0"), ("T1 r=1.0 (R10)", "N2_T_R91_P_R10", "#4c72b0"),
 ("T2 alone", "N2_T_R91_P_T2", "#c44e52"), ("T1 r=0.3 + T2 (R03T2)", "N2_T_R91_P_R03T2", "#55a868"), ("T1 + T2 + budget (TTB)", "N2_T_R95_S_TTB", "#55a868"), ("T2 + budget (T2B)", "N2_T_R95_S_T2B", "#c44e52"),
 ("fnloss factor 1.0 (F10)", "N2_T_R92_F_F10", "#8172b2"), ("fnloss 0.03 (F03)", "N2_T_R92_F_F03", "#8172b2"), ("fnloss 0.01 (F01)", "N2_T_R92_F_F01", "#8172b2"),
 ("gate 3, ref G3T 0.88", None, None), ("G3T (gate 3 control)", "N2_T_R98_G_G3T", "#888"), ("T1 + gate 3", "N2_T_R99_V_R03G3", "#4c72b0"), ("TTB + gate 3", "N2_T_R99_V_TTBG3", "#55a868"),
 ("mineral N added, ref REF 0.96 (y201-300)", None, None), ("REF (§101)", "N2_T_R101_W_REF", "#888"), ("A21: L4-L8 at C:N 21 (+814 g)", "N2_T_R101_W_A21", "#dd8452"), ("A246: L4-L6 at 24.6 (+533 g)", "N2_T_R102_V_A246", "#dd8452"), ("A21L78: L7-L8 only", "N2_T_R102_W_A21L78", "#dd8452"),
 ("as-written keys removed one at a time, ref C0 1.16 (eq y1-100, uniform start)", None, None), ("C0 control", "N2_T_R129_C0", "#888"), ("remove thawfrac_decomp", "N2_T_R129_tfd", "#937860"), ("remove layer_n_remap_fix", "N2_T_R129_nrf", "#937860"), ("remove n_org_uptake", "N2_T_R129_nou", "#937860"), ("remove moss_water_scheme", "N2_T_R129_mws", "#937860"), ("remove veg_rm_n_release", "N2_T_R129_vrn", "#937860"), ("remove all 28 new keys (LG)", "N2_T_R129_LG", "#937860"),
]
tab = {}
for lab, s, c in arms:
    if s: tab[lab] = dict(site=s, n=scan[s]["n"], ugg=scan[s]["ugg"])
o["arms"] = tab
fig, ax = plt.subplots(1, 3, figsize=(21, 8.2), gridspec_kw=dict(width_ratios=[1.05, 0.9, 1.25]))
a = ax[0]; a.axhspan(2, 24, color="#cfe8cf", alpha=0.6, label="band 2-24")
for arm, col in (("RI", "#c44e52"), ("REF", "#4c72b0")):
    s = np.array(d[arm]["series_org_ugg"]); alt = np.array(d[arm]["series_org_ugg_alt"]); x = np.arange(1, len(s) + 1)
    a.plot(x, s, color=col, lw=0.6, alpha=0.4); a.plot(x[9:] - 4.5, np.convolve(s, np.ones(10) / 10, "valid"), color=col, lw=2.2, label=arm + " (bulk density, record conversion)")
    a.plot(x[9:] - 4.5, np.convolve(alt, np.ones(10) / 10, "valid"), color=col, lw=1.4, ls="--", label=arm + " (C/0.5 mass, sensitivity)")
a.set_yscale("log"); a.set_ylim(0.5, 6); a.set_yticks([0.5, 0.7, 1, 1.5, 2, 3, 4, 6]); a.set_yticklabels(["0.5", "0.7", "1", "1.5", "2", "3", "4", "6"]); a.set_xlabel("model year"); a.set_ylabel("organic AVLN (ug N per g soil, types 1-2)"); a.set_title("(a) organic-layer mean, RI and REF, Toolik CMT06"); a.legend(fontsize=8, loc="upper right"); a.grid(alpha=0.3, which="both")
b = ax[1]; w = 0.1; keys = ["y1-10", "y91-100", "y191-200", "y291-300"]; xs = np.arange(3)
for i, (arm, col) in enumerate((("RI", "#c44e52"), ("REF", "#4c72b0"))):
    for j, k in enumerate(keys):
        v = [d[arm][k][f"L{l}"]["ugg"] for l in (1, 2, 3)]; b.bar(xs + (i * 4 + j - 3.5) * w, v, w, color=col, alpha=0.35 + 0.2 * j, label=f"{arm} {k}" if True else None)
b.axhspan(2, 24, color="#cfe8cf", alpha=0.6); b.set_yscale("log"); b.set_ylim(0.2, 30); b.set_xticks(xs); b.set_xticklabels(["L1 fibric\n3 cm, 1.8 kg/m2", "L2 fibric\n7 cm, 4.2 kg/m2", "L3 humic\n14 cm, 29 kg/m2\n(83% of the mass)"]); b.set_ylabel("ug N per g soil"); b.set_title("(b) by layer; bars: yr 1-10, 91-100, 191-200, 291-300", fontsize=10); b.legend(fontsize=6.5, ncol=2, loc="upper right"); b.grid(alpha=0.3, which="both")
c = ax[2]; ypos = 0; yt = []; yl = []
for lab, s, col in arms:
    if s is None: c.text(0.02, ypos, lab, fontsize=8, fontweight="bold", va="center"); ypos += 1; continue
    v = scan[s]["ugg"]; c.barh(ypos, v, color=col, alpha=0.85); c.text(v + 0.03, ypos, "%.2f" % v, va="center", fontsize=7.5); yt.append(ypos); yl.append(lab); ypos += 1
c.axvline(2, color="g", lw=1.5, ls="--"); c.set_yticks(yt); c.set_yticklabels(yl, fontsize=7.5); c.invert_yaxis(); c.set_xlim(0, 3); c.set_xlabel("organic AVLN (ug/g), last 100 yr of each run (A21/A246: y201-300)"); c.set_title("(c) existing arms (same conversion; bands differ by reference)"); c.grid(alpha=0.3, axis="x")
fig.suptitle("Fig 231 - item 3: organic AVLN at Toolik CMT06 (existing output only; band 2-24 ug/g; record conversion AVLN / (dz x bulk density) x 1e6)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, 0.96])
Path(H / "tem-dev/hg_t2/figs").mkdir(exist_ok=True); fig.savefig(sys.argv[2], dpi=130)
json.dump(o, open(sys.argv[1], "w"), default=float, indent=1)
