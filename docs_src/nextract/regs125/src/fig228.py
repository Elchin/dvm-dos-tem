import json, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"; B = json.load(open(H / "tem-dev/hg_t2/regr125/an125b.json")); Cc = json.load(open(H / "tem-dev/hg_t2/regr125/an125c.json"))
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
def rd(s, v):
    a = np.ma.filled(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a[:, :, 0, 0]
D = {k: (np.concatenate([sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in ss]), np.concatenate([rd(s, "ORGN") for s in ss])) for k, ss in CH.items()}
fig, ax = plt.subplots(1, 2, figsize=(13, 5.4), gridspec_kw=dict(width_ratios=[1.35, 1])); fig.suptitle("§125  Toolik CMT06: L4-L6 (mineral layers 0.25-0.55 m) C:N on the RI and REF 300-yr arms (existing output, no runs)", fontsize=10)
a = ax[0]; yr = np.arange(1, 301); col = {4: "tab:blue", 5: "tab:green", 6: "tab:purple"}
for i in (4, 5, 6):
    a.plot(yr, D["RI"][0][:, i] / D["RI"][1][:, i], color=col[i], lw=1.8, label="RI L%d" % i); a.plot(yr, D["REF"][0][:, i] / D["REF"][1][:, i], color=col[i], ls="--", lw=1.2, label="REF L%d" % i)
    f = B["RI"]["idx%d" % i]["fit_last150"]; a.plot([300, 330], [f["A"]] * 2, color=col[i], ls=":", lw=2)
    a.text(331, f["A"] * {4: 1.12, 5: 0.9, 6: 1.0}[i], "L%d fit A %.0f" % (i, f["A"]), fontsize=7, color=col[i], va="center")
a.axhspan(18.9, 22.5, color="gold", alpha=0.5, label="Koyama mineral 18.9-22.5"); a.set_yscale("log"); a.set_ylim(15, 450); a.set_xlim(0, 380); a.set_xlabel("year"); a.set_ylabel("C:N (SOM C / ORGN)")
a.legend(fontsize=7, ncol=2, loc="center left", bbox_to_anchor=(0.01, 0.3)); a.set_title("RI still falls at y300 (-7 to -8 %/100 yr) but the fits settle near 167 / 171 / 83; the band is 8x lower", fontsize=8)
a = ax[1]; c46 = Cc["RI"]["L4-6"]; nneed = c46["C"] / 21; nn = Cc["RI"]["N_L4-6_by_window"]["y291-300"]; nr = Cc["REF"]["N_L4-6_by_window"]["y291-300"]
v = [nr, nn, nn + 6, 86.3, Cc["spare_donor_N_L1_3_at79"], nneed]; lab = ["REF\nL4-6 N", "RI\nL4-6 N", "RI after pulse\nexhausted (est.)", "re-init pulse\n(one time)", "spare N in L1-3\n(C:N 79 edge)", "N needed for\nL4-6 at C:N 21"]
b = a.bar(range(6), v, color=["0.55", "tab:red", "salmon", "tab:orange", "tab:cyan", "gold"])
for j, x in enumerate(v): a.text(j, x + 8, "%.0f g" % x, ha="center", fontsize=8)
a.set_xticks(range(6)); a.set_xticklabels(lab, fontsize=7); a.set_ylabel("g N m-2"); a.set_title("L4-L6 need +565 g N (6.6x the whole re-init pulse, 28x the spare N in L1-3)", fontsize=8)
plt.tight_layout(rect=(0, 0, 1, 0.94)); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig228_l46_cn.png", dpi=130); print("ok")
