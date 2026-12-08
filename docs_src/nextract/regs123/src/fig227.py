import json, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"; B = json.load(open(H / "tem-dev/hg_t2/regr123/bud123.json"))
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
def y(s, v):
    a = np.ma.filled(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a[..., 0, 0]
st = {}; fl = {}
for k, ss in CH.items():
    st[k] = np.concatenate([np.nansum(y(s, "ORGN").reshape(y(s, "NLOST").shape[0], -1), 1) + np.nansum(y(s, "AVLN").reshape(y(s, "NLOST").shape[0], -1), 1) + y(s, "VEGNTOT") + np.nan_to_num(y(s, "DEADN")) + np.nan_to_num(y(s, "DWDN")) for s in ss])
    fl[k] = {v: np.concatenate([y(s, v) for s in ss]) for v in ("NINPUT", "NLOST", "DONLOST")}
print("NINPUT std RI/REF", float(np.std(fl["RI"]["NINPUT"])), float(np.std(fl["REF"]["NINPUT"])), "min/max", float(fl["RI"]["NINPUT"].min()), float(fl["RI"]["NINPUT"].max()))
fig, ax = plt.subplots(1, 2, figsize=(13, 5.4)); fig.suptitle("§123  Toolik CMT06 column N budget, y201-300 (RI = R113 chain, REF = R111/R112 chain; existing output, no runs)", fontsize=10)
a = ax[0]; lab = ["input\n(NINPUT)", "DIN overland", "DIN drainage", "DON (n_don_sol 0.022)", "net gain\n(stock change)"]
for i, (arm, c) in enumerate((("REF", "0.55"), ("RI", "tab:red"))):
    q = B[arm]["y201-300"]; v = [q["NINPUT"], q["over"], q["drain"], q["DONLOST"], q["dSTOCK_per_yr"]]
    a.bar(np.arange(5) + (i - 0.5) * 0.38, v, 0.38, color=c, label=arm)
    for j, x in enumerate(v): a.text(j + (i - 0.5) * 0.38, x + 0.008, ("%.3f" % x) if x > 1e-3 else "%.0e" % x, ha="center", fontsize=7)
a.axhline(0.048, color="tab:blue", ls=":", lw=1); a.text(2.0, 0.07, "Kuparuk basin\nDON export 0.048 [S]", color="tab:blue", fontsize=7, ha="center")
a.set_xticks(np.arange(5)); a.set_xticklabels(lab, fontsize=8); a.set_ylabel("g N m-2 yr-1"); a.legend(fontsize=8)
a.set_title("RI gain 0.108 = 18% of input (REF 0.127 = 21%); DIN overland flat (RI/REF 1.01), DON scales (1.34)", fontsize=8)
a = ax[1]; yr = np.arange(1, 301); d = st["RI"] - st["REF"]; cl = np.cumsum(fl["RI"]["NLOST"] - fl["REF"]["NLOST"]); cd = np.cumsum(fl["RI"]["DONLOST"] - fl["REF"]["DONLOST"])
a.plot(yr, d, "k-", label="extra N still in the column (RI - REF)"); a.plot(yr, cl, "tab:red", label="cumulative extra loss (NLOST incl. DON)"); a.plot(yr, cd, "tab:orange", ls="--", label="  of which DON"); a.axhline(86.33, color="0.5", ls=":", label="re-init N added at load, 86.33")
a.set_xlabel("year"); a.set_ylabel("g N m-2"); a.legend(fontsize=8); a.set_title("added N: 90.5% still in the column at year 300; 9.5% lost (DON 6.0%, DIN 3.5%)", fontsize=8)
plt.tight_layout(rect=(0, 0, 1, 0.94)); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig227_toolik_nbudget.png", dpi=130); print("ok", round(float(d[-1]), 2), round(float(cl[-1]), 2), round(float(cd[-1]), 2))
