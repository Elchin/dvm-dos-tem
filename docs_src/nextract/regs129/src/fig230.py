import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); D = json.load(open(H / "tem-dev/hg_t2/regr129/an129b.json"))
LAB = {"C0": "control (as written)", "nrf": "layer_n_remap_fix off", "ncn": "n_cut_cn_neutral off", "nnf": "soil_negpool_fix off", "nou": "n_org_uptake off", "nousc": "n_org_uptake + n_uptake_shared_cap off", "tfd": "thawfrac_decomp off",
       "vrn": "veg_rm_n_release off", "NB": "nine N keys off (bundle)", "DC": "deep_carbon off", "mws": "moss_water_scheme off", "mtc": "moss_tc_scheme off", "shc": "snowmelt_heat_cap off", "rkh": "richards_ksat_harmonic off",
       "rld": "richards_lowsat_deriv_fix off", "tsx": "thermal_solver + moss_water + snowmelt off", "TH": "thermal group off (9 keys)", "LG": "all 28 new keys off"}
order = list(LAB)
fig, ax = plt.subplots(1, 2, figsize=(15, 6.5), gridspec_kw={"width_ratios": [1.25, 1]})
y = np.arange(len(order))[::-1]
for yi, t in zip(y, order):
    r = D[t]; rate = r["L4_rate_1_100"]; npp = 100 * r["NPP_rel"]; broken = npp < -10
    col = "tab:red" if broken else ("0.55" if t == "C0" else "tab:blue")
    ax[0].barh(yi, rate, color=col, alpha=0.85); ax[0].text(max(rate, 0) + 0.005, yi, "NPP %+.0f%%, dSOC %+.1f t C vs ctl%s" % (npp, r["SOC_rel_vs_ctl"] / 1000, "  (column N -%.0f g at eq y1)" % -r["remap_step"] if r["remap_step"] < -50 else ""), va="center", fontsize=7)
ax[0].set_yticks(y); ax[0].set_yticklabels([LAB[t] for t in order], fontsize=8); ax[0].axvline(D["C0"]["L4_rate_1_100"], color="k", lw=0.8, ls=":"); ax[0].set_xlim(-0.03, 0.62)
ax[0].set_xlabel("first mineral layer (L4) N loss rate, eq y1-100 (g N m-2 yr-1)"); ax[0].set_title("red: NPP down >10% (not viable); grey: control; blue: viable arm", fontsize=9)
for t, c, ls in (("C0", "k", "-"), ("tsx", "tab:blue", "-"), ("mws", "tab:cyan", "-"), ("tfd", "tab:green", "-"), ("DC", "tab:orange", "--"), ("LG", "tab:purple", "--"), ("nou", "tab:red", ":")):
    ax[1].plot([1, 50, 100], [D[t]["yearly"][str(k)]["L4"]["CN"] for k in (1, 50, 100)], color=c, ls=ls, marker="o", label=LAB[t])
ax[1].axhspan(18.9, 22.5, color="gold", alpha=0.5, label="Koyama 18.9-22.5 (not reached from this 84 start)"); ax[1].set_xlabel("eq year"); ax[1].set_ylabel("L4 C:N (SOM C / ORGN, eq geometry)"); ax[1].legend(fontsize=7); ax[1].set_title("L4 C:N, fresh uniform 84.2 start", fontsize=9)
fig.suptitle("§129  isolating arms, CMT06, binR78, fresh pr100 + eq100, one change per arm from the as-written config (R78_FA; control reproduces it bit for bit)", fontsize=10)
plt.tight_layout(rect=(0, 0, 1, 0.95)); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig230_isolating_arms.png", dpi=120); print("ok")
