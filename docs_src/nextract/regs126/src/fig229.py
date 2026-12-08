import numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
ARMS = [("F1 start 83.8 (initsoln 2206)", "N2_T_RBLD_F1", "0.4"), ("P1 start 52.8 (3500)", "N2_T_INIT_P1", "tab:blue"), ("INITA start 24.3 (7600)", "N2_T_INITA_P1", "tab:red"), ("INITM = INITA + nimmob_thawshare 1", "N2_T_INITM_P1", "tab:orange")]
def rd(s, v):
    a = np.array(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:, :, 0, 0], float); a[(a < -9000) | (np.abs(a) > 1e20)] = np.nan; return a
fig, ax = plt.subplots(1, 3, figsize=(15, 5), sharey=True); fig.suptitle("§126  existing cold-start eq runs (F1 config, Toolik CMT06, 1000 yr): C:N of the first three mineral layers (idx6-8, 0.32-0.63 m; RI's L4-L6 equivalent)", fontsize=10)
for nm, s, c in ARMS:
    C = sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); N = rd(s, "ORGN"); cn = C / N
    for k, i in enumerate((6, 7, 8)):
        ax[k].plot(np.arange(1, 1001), cn[:, i], color=c, lw=1.4, ls="--" if "INITM" in nm else "-", label=nm)
for k, i in enumerate((6, 7, 8)):
    ax[k].axhspan(18.9, 22.5, color="gold", alpha=0.5, label="Koyama 18.9-22.5 (top 5 cm of mineral)"); ax[k].set_yscale("log"); ax[k].set_ylim(10, 100); ax[k].set_title("idx%d (mineral %d of 3)" % (i, k + 1), fontsize=9); ax[k].set_xlabel("eq year")
ax[0].set_ylabel("C:N (SOM C / ORGN)"); ax[0].legend(fontsize=7, loc="upper right")
plt.tight_layout(rect=(0, 0, 1, 0.93)); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig229_coldstart_mineral_cn.png", dpi=125); print("ok")
