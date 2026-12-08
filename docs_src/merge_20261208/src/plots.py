#!/usr/bin/env python3
"""Merge 2026-12-08 figures + summary JSON. Run in ~/tem-dev/hgmerge. Writes wt/docs_src/figures_merge_20261208/."""
import json, numpy as np, netCDF4 as nc, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
M = Path.home()/"tem-dev/hgmerge"; T = Path.home()/"tem-dev/hg_t2"
FD = M/"wt/docs_src/figures_merge_20261208"; FD.mkdir(parents=True, exist_ok=True)
def ann(run, var, how):
    f = [run/"main/output"/f"{var}_{r}_sc.nc" for r in ("yearly","monthly") if (run/"main/output"/f"{var}_{r}_sc.nc").exists()][0]
    with nc.Dataset(f) as d: x = np.ma.getdata(d[var][:]).astype(float)
    while x.ndim > 1: x = x.sum(axis=1) if x.shape[1] in (10, 22, 23) or x.ndim > 2 else x[:, 0]
    if "monthly" in f.name: x = x.reshape(-1, 12); x = x.sum(1) if how == "sum" else x[:, -1]
    return x
yr = np.arange(1950, 2025)
V = [("VEGC", "last", "VEGC (g C/m2)"), ("SOC", "last", "SOC (g C/m2, Dec)"),
     ("BURNSOIL2AIRC", "sum", "BURNSOIL2AIRC (g C/m2/yr)"), ("AVLN", "last", "AVLN (g N/m2, Dec)")]
S = {}
fig, ax = plt.subplots(len(V), 3, figsize=(13, 10), sharex=True)
for j, c in enumerate(["F1c", "F1p", "E1"]):
    a, b = M/f"fout/{c}_binFC", M/f"fout2/{c}_binHMg"; S[c] = {}
    for i, (v, how, lab) in enumerate(V):
        xa, xb = ann(a, v, how), ann(b, v, how)
        ax[i, j].plot(yr, xa, "k-", lw=1.4, label="pre-merge (feat/hg-fconn, binFC)")
        ax[i, j].plot(yr, xb, "r--", lw=1.2, label="merge (WIEMIP4, fire 1)")
        ax[i, 0].set_ylabel(lab, fontsize=8)
        S[c][v] = dict(pre_mean=float(xa.mean()), new_mean=float(xb.mean()), pre_last=float(xa[-1]), new_last=float(xb[-1]),
                       max_abs_diff=float(np.max(np.abs(xa - xb))))
    ax[0, j].set_title({"F1c": "F1c classic FRI fire", "F1p": "F1p process (Fireweed/Burnup) FRI fire", "E1": "E1 classic explicit fire"}[c], fontsize=9)
ax[0, 0].legend(fontsize=7); fig.suptitle("Fire smoke cases (TVC_Warming_nfeed base, 75-yr main), pre-merge vs merge/hg-upstream-fire-20261208", fontsize=10)
fig.tight_layout(); fig.savefig(FD/"merge_fig1_fire_smoke.png", dpi=110); plt.close(fig)
# fig 2: fire off, Hg off, HPC_Warming_nfeed: pre-merge (binR runs) vs ungated WIEMIP4 (binHM) vs gated (binHMg)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6)); S["fireoff_HPC_Warming_nfeed"] = {}
for i, (v, how, lab) in enumerate([("AVLN", "last", "AVLN (g N/m2, Dec)"), ("ALD", "last", "ALD (m)"), ("VEGC", "last", "VEGC (g C/m2)")]):
    r0, r1, r2 = [ann(p, v, how) for p in (T/"out/R0P_B/HPC_Warming_nfeed", M/"out/PROD/HPC_Warming_nfeed", M/"out2/PROD/HPC_Warming_nfeed")]
    ax[i].plot(yr, r0, "k-", lw=1.6, label="pre-merge (binR)"); ax[i].plot(yr, r1, "b-", lw=1, label="WIEMIP4 ungated (binHM)")
    ax[i].plot(yr, r2, "r:", lw=1.6, label="merge, gated (binHMg)"); ax[i].set_title(lab, fontsize=9)
    S["fireoff_HPC_Warming_nfeed"][v] = dict(ungated_max_abs_diff=float(np.max(np.abs(r1 - r0))), gated_max_abs_diff=float(np.max(np.abs(r2 - r0))))
ax[0].legend(fontsize=7); fig.suptitle("Fire off, Hg off: HPC_Warming_nfeed. The ungated WIEMIP4 changes move fire-off runs; gated (fire_wiemip_fixes -1 -> 0) is bit-identical", fontsize=9)
fig.tight_layout(); fig.savefig(FD/"merge_fig2_fireoff_gating.png", dpi=110); plt.close(fig)
json.dump(S, open(FD/"merge_summary.json", "w"), indent=1); print(json.dumps(S, indent=1))
