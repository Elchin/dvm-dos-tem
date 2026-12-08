#!/usr/bin/env python3
import json, sys, glob
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = Path.home() / "tem-dev/panarctic_ready"; OUT = Path(sys.argv[1])
# 1. sensitivity pair (layer_n_remap_fix 1 + layer_bookkeep_fix 1), same scoring as item 1
src = open(P / "an_item1.py").read().split("S = {r: score(r)")[0]; sys.argv = ["x", str(OUT)]; exec(src)
S = {r: score(r) for r in ("I1S_T06U", "I1S_T06A")}
json.dump(S, open(OUT / "data/item1_sensitivity_layerfix_scores.json", "w"), indent=1)
keys = ["y0_cn_min", "SOC_drift", "MINEC_drift", "GPP_last10", "NPP_last10", "Ncol_soil_drift", "N_closure_resid_maxabs", "C_closure_resid_maxabs", "safetynet_events", "veg_giveups", "T5_JJA_last10", "T5_DJF_last10", "ALD_last10"]
L = ["| metric | T06 U, layer fixes on | T06 A, layer fixes on |", "|---|---|---|"]
f = lambda x: ("%.4g" % x) if isinstance(x, float) else str(x)
for k in keys: L.append("| %s | %s | %s |" % (k, f(S["I1S_T06U"][k]), f(S["I1S_T06A"][k])))
for h in ("fibric", "humic", "mineral", "first_mineral"): L.append("| C:N last yr %s | %s | %s |" % (h, f(S["I1S_T06U"]["CN_last_year"][h]), f(S["I1S_T06A"]["CN_last_year"][h])))
for h in ("moss", "organic", "unrooted", "total"): L.append("| AVLN last yr %s | %s | %s |" % (h, f(S["I1S_T06U"]["AVLN_split_last"][h]), f(S["I1S_T06A"]["AVLN_split_last"][h])))
(OUT / "data/item1_sensitivity_table.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
# AVLN figure: total AVLN series for the 4 Toolik runs
fig, ax = plt.subplots(figsize=(8, 4.5))
A = json.load(open(OUT / "data/item1_scores.json"))
for r, lab, col, ls in (("I1_T06U", "U, legacy layer N remap", "#999", "-"), ("I1_T06A", "A, legacy layer N remap", "#1a7", "-")):
    ax.semilogy(np.maximum(A[r]["_series"]["AVLN"], 1e-3), ls, color=col, label=lab)
for r, lab, col in (("I1S_T06U", "U, layer_n_remap_fix 1 + bookkeep 1", "#666"), ("I1S_T06A", "A, layer_n_remap_fix 1 + bookkeep 1", "#c60")):
    ax.semilogy(np.maximum(S[r]["_series"]["AVLN"], 1e-3), "--", color=col, label=lab)
ax.set_xlabel("eq year (after pr10)"); ax.set_ylabel("column AVLN (g N m-2)"); ax.legend(fontsize=8)
ax.set_title("PANREADY fig 5: Toolik CMT06 column AVLN, 65 eq yr (NOT equilibrium)"); fig.tight_layout(); fig.savefig(OUT / "figures/panready_fig5_item1_avln.png", dpi=105)
# 2. process-fire: existing pre-merge vs merged F1p / F1c main runs (hgmerge fout, fout2), annual burned soil C
H = Path.home() / "tem-dev/hgmerge"
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2)); fr = {}
for j, case in enumerate(("F1p", "F1c")):
    for run, lab, col in ((H / f"fout/{case}_binFC/main", "pre-merge binFC", "#c33"), (H / f"fout2/{case}_binHMg/main", "merged binHMg", "#36c")):
        fl = glob.glob(str(run / "output/BURNSOIL2AIRC_*_sc.nc"))[0]; k = "BURNSOIL2AIRC"; a = np.ma.filled(nc.Dataset(fl)[k][:].astype(float), np.nan)
        a = a[..., 0, 0] if a.ndim == 3 else a; a = a.reshape(-1, 12).sum(1) if "monthly" in fl else a
        fr[f"{case}_{lab}"] = dict(burn_years=[int(i) for i in np.nonzero(a > 0)[0]], total=float(np.nansum(a)))
        ax[j].bar(np.arange(len(a)) + (0.2 if "merged" in lab else -0.2), a, 0.4, color=col, label=lab)
    ax[j].set_title(f"{case} main: annual BURNSOIL2AIRC (g C m-2)"); ax[j].set_xlabel("main year"); ax[j].legend(fontsize=8)
fig.suptitle("PANREADY fig 6: process fire (F1p) burns pre-merge, not after merge; classic (F1c) burns in both (existing hgmerge runs)"); fig.tight_layout()
fig.savefig(OUT / "figures/panready_fig6_fire_f1p.png", dpi=105)
json.dump(fr, open(OUT / "data/fire_burn_summary.json", "w"), indent=1); print(json.dumps(fr))
