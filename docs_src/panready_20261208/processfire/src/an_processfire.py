#!/usr/bin/env python3
"""Process-fire fix check (Fireweed 0001 patch): burn years, burned soil C, ignition intensity, identity checks, figures.
usage: an_processfire.py OUTDIR   (writes OUTDIR/data/processfire_summary.json and OUTDIR/figures/*.png)"""
import json, sys, glob, re
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = Path.home() / "tem-dev/panarctic_ready"; R = P / "runs/PF"; HG = Path.home() / "tem-dev/hgmerge/fout"
OUT = Path(sys.argv[1]); (OUT / "data").mkdir(parents=True, exist_ok=True); (OUT / "figures").mkdir(parents=True, exist_ok=True)

def annual(run, var):
    fl = sorted(glob.glob(str(run / f"output/{var}_*_sc.nc")))[0]; a = np.ma.filled(nc.Dataset(fl)[var][:].astype(float), np.nan)
    while a.ndim > 1 and a.shape[-1] == 1: a = a[..., 0]
    if a.ndim > 1: a = np.nansum(a.reshape(a.shape[0], -1), 1)
    return a.reshape(-1, 12).sum(1) if "monthly" in fl else a

def ncsame(d1, d2):
    """all variables in all *.nc of two output dirs equal (bitwise, NaN-aware); returns (n_files, list of differing)"""
    f1 = sorted(Path(d1).glob("*.nc")); bad = []
    names2 = {p.name for p in Path(d2).glob("*.nc")}
    if {p.name for p in f1} != names2: bad.append("file-set differs")
    for f in f1:
        if f.name not in names2: continue
        a, b = nc.Dataset(f), nc.Dataset(Path(d2) / f.name)
        for v in a.variables:
            xa, ya = a[v][:], b[v][:]; x, y = np.ma.getdata(xa), np.ma.getdata(ya)
            same = x.shape == y.shape and np.array_equal(np.ma.getmaskarray(xa), np.ma.getmaskarray(ya)) and \
                   (np.array_equal(x, y) or (x.dtype.kind == "f" and np.array_equal(x, y, equal_nan=True)))
            if not same: bad.append(f"{f.name}:{v}")
    return len(f1), bad

S = {}
runs = {"pre-merge binFC (hgmerge, Fireweed 31051b0)": HG / "F1p_binFC/main", "current binHD (1b755f08, unpatched a3391c0)": R / "FIRE/F1p_binHD/main",
        "fixed binFW (patched a3391c0)": R / "FIRE/F1p_binFW/main"}
cols = ["#c33", "#36c", "#2a2"]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
for k, (lab, run) in enumerate(runs.items()):
    b = annual(run, "BURNSOIL2AIRC"); soc = annual(run, "SOC") / 12.0
    S["F1p " + lab] = dict(burn_years=[int(i) for i in np.nonzero(b > 0)[0]], burned_soilC_per_fire=[round(float(x), 2) for x in b[b > 0]], total=float(np.nansum(b)),
                           burned_vegC_total=float(np.nansum(annual(run, "BURNVEG2AIRC"))), SOC_last=float(soc[-1]))
    ax[0].bar(np.arange(len(b)) + (k - 1) * 0.28, b, 0.28, color=cols[k], label=lab)
    ax[1].plot(soc, color=cols[k], label=lab)
ax[0].set_title("F1p (process fire) main: annual BURNSOIL2AIRC (g C m-2)"); ax[0].set_xlabel("main year"); ax[0].legend(fontsize=7)
ax[1].set_title("F1p main: soil C (annual mean SOC, g C m-2)"); ax[1].set_xlabel("main year"); ax[1].legend(fontsize=7)
fig.suptitle("Process fire: fixed binary burns again in main years 15/30/45/60; unpatched current branch never burns"); fig.tight_layout()
fig.savefig(OUT / "figures/processfire_fig1_f1p_burns.png", dpi=105)

# classic fire, binFW vs binHD: identity of all outputs (spin + main)
fig, ax = plt.subplots(figsize=(7, 4))
for k, (b, col) in enumerate((("binHD", "#36c"), ("binFW", "#2a2"))):
    a = annual(R / f"FIRE/F1c_{b}/main", "BURNSOIL2AIRC"); ax.bar(np.arange(len(a)) + (k - 0.5) * 0.4, a, 0.4, color=col, label=b)
    S[f"F1c classic {b}"] = dict(burn_years=[int(i) for i in np.nonzero(a > 0)[0]], total=float(np.nansum(a)))
for st in ("spin000", "main"):
    n, bad = ncsame(R / f"FIRE/F1c_binFW/{st}/output", R / f"FIRE/F1c_binHD/{st}/output"); S[f"F1c classic binFW==binHD {st}"] = dict(n_files=n, differing=bad)
ax.set_title("F1c (classic fire) main: annual BURNSOIL2AIRC, binHD vs binFW (bit-identical)"); ax.set_xlabel("main year"); ax.legend(); fig.tight_layout()
fig.savefig(OUT / "figures/processfire_fig2_f1c_classic.png", dpi=105)

# debug runs (-n 17 from a copy of the same pre-merge spin restart)
dbg = {"D1 pre-merge binFC": P / "runs/FD/D1_binFC", "D5 current binHD": P / "runs/FD/D5_binHD", "D4 scratch fix binFF": P / "runs/FD/D4_firefix_scratch",
       "PF fixed binFW": R / "DBG_F1p_binFW"}
I = {}
for lab, d in dbg.items():
    t = (d / "dbg.log").read_text(errors="replace"); m = re.search(r"Igniting fire intensity: ([0-9.eE+-]+) kW", t)
    I[lab] = dict(ignited=t.count("Surface fire ignited"), igniting_kW_m2=float(m.group(1)) if m else None, cannot_dry=t.count("cannot dry fuel"),
                  segfault_marker=("Total Seconds" not in t))
S["debug_runs_n17"] = I
n, bad = ncsame(R / "DBG_F1p_binFW/output", P / "runs/FD/D4_firefix_scratch/output"); S["debug binFW == scratch binFF outputs"] = dict(n_files=n, differing=bad)
fig, ax = plt.subplots(figsize=(7, 4)); labs = list(I); v = [I[l]["igniting_kW_m2"] or 0 for l in labs]
ax.bar(range(len(labs)), v, color=["#c33", "#36c", "#999", "#2a2"]); ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, fontsize=8, rotation=10)
for i, x in enumerate(v): ax.text(i, x + 10, f"{x:.2f}" if x else "no ignition", ha="center", fontsize=8)
ax.set_ylabel("Burnup igniting intensity (kW m-2)"); ax.set_title("F1p first FRI fire (main yr 15), -n 17 debug runs, same start restart"); fig.tight_layout()
fig.savefig(OUT / "figures/processfire_fig3_ignition_intensity.png", dpi=105)
json.dump(S, open(OUT / "data/processfire_summary.json", "w"), indent=1); print(json.dumps(S, indent=1))
