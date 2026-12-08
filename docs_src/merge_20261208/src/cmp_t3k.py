#!/usr/bin/env python3
"""Bitwise NEW (hgmerge/out/T3K_*) vs OLD (hg_t2/out/FCA0_*) over every common NetCDF variable (copy of cmp_m5.py logic)."""
import json
from pathlib import Path
import numpy as np, netCDF4 as nc
import os; M = Path.home()/"tem-dev/hgmerge"/os.environ.get("OUTDIR","out"); T = Path.home()/"tem-dev/hg_t2/out"
res = {}
for c in ("TVC", "HPC"):
    for st in ("spin000", "main"):
        a = M/f"T3K_{c}_Warming_nfeed/{st}/output"; b = T/f"FCA0_{c}_Warming_nfeed/{st}/output"
        fa = {p.name for p in a.glob("*.nc")}; fb = {p.name for p in b.glob("*.nc")}
        nv = 0; diffs = []
        for f in sorted(fa & fb):
            with nc.Dataset(a/f) as A, nc.Dataset(b/f) as B:
                for v in A.variables:
                    if v == "total_runtime": continue
                    if v not in B.variables: diffs.append([f, v, "missing"]); continue
                    x = np.ma.getdata(A[v][:]); y = np.ma.getdata(B[v][:]); nv += 1
                    if x.shape != y.shape: diffs.append([f, v, "shape"]); continue
                    if x.tobytes() != y.tobytes():
                        d = float(np.nanmax(np.abs(x.astype(float)-y.astype(float)))) if x.dtype.kind in "fi" else None
                        rel = float(np.nanmax(np.abs(x-y)/np.maximum(np.abs(y),1e-30))) if x.dtype.kind=="f" else None
                        diffs.append([f, v, d, rel])
        res[f"{c}_{st}"] = dict(files_common=len(fa & fb), only_new=sorted(fa-fb), only_old=sorted(fb-fa), vars=nv, ndiff=len(diffs), diffs=diffs[:40])
print(json.dumps(res, indent=1))
print("SUMMARY", {k: (v["files_common"], v["vars"], v["ndiff"]) for k, v in res.items()})
