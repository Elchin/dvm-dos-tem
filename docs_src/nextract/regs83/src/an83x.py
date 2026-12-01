#!/usr/bin/env python3
"""§83 item 2 scorer (read only): sp200 of the union build (binR81, no env switch) from a COPY of X3's end-of-eq restart vs X3's stage-1 restart-sp.nc (all variables) and vs X3's daily CSVs (energy_daily, water_daily, moss_daily: last 200*365 rows = the sp stage). usage: an83x.py OUT.json"""
import sys, json, subprocess, numpy as np
from pathlib import Path
import netCDF4 as nc
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage1"; D = Path.home() / "tem-dev/hg_t2/sites2/N2_T_R83_X_SP/output"; R = {}
A, B = nc.Dataset(D / "restart-sp.nc"), nc.Dataset(X / "restart-sp.nc"); common = sorted(set(A.variables) & set(B.variables)); same, diff = [], {}
for v in common:
    x, y = np.ma.getdata(A[v][:]), np.ma.getdata(B[v][:])
    if x.shape != y.shape: diff[v] = ["shape"]; continue
    if np.array_equal(x, y, equal_nan=True): same.append(v)
    else: diff[v] = ["maxabs", float(np.nanmax(np.abs(x.astype(float) - y.astype(float))))]
R["restart_sp"] = dict(n_common=len(common), n_identical=len(same), differing=diff, only_mine=sorted(set(A.variables) - set(B.variables)), only_x3=sorted(set(B.variables) - set(A.variables)))
for f in ("energy_daily.csv", "water_daily.csv", "moss_daily.csv"):
    mine = D / f; n = sum(1 for _ in open(mine)) - 1
    r = subprocess.run(f"cmp <(tail -n +2 {mine}) <(tail -n {n} {X / f}) && echo IDENTICAL", shell=True, executable="/bin/bash", capture_output=True, text=True)
    R[f] = dict(rows=n, result=(r.stdout.strip() or r.stderr.strip() or r.stdout)[:200])
json.dump(R, open(sys.argv[1], "w"), indent=1, default=str)
v = R["restart_sp"]; print("restart-sp: identical %d / %d common; differing %s; only mine %s; only X3 %s" % (v["n_identical"], v["n_common"], {a: b for a, b in list(v["differing"].items())[:8]}, v["only_mine"], v["only_x3"]))
for f in ("energy_daily.csv", "water_daily.csv", "moss_daily.csv"): print(f, R[f])
