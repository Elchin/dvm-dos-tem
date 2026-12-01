#!/usr/bin/env python3
"""§84 item 1 scorer (read only): bin_v4 sp200 (N2_T_R84_V_SP) vs X3's in-process sp (stage1 restart-sp.nc, last 73000 daily rows without the day counter) and vs the union build sp200 from §83 (N2_T_R83_X_SP; both started from the same restart file). usage: an84v.py OUT.json"""
import sys, json, hashlib, subprocess, numpy as np
from pathlib import Path
import netCDF4 as nc
H = Path.home(); X = H / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage1"; U = H / "tem-dev/hg_t2/sites2/N2_T_R83_X_SP/output"; V = H / "tem-dev/hg_t2/sites2/N2_T_R84_V_SP/output"
def cmp_nc(a, b):
    A, B = nc.Dataset(a), nc.Dataset(b); common = sorted(set(A.variables) & set(B.variables)); same, diff = [], {}
    for v in common:
        x, y = np.ma.getdata(A[v][:]), np.ma.getdata(B[v][:])
        if x.shape != y.shape: diff[v] = ["shape"]; continue
        if np.array_equal(x, y, equal_nan=True): same.append(v)
        else: diff[v] = float(np.nanmax(np.abs(x.astype(float) - y.astype(float))))
    return dict(n_common=len(common), n_identical=len(same), differing=diff, only_a=sorted(set(A.variables) - set(B.variables)), only_b=sorted(set(B.variables) - set(A.variables)))
R = {"V4_vs_X3": cmp_nc(V / "restart-sp.nc", X / "restart-sp.nc"), "V4_vs_union": cmp_nc(V / "restart-sp.nc", U / "restart-sp.nc"), "union_vs_X3": cmp_nc(U / "restart-sp.nc", X / "restart-sp.nc")}
sh = lambda c: subprocess.run(c, shell=True, executable="/bin/bash", capture_output=True, text=True).stdout.strip()
for f in ("energy_daily.csv", "water_daily.csv", "moss_daily.csv"):
    R[f] = dict(V4_vs_union_raw=sh(f"cmp {V/f} {U/f} && echo IDENTICAL"),
                V4_vs_X3_nocounter=sh(f"cmp <(tail -n +2 {V/f} | cut -d, -f2-) <(tail -n 73000 {X/f} | cut -d, -f2-) && echo IDENTICAL"),
                union_vs_X3_nocounter=sh(f"cmp <(tail -n +2 {U/f} | cut -d, -f2-) <(tail -n 73000 {X/f} | cut -d, -f2-) && echo IDENTICAL"))
json.dump(R, open(sys.argv[1], "w"), indent=1, default=str)
for k in ("V4_vs_X3", "V4_vs_union", "union_vs_X3"): v = R[k]; print(k, "identical %d / %d; differing %d; only_a %s only_b %s" % (v["n_identical"], v["n_common"], len(v["differing"]), v["only_a"], v["only_b"]))
for f in ("energy_daily.csv", "water_daily.csv", "moss_daily.csv"): print(f, R[f])
