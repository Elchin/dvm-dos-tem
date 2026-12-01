#!/usr/bin/env python3
"""§82 item 2 scorer (read-only): restart-pr.nc, restart-sp.nc and the first K eq yearly outputs of the union build (binR81, no env switch, X3 config/params copies) vs X3's own stage1 files. usage: an82x.py OUT.json K"""
import sys, json, numpy as np
from pathlib import Path
import netCDF4 as nc
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage1"; S = Path.home() / "tem-dev/hg_t2/sites2"; K = int(sys.argv[2]); R = {}
def cmp_restart(a, b):
    A, B = nc.Dataset(a), nc.Dataset(b); common = sorted(set(A.variables) & set(B.variables)); same = []; diff = {}
    for v in common:
        x, y = np.ma.filled(A[v][:], np.nan), np.ma.filled(B[v][:], np.nan)
        if x.shape != y.shape: diff[v] = ["shape", list(x.shape), list(y.shape)]; continue
        if np.array_equal(x, y, equal_nan=True): same.append(v)
        else:
            d = np.nanmax(np.abs(x.astype(float) - y.astype(float))); diff[v] = ["maxabs", float(d), float(np.nanmax(np.abs(y.astype(float)))) if y.size else 0.0]
    return dict(n_common=len(common), n_identical=len(same), differing=diff, only_mine=sorted(set(A.variables) - set(B.variables)), only_x3=sorted(set(B.variables) - set(A.variables)))
if (S / "N2_T_R82_X_PE/output/restart-pr.nc").exists(): R["restart_pr"] = cmp_restart(S / "N2_T_R82_X_PE/output/restart-pr.nc", X / "restart-pr.nc")
if (S / "N2_T_R82_X_SP/output/restart-sp.nc").exists(): R["restart_sp"] = cmp_restart(S / "N2_T_R82_X_SP/output/restart-sp.nc", X / "restart-sp.nc")
eq = {}
for f in sorted((S / "N2_T_R82_X_PE/output").glob("*_yearly_eq.nc")):
    v = f.name.split("_")[0]; g = X / f.name
    if not g.exists(): continue
    x = np.ma.filled(nc.Dataset(f)[v][:], np.nan); y = np.ma.filled(nc.Dataset(g)[v][:K], np.nan)
    n = min(len(x), K); ok = np.array_equal(x[:n], y[:n], equal_nan=True)
    eq[v] = dict(years=n, identical=bool(ok), maxabs=float(np.nanmax(np.abs(x[:n].astype(float) - y[:n].astype(float)))) if not ok else 0.0)
R["eq_first_K_years"] = eq
json.dump(R, open(sys.argv[1], "w"), indent=1, default=str)
for k, v in R.items():
    if k.startswith("restart"): print(k, "identical %d / %d common vars; differing %s; only mine %s; only X3 %s" % (v["n_identical"], v["n_common"], {a: b for a, b in list(v["differing"].items())[:6]}, v["only_mine"], v["only_x3"]))
print("eq", {v: (e["years"], e["identical"], e["maxabs"]) for v, e in eq.items()})
