#!/usr/bin/env python3
# S118: Hg split now "HG" in name (MEHG* count as Hg); first_other 12
"""S117: compare two short-regression trees (spin000, main) on COMMON files and variables (new outputs ignored); split Hg (HG*) vs other variables.
usage: cmp117.py A B -> prints JSON {spin_hg, spin_other, main_hg, main_other, lists}"""
import sys, json, numpy as np, netCDF4
from pathlib import Path
A, B = Path(sys.argv[1]), Path(sys.argv[2]); out = {}
for st in ("spin000", "main"):
    fa = {p.relative_to(A / st) for p in (A / st).rglob("*.nc")}; fb = {p.relative_to(B / st) for p in (B / st).rglob("*.nc")}; hg, oth = [], []; nv = 0
    for r in sorted(fa & fb):
        if r.name == "run_status.nc": continue
        with netCDF4.Dataset(A / st / r) as da, netCDF4.Dataset(B / st / r) as db:
            for v in sorted(set(da.variables) & set(db.variables)):
                x, y = da.variables[v], db.variables[v]; x.set_auto_mask(False); y.set_auto_mask(False); xa, ya = np.asarray(x[:]), np.asarray(y[:]); nv += 1
                if not (xa.shape == ya.shape and xa.tobytes() == ya.tobytes()): (hg if "HG" in v.upper() else oth).append(f"{r.name}:{v}")
    out[st] = dict(nvars=nv, hg=len(hg), other=len(oth), first_other=oth[:12], first_hg=hg[:3], only_a=len(fa - fb), only_b=len(fb - fa))
print(json.dumps(out))
