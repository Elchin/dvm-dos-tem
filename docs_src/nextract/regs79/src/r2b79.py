#!/usr/bin/env python3
"""§79 item 4 (0 core-h, existing output only): full list of differing variables union (regr78/U_OFF) vs binP71 (regr71/B), first differing time index per variable and size. usage: r2b79.py OUT.json"""
import sys, json, numpy as np, netCDF4
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/nextract/wt/tests/regression")); from identdir import compare_dirs
H = Path.home() / "tem-dev/hg_t2"; A, B = H / "regr71/B", H / "regr78/U_OFF"; R = {}
for st in ("spin000", "main"):
    da, db = A / st / "output", B / st / "output"; nf, d = compare_dirs(da, db); R[st] = {"files": nf, "differing_files": len(d), "all_diffs_nonHG": [x for x in d if not x.startswith("HG")], "n_HG": sum(x.startswith("HG") for x in d)}
    rows = []
    for f in sorted(da.glob("*.nc")):
        g = db / f.name
        if not g.exists() or f.name.startswith(("HG", "restart")): continue
        a, b = netCDF4.Dataset(f), netCDF4.Dataset(g)
        for v in a.variables:
            if v not in b.variables or a[v].ndim < 1 or a[v].dtype.kind not in "fi": continue
            x, y = np.array(a[v][:], float), np.array(b[v][:], float)
            if x.shape != y.shape: rows.append((f.name, v, "shape", None, None)); continue
            x[x < -9000] = np.nan; y[y < -9000] = np.nan; ne = ~((x == y) | (np.isnan(x) & np.isnan(y)))
            if not ne.any(): continue
            t = np.where(ne.reshape(ne.shape[0], -1).any(1))[0]; dd = np.nanmax(np.abs(x - y)); sc = np.nanmax(np.abs(x)) or 1
            rows.append((f.name, v, int(t[0]), float(dd), float(dd / sc)))
    R[st]["first_diff_rows"] = sorted(rows, key=lambda r: (r[2] if isinstance(r[2], int) else -1))[:60]; R[st]["n_vars_differing_nonHG"] = len(rows)
json.dump(R, open(sys.argv[1], "w"), indent=1, default=str)
for st in R:
    print("==", st, {k: v for k, v in R[st].items() if k not in ("first_diff_rows", "all_diffs_nonHG")})
    for r in R[st]["first_diff_rows"][:25]: print("   ", r)
