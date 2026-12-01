#!/usr/bin/env python3
"""cmp71.py SITE_A SITE_B [NYEARS]: exact comparison of the eq yearly outputs (first NYEARS or the common length) and restart-pr.nc of two sites (names without N2_T_)."""
import sys, glob, os, hashlib
import numpy as np, netCDF4 as nc
R = os.path.expanduser("~/tem-dev/hg_t2/sites2/N2_T_%s/output/")
a, b = R % sys.argv[1], R % sys.argv[2]
files = sorted(glob.glob(a + "*_yearly_eq.nc")); bad = []; n = 0; ny = None
for f in files:
    g = b + os.path.basename(f)
    if not os.path.exists(g): bad.append((os.path.basename(f), "missing")); continue
    A = nc.Dataset(f); B = nc.Dataset(g)
    v = [k for k in A.variables if k.upper() == os.path.basename(f).split("_")[0]][0]
    x = np.ma.filled(A[v][:], np.nan); y = np.ma.filled(B[v][:], np.nan)
    t = min(x.shape[0], y.shape[0]) if len(sys.argv) < 4 else int(sys.argv[3]); ny = t
    x, y = x[:t], y[:t]; n += 1
    ok = np.array_equal(x, y, equal_nan=True)
    if not ok: bad.append((v, float(np.nanmax(np.abs(x - y)))))
md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
pr = md(a + "restart-pr.nc") == md(b + "restart-pr.nc")
print(f"{sys.argv[1]} vs {sys.argv[2]}: variables compared {n} over {ny} years, differing {len(bad)}, restart-pr.nc identical: {pr}"); [print("  ", x) for x in bad[:6]]
sys.exit(0 if (not bad and pr) else 1)
