#!/usr/bin/env python3
"""Bitwise compare of every variable in the common NetCDF files of two output dirs. usage: cmpdir.py NEW OLD -> 'files n vars m diffs k'"""
import sys
from pathlib import Path
import numpy as np, netCDF4 as nc
a, b = Path(sys.argv[1]), Path(sys.argv[2]); nf = nv = nd = 0; bad = []
def raw(x):
    x.set_auto_maskandscale(False); return np.asarray(x[:])
for f in sorted(a.glob('*.nc')):
    g = b / f.name
    if not g.exists(): continue
    nf += 1
    with nc.Dataset(f) as x, nc.Dataset(g) as y:
        for v in x.variables:
            if v not in y.variables: continue
            nv += 1; p, q = raw(x[v]), raw(y[v])
            same = p.shape == q.shape and p.tobytes() == q.tobytes()
            if not same: nd += 1; bad.append(f.name + ':' + v)
print(f'{a.parent.name} vs {b.parent.name}: files {nf} vars {nv} diffs {nd}', bad[:10])
