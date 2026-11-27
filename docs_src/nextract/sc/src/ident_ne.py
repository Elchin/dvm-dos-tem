#!/usr/bin/env python3
"""Bitwise identity of every NetCDF variable (all output + restart files) between two run trees.
usage: ident_ne.py DIR_A DIR_B [DIR_A DIR_B ...]  -> one line per pair + totals; nonzero exit on any difference."""
import sys, numpy as np, netCDF4
from pathlib import Path
bad = 0; out = []
args = sys.argv[1:]
for a, b in zip(args[::2], args[1::2]):
    A, B = Path(a), Path(b); fa = sorted(p.relative_to(A) for p in A.rglob("*.nc")); fb = sorted(p.relative_to(B) for p in B.rglob("*.nc"))
    nv = nd = 0; diffs = []
    if fa != fb: diffs.append(f"filesets differ: only A {sorted(set(fa)-set(fb))[:5]} only B {sorted(set(fb)-set(fa))[:5]}")
    for r in sorted(set(fa) & set(fb)):
        with netCDF4.Dataset(A / r) as da, netCDF4.Dataset(B / r) as db:
            if set(da.variables) != set(db.variables): diffs.append(f"{r}: varsets differ")
            for v in sorted(set(da.variables) & set(db.variables)):
                x = da.variables[v]; y = db.variables[v]; x.set_auto_mask(False); y.set_auto_mask(False)
                xa = np.asarray(x[:]); ya = np.asarray(y[:]); nv += 1
                same = xa.shape == ya.shape and xa.dtype == ya.dtype and xa.tobytes() == ya.tobytes()
                if not same: nd += 1; diffs.append(f"{r}:{v}")
    bad += len(diffs)
    out.append(f"{a} vs {b}: files {len(fa)} vars {nv} differing {nd} {'IDENTICAL' if not diffs else 'DIFF ' + ' '.join(diffs[:8])}")
print("\n".join(out)); print("TOTAL_DIFF", bad); sys.exit(1 if bad else 0)
