#!/usr/bin/env python3
"""M1RND: compare every variable of every .nc file of two output dirs bit for bit (total_runtime excluded). usage: cmpnc.py dirA dirB [label]"""
import sys, os, numpy as np, netCDF4 as nc
A, B = sys.argv[1], sys.argv[2]; nf = nv = nd = 0; bad = []
fa = sorted(f for f in os.listdir(A) if f.endswith(".nc")); fb = sorted(f for f in os.listdir(B) if f.endswith(".nc"))
if fa != fb: print("FILE LIST DIFFERS", set(fa) ^ set(fb))
for f in fa:
    if f not in fb: continue
    a, b = nc.Dataset(os.path.join(A, f)), nc.Dataset(os.path.join(B, f)); nf += 1
    for v in a.variables:
        if v == "total_runtime": continue
        x, y = np.ma.filled(a[v][:], np.nan), np.ma.filled(b[v][:], np.nan); nv += 1
        if x.shape != y.shape or not np.array_equal(np.asarray(x).view(np.uint8) if x.dtype.kind in "fd" else x, np.asarray(y).view(np.uint8) if y.dtype.kind in "fd" else y):
            nd += 1; bad.append(f + ":" + v)
print("files", nf, "variables", nv, "different", nd, "IDENTICAL" if nd == 0 and fa == fb else "DIFF", bad[:8])
