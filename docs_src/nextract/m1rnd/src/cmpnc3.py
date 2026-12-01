#!/usr/bin/env python3
"""M1RND: compare every variable of every .nc file of two output dirs bit for bit (total_runtime excluded). usage: cmpnc.py dirA dirB [label]"""
import sys, os, numpy as np, netCDF4 as nc
A, B = sys.argv[1], sys.argv[2]; nf = nv = nd = 0; bad = []
fa = sorted(f for f in os.listdir(A) if f.endswith(".nc")); fb = sorted(f for f in os.listdir(B) if f.endswith(".nc"))
if fa != fb: print("FILE LIST DIFFERS", set(fa) ^ set(fb))
for f in fa:
    if f not in fb: continue
    a, b = nc.Dataset(os.path.join(A, f)), nc.Dataset(os.path.join(B, f)); a.set_auto_mask(False); b.set_auto_mask(False); nf += 1
    for v in a.variables:
        if v == "total_runtime": continue
        x, y = np.atleast_1d(np.asarray(a[v][:])), np.atleast_1d(np.asarray(b[v][:])); nv += 1
        if x.shape != y.shape or x.dtype != y.dtype or x.tobytes() != y.tobytes():
            nd += 1; bad.append(f + ":" + v)
print("files", nf, "variables", nv, "different", nd, "IDENTICAL" if nd == 0 and fa == fb else "DIFF", bad[:8])
