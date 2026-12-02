#!/usr/bin/env python3
"""§94 item 2: bit-identity of a short run A against the leading years of a longer run B (same restart, same config). NetCDF: every variable, time axis
(dim 0 named time) truncated to A's length; restart-eq.nc skipped when lengths differ (end state of a different year). CSV/text: A's lines must equal B's first lines
(header included). usage: cmp94.py dirA dirB"""
import sys, os, numpy as np, netCDF4 as nc
A, B = sys.argv[1], sys.argv[2]; nv = nd = 0; bad = []; skipped = []
fa = sorted(os.listdir(A)); fb = set(os.listdir(B))
for f in fa:
    if f not in fb: bad.append("missing in B: " + f); continue
    pa, pb = os.path.join(A, f), os.path.join(B, f)
    if f.endswith(".nc"):
        a, b = nc.Dataset(pa), nc.Dataset(pb); a.set_auto_mask(False); b.set_auto_mask(False)
        for v in a.variables:
            if v == "total_runtime": continue
            x, y = np.asarray(a[v][:]), np.asarray(b[v][:])
            if x.shape != y.shape and a[v].dimensions and a[v].dimensions[0] == "time" and x.shape[1:] == y.shape[1:] and x.shape[0] <= y.shape[0]: y = y[:x.shape[0]]
            elif x.shape != y.shape: skipped.append(f + ":" + v); continue
            nv += 1
            if x.dtype != y.dtype or x.tobytes() != y.tobytes(): nd += 1; bad.append(f + ":" + v)
    elif f.endswith((".csv", ".txt", ".js")):
        if f == "config_record.js": continue
        la, lb = open(pa).read().splitlines(), open(pb).read().splitlines(); nv += 1
        if lb[:len(la)] != la: nd += 1; bad.append(f)
print("compared", nv, "different", nd, "skipped(shape)", len(skipped), skipped[:6], "IDENTICAL" if nd == 0 and not [x for x in bad if x.startswith("missing")] else "DIFF", bad[:10])
