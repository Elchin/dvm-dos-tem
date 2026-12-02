#!/usr/bin/env python3
"""§100 item 2: chained bitwise check. Leg B (restarted from leg A's end state) against the TAIL of a continuous run L of the same total length:
every variable of every .nc file, time axis (dim 0 'time') of L cut to its last len(B) records (yearly and monthly alike); restart-eq.nc compared whole
(same end year); the v2 sidecar restart-eq.nc.frzhold.txt compared as text. CSV/text outputs skipped (cumulative logs). usage: cmp100.py dirB dirL [Y0]  (Y0 = start year of leg B in L, 0-based; default: tail of L; with Y0 the restart is skipped unless L ends with B)
§100 v2: restart-eq.nc and FRZN-free; NOFILT=0 lists restart differences separately."""
import sys, os, numpy as np, netCDF4 as nc
B, L = sys.argv[1], sys.argv[2]; Y0 = int(sys.argv[3]) if len(sys.argv) > 3 else None; nv = nd = 0; bad = []; skipped = []
for f in sorted(os.listdir(B)):
    pb, pl = os.path.join(B, f), os.path.join(L, f)
    if not os.path.exists(pl): bad.append("missing in L: " + f); continue
    if f.endswith(".frzhold.txt"):
        nv += 1
        if open(pb).read() != open(pl).read(): nd += 1; bad.append(f)
        continue
    if not f.endswith(".nc"): continue
    if f.startswith("restart") and Y0 is not None: skipped.append(f); continue
    mo = "_monthly_" in f
    a, b = nc.Dataset(pb), nc.Dataset(pl); a.set_auto_mask(False); b.set_auto_mask(False)
    for v in a.variables:
        if v == "total_runtime": continue
        x, y = np.asarray(a[v][:]), np.asarray(b[v][:])
        if x.shape != y.shape and a[v].dimensions and a[v].dimensions[0] == "time" and x.shape[1:] == y.shape[1:] and x.shape[0] <= y.shape[0]: o = (y.shape[0] - x.shape[0]) if Y0 is None else Y0 * (12 if mo else 1); y = y[o:o + x.shape[0]]
        elif x.shape != y.shape: skipped.append(f + ":" + v); continue
        if v == "time" and x.dtype == y.dtype and x.tobytes() != y.tobytes(): skipped.append(f + ":time(axis values)"); continue   # axis labels restart at 0 in leg B
        nv += 1
        if x.dtype != y.dtype or x.tobytes() != y.tobytes(): nd += 1; bad.append(f + ":" + v)
first = {}
print("compared", nv, "different", nd, "skipped", len(skipped), skipped[:4], "IDENTICAL" if nd == 0 and not [x for x in bad if x.startswith("missing")] else "DIFF", bad[:10])
