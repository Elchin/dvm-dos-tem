#!/usr/bin/env python3
"""Section 67 (2b): layer-structure events of the eq builds (number of layers carrying ORGN, from the yearly per-layer ORGN output), the deep-storage AVLN pool and the (DEEPC, SHLWC) state at the events. Read-only."""
import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(arm, v):
    d = Dataset(T + f"sites2/N2_T_GRID_{arm}/output/{v}_yearly_eq.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
out = {}
for arm in ["B1", "B2", "B4", "B5", "B6", "B7", "B8"]:
    A = g(arm, "AVLN"); O = g(arm, "ORGN"); Rw = g(arm, "SOMRAWC"); DC = g(arm, "DEEPC"); SC = g(arm, "SHLWC"); NM = g(arm, "NETNMIN")
    nl = (O > 0.01).sum(1); nr = (Rw > 0.01).sum(1); k9 = A[:, 9]; tot = np.nansum(A, 1); top = np.nansum(A[:, :5], 1)
    # deep storage pool = AVLN in layers deeper than the deepest RAWC-bearing layer
    deep = np.array([np.nansum(A[y, nr[y] + 1:]) for y in range(1000)])
    ev = [int(y) for y in range(1, 1000) if nl[y] != nl[y - 1]]
    print(f"\n== {arm}: layers with ORGN: start {nl[0]}, events (year: n_before->n_after):", [(y, int(nl[y-1]), int(nl[y])) for y in ev][:40])
    print(f"   AVLN total y100/300/500/700/900: {[round(float(tot[y]),2) for y in (100,300,500,700,900)]} ; deep storage (below deepest RAWC layer): {[round(float(deep[y]),2) for y in (100,300,500,700,900)]} ; top-5-layer AVLN {[round(float(top[y]),3) for y in (100,300,500,700,900)]}")
    out[arm] = dict(nl=nl.tolist(), nr=nr.tolist(), deep=deep.tolist(), tot=tot.tolist(), top=top.tolist(), DEEPC=DC.tolist(), SHLWC=SC.tolist(), events=ev)
json.dump(out, open(T + "dataN2/an67c.json", "w"))
