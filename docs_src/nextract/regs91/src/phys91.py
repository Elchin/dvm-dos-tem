#!/usr/bin/env python3
"""§91 gate 4 check (read-only): does the physics (water/energy daily, ALD) differ from the off arm BEFORE or AFTER the vegetation/N state does?
First differing day of water_daily.csv / energy_daily.csv vs the first differing month of VEGC / NPP (monthly nc) and year of AVLN. usage: phys91.py OUT.json REF TAG..."""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; out, ref, tags = sys.argv[1], sys.argv[2], sys.argv[3:]
def firstline(a, b):
    with open(a) as fa, open(b) as fb:
        fa.readline(); fb.readline()
        for i, (x, y) in enumerate(zip(fa, fb)):
            if x != y: return i, x.split(",")[:3]
    return None, None
def firstmon(site0, site1, v, f="monthly"):
    a = np.asarray(nc.Dataset(S / site0 / f"output/{v}_{f}_eq.nc")[v][:], dtype=float); b = np.asarray(nc.Dataset(S / site1 / f"output/{v}_{f}_eq.nc")[v][:], dtype=float)
    a = a.reshape(a.shape[0], -1); b = b.reshape(b.shape[0], -1); d = np.where(np.any(np.nan_to_num(a) != np.nan_to_num(b), axis=1))[0]; return int(d[0]) if len(d) else None
R = {}
for t in tags:
    s0, s1 = f"N2_T_R91_P_{ref}", f"N2_T_R91_P_{t}"; r = {}
    for f in ("water_daily.csv", "energy_daily.csv"):
        i, k = firstline(S / s0 / "output" / f, S / s1 / "output" / f); r[f] = {"first_diff_row": i, "key": k}
    r["VEGC_first_month"] = firstmon(s0, s1, "VEGC"); r["NPP_first_month"] = firstmon(s0, s1, "NPP"); r["AVLN_first_year"] = firstmon(s0, s1, "AVLN", "yearly"); r["LAI_first_year"] = firstmon(s0, s1, "LAI", "yearly"); r["ALD_first_year"] = firstmon(s0, s1, "ALD", "yearly")
    R[t] = r; print(t, json.dumps(r))
json.dump(R, open(out, "w"), indent=1)
