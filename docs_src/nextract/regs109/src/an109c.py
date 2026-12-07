#!/usr/bin/env python3
"""S109 rescore fix: organic L1-L3 = restart layer indices 1-3 (index 0 has orgn 0; an109b used 0-2). OM = C/0.5 for ug/g."""
import json, numpy as np, netCDF4 as nc
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"; o = {}
for a in ("G100", "G12", "G20", "R100", "REF100"):
    d = nc.Dataset(D + "N2_T_R109_X_" + a + "/output/restart-eq.nc"); g = lambda v: np.array(d[v][0, 0, 1:4], float)
    c = g("rawc") + g("soma") + g("sompr") + g("somcr"); n = g("orgn"); av = g("avln")
    o[a] = [round(c.sum(), 1), round(c.sum() / n.sum(), 2), round(av.sum(), 4), round(av.sum() / (c.sum() / 0.5) * 1e6, 1)]
json.dump(o, open("/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs109/an109c.json", "w")); print(json.dumps(o))
