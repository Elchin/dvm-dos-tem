#!/usr/bin/env python3
"""Section 74 WARMTR (0 core-h, read-only): sp200 yearly (years 150-199 means) EET, PET, LAI, VEGC, GPP, NPP, SHLWC, DEEPC and PFT LAI for F1, INIT_P1, INITA, INITM, B6 (dose-response with initsoln)."""
import numpy as np, os, json
from netCDF4 import Dataset
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
ARMS = {"F1": "RBLD_S1", "B6": "GRID_B6S", "INIT_P1": "INIT_P1S", "INITA": "INITA_P1S", "INITM": "INITM_P1S"}
def g(site, v):
    f = S + f"N2_T_{site}/output/{v}_yearly_sp.nc"
    if not os.path.exists(f): return None
    a = np.array(Dataset(f).variables[v][:], dtype=float); a = a[..., 0, 0]; a[a < -1e30] = np.nan; return a
R = {}
for k, s in ARMS.items():
    r = {}
    for v in ("EET", "PET", "LAI", "VEGC", "GPP", "NPP", "SHLWC", "DEEPC", "RG", "RM"):
        a = g(s, v)
        if a is None: continue
        m = np.nanmean(a[150:200], axis=0)
        r[v] = float(np.nansum(m)) if v in ("VEGC", "GPP", "NPP", "RG", "RM") else (m.tolist() if m.ndim else float(m))
        if v == "LAI": r["LAI_tot"] = float(np.nansum(m)); r["LAI_pft"] = m.tolist() if m.ndim else None
    R[k] = r
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/wt74b.json"), "w"), indent=1)
for k, r in R.items(): print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in r.items() if a != "LAI_pft" and a != "LAI"}, "LAIpft", np.round(r.get("LAI_pft") or [], 2))
