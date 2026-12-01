#!/usr/bin/env python3
"""Section 74 WARMTR (0 core-h, read-only): per-layer structure and thermal state of the end-of-eq restarts (and restart-pr) of F1, INITA, INITM, B6, INIT_P1, plus snow, canopy and vegetation state."""
import numpy as np, json, os, sys
from netCDF4 import Dataset
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
ARMS = {"F1": "RBLD_F1", "INITA": "INITA_P1", "INITM": "INITM_P1", "B6": "GRID_B6", "INIT_P1": "INIT_P1"}
def ld(site, f="restart-eq.nc"):
    d = Dataset(S + f"N2_T_{site}/output/{f}"); g = lambda v: np.array(d.variables[v][:], dtype=float)[0, 0] if d.variables[v].ndim >= 2 else None
    o = {}
    for v in d.variables:
        a = np.array(d.variables[v][:], dtype=float); a = np.atleast_1d(a[0, 0]).astype(float); a[a < -1e30] = np.nan; o[v] = a if a.size > 1 else float(a[0])
    return o
out = {}
for k, s in ARMS.items():
    for f in ("restart-eq.nc", "restart-pr.nc"):
        if not os.path.exists(S + f"N2_T_{s}/output/{f}"): continue
        o = ld(s, f); n = int(np.ravel(o["numsl"])[0]); ns = int(np.ravel(o["numsnwl"])[0])
        dz, ts, ty, liq, ice, ff = (o[v][:n] for v in ("DZsoil", "TSsoil", "TYPEsoil", "LIQsoil", "ICEsoil", "FROZENFRACsoil"))
        z = np.concatenate([[0], np.cumsum(dz)]); mid = (z[:-1] + z[1:]) / 2
        # layer indices: 0 moss
        r = dict(n=n, ns=ns, dz=dz.tolist(), type=ty.tolist(), ts=ts.tolist(), mid=mid.tolist(), liq=liq.tolist(), ice=ice.tolist(), ff=ff.tolist(),
                 snow_dz=float(np.nansum(o["DZsnow"][:ns])) if ns else 0.0, snow_ts=o["TSsnow"][:ns].tolist() if ns else [], snow_rho=o["RHOsnow"][:ns].tolist() if ns else [],
                 vegsnow=o["vegsnow"].tolist(), vegwater=o["vegwater"].tolist(), lai=o["lai"].tolist(), vegcov=o["vegcov"].tolist(), monthsfrozen=float(np.ravel(o["monthsfrozen"])[0]), watertab=float(np.ravel(o["watertab"])[0]),
                 frontZ=o["frontZ"].tolist(), frontFT=o["frontFT"].tolist(), vegc=np.nansum(o["vegc"], axis=0).tolist() if o["vegc"].ndim == 2 else None)
        out[f"{k}:{f[8:10]}"] = r
json.dump(out, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/wt74a.json"), "w"), indent=1)
np.set_printoptions(linewidth=250, precision=3, suppress=True)
for k, r in out.items():
    print("==", k, "numsl", r["n"], "numsnwl", r["ns"], "snow_dz %.3f" % r["snow_dz"], "snow ts", np.round(r["snow_ts"], 2), "rho", np.round(r["snow_rho"], 0), "monthsfrozen", r["monthsfrozen"], "watertab %.3f" % r["watertab"])
    print("  lai", np.round(r["lai"], 3), "vegsnow", np.round(r["vegsnow"], 4), "vegwater", np.round(r["vegwater"], 4))
    print("  frontZ", np.round(r["frontZ"], 3), "frontFT", r["frontFT"])
    print("  dz  ", np.round(r["dz"], 3)); print("  type", [int(x) for x in r["type"]]); print("  mid ", np.round(r["mid"], 2)); print("  ts  ", np.round(r["ts"], 2)); print("  ff  ", np.round(r["ff"], 2)); print("  liq ", np.round(r["liq"], 1)); print("  ice ", np.round(r["ice"], 1))
