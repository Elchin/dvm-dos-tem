#!/usr/bin/env python3
"""Section 74 M1RES (0 core-h, read-only): (1) layer-count switches over eq and sp per arm (a split or merge of a soil layer = nl change), (2) double-precision N budget restart-pr -> restart-eq and restart-eq -> restart-sp per pool, vs float32 yearly NINPUT-NLOST, (3) restart-eq/pr N stores by pool."""
import netCDF4 as nc, numpy as np, os, json
T = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
POOLS = ("orgn", "avln", "strn", "labn", "deadn", "wdebrisn")
def store(f):
    r = nc.Dataset(f); s = {}
    for v in POOLS:
        a = np.ma.filled(r[v][:].astype(float), np.nan); a[(a < -1e30) | (a > 1e30)] = np.nan; s[v] = float(np.nansum(a))
    return s
def Y(site, v, st):
    d = nc.Dataset(T + f"N2_T_{site}/output/{v}_yearly_{st}.nc"); a = np.ma.filled(d[v][:], np.nan).astype(float); a[a < -1e30] = np.nan; return np.nansum(a.reshape(a.shape[0], -1), axis=1)
def nlay(site, st):
    d = nc.Dataset(T + f"N2_T_{site}/output/ORGN_yearly_{st}.nc"); a = np.ma.filled(d["ORGN"][:], np.nan).astype(float)[..., 0, 0]; a[a < -1e30] = np.nan; return (np.nan_to_num(a) > 0.01).sum(1)
ARMS = {"F1": ("RBLD_F1", "RBLD_S1"), "INITA": ("INITA_P1", "INITA_P1S"), "INITM": ("INITM_P1", "INITM_P1S"), "INIT_P1": ("INIT_P1", "INIT_P1S"), "B6": ("GRID_B6", "GRID_B6S")}
R = {}
for k, (eq, sp) in ARMS.items():
    r = {}
    for st, site in (("eq", eq), ("sp", sp)):
        try: n = nlay(site, st)
        except Exception as e: continue
        ch = np.flatnonzero(np.diff(n) != 0) + 1
        r[f"switches_{st}"] = dict(n_changes=int(len(ch)), years=[int(c) for c in ch[:40]], nl_min=int(n.min()), nl_max=int(n.max()), nl_first=int(n[0]), nl_last=int(n[-1]))
    try:
        pr = store(T + f"N2_T_{eq}/output/restart-pr.nc"); e = store(T + f"N2_T_{eq}/output/restart-eq.nc")
        fl = float((Y(eq, "NINPUT", "eq") - Y(eq, "NLOST", "eq")).sum())
        dn = {v: e[v] - pr[v] for v in POOLS}; r["eq_budget"] = dict(dN=sum(dn.values()), flux=fl, resid=sum(dn.values()) - fl, dpool=dn)
    except Exception as ex: r["eq_err"] = str(ex)
    try:
        sps = store(T + f"N2_T_{sp}/output/restart-sp.nc"); e = store(T + f"N2_T_{eq}/output/restart-eq.nc")
        fl = float((Y(sp, "NINPUT", "sp") - Y(sp, "NLOST", "sp")).sum())
        dn = {v: sps[v] - e[v] for v in POOLS}; r["sp_budget"] = dict(dN=sum(dn.values()), flux=fl, resid=sum(dn.values()) - fl, dpool=dn)
    except Exception as ex: r["sp_err"] = str(ex)
    R[k] = r
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/m1res74.json"), "w"), indent=1)
for k, r in R.items():
    print("==", k)
    for st in ("eq", "sp"):
        if f"switches_{st}" in r: s = r[f"switches_{st}"]; print("  switches", st, s["n_changes"], "nl", s["nl_first"], "->", s["nl_last"], "min/max", s["nl_min"], s["nl_max"], "years", s["years"][:12])
        if f"{st}_budget" in r: b = r[f"{st}_budget"]; print("  budget %s: dN %.6f flux %.6f resid %.2e  pools %s" % (st, b["dN"], b["flux"], b["resid"], {a: round(c, 5) for a, c in b["dpool"].items()}))
