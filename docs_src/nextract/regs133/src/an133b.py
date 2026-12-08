# §133b: identity checks. (1) off identity: Z0 (n_avln_pool 0, n_sink_budget 0 written explicitly) vs C (keys absent), 300 yr, every output NetCDF variable, restart file arrays, CSV outputs.
# (2) 50+50: A50 (50 yr) then B50 (50 yr from A50's restart) vs P100 (100 yr in one go) and vs the first 100 yr of P: yearly and monthly outputs, and the final restart arrays (B50 vs P100).
import sys, json, numpy as np, netCDF4 as nc, hashlib
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def arrs(site, f): 
    d = nc.Dataset(S / site / "output" / f); o = {}
    for v in d.variables:
        a = d[v][:]; o[v] = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a)
    return o
def eq(a, b): return a.shape == b.shape and np.array_equal(np.nan_to_num(a, nan=-9.99e99), np.nan_to_num(b, nan=-9.99e99))
def maxdiff(a, b):
    try: return float(np.nanmax(np.abs(a.astype(float) - b.astype(float)))) if a.shape == b.shape else None
    except Exception: return None
def files(site): return sorted(p.name for p in (S / site / "output").iterdir() if p.suffix == ".nc")
out = {}
def cmp(a, b, label, n=None, tdims=None):
    res = {"identical": [], "different": {}, "skipped": [], "n_vars": 0}
    fa, fb = files(a), files(b)
    for f in fa:
        if f not in fb: res["skipped"].append(f + " (missing in " + b + ")"); continue
        if f == "run_status.nc": res["skipped"].append(f); continue
        A, B = arrs(a, f), arrs(b, f)
        for v in A:
            if v not in B: continue
            x, y = A[v], B[v]; res["n_vars"] += 1
            if n is not None and f.endswith("_yearly_eq.nc") and v not in ("time", "y", "x", "layer", "pft", "pftpart", "lat", "lon") and x.ndim >= 1 and x.shape[0] >= n and y.shape[0] >= n: x, y = x[:n], y[:n]
            elif n is not None and f.endswith("_monthly_eq.nc") and v not in ("time", "y", "x", "layer", "pft", "pftpart", "lat", "lon") and x.ndim >= 1 and x.shape[0] >= n * 12 and y.shape[0] >= n * 12: x, y = x[:n * 12], y[:n * 12]
            if eq(x, y): res["identical"].append(f + ":" + v)
            else: res["different"][f + ":" + v] = maxdiff(x, y)
    res["n_identical"] = len(res["identical"]); res["identical"] = res["identical"][:3] + ["..."]; out[label] = res
    return res
# (1) off identity
r1 = cmp("N2_T_R133_Z0", "N2_T_R133_C", "Z0_vs_C"); print("Z0 vs C:", r1["n_vars"], "vars,", r1["n_identical"], "identical, different:", len(r1["different"]), list(r1["different"].items())[:5], "skipped", r1["skipped"])
for f in ("bageq_layer.csv", "nleach_split.csv", "energy_daily.csv", "water_daily.csv", "moss_daily.csv"):
    p, q = S / "N2_T_R133_Z0/output" / f, S / "N2_T_R133_C/output" / f
    if p.exists() and q.exists(): out.setdefault("csv", {})["Z0_vs_C " + f] = hashlib.md5(p.read_bytes()).hexdigest() == hashlib.md5(q.read_bytes()).hexdigest()
# (2) 50+50: concatenate A50 and B50 along time and compare with P100 and with P (first 100)
def concat(site_a, site_b, f):
    A, B = arrs(site_a, f), arrs(site_b, f); o = {}
    for v in A:
        if v in B and A[v].ndim >= 1 and v not in ("time", "y", "x", "layer", "pft", "pftpart", "lat", "lon") and (f.endswith("_yearly_eq.nc") or f.endswith("_monthly_eq.nc")): o[v] = np.concatenate([A[v], B[v]], axis=0)
        elif v in B: o[v] = A[v]
    return o
for ref, label in (("N2_T_R133_P100", "AB_vs_P100"), ("N2_T_R133_P", "AB_vs_P_first100")):
    res = {"n_vars": 0, "n_identical": 0, "different": {}}
    for f in files("N2_T_R133_A50"):
        if f in ("run_status.nc",) or "restart" in f: continue
        if not (f.endswith("_yearly_eq.nc") or f.endswith("_monthly_eq.nc")): continue
        if f not in files(ref): continue
        X = concat("N2_T_R133_A50", "N2_T_R133_B50", f); Y = arrs(ref, f); mon = f.endswith("_monthly_eq.nc"); n = 1200 if mon else 100
        for v in X:
            if v in ("time", "y", "x", "layer", "pft", "pftpart", "lat", "lon") or v not in Y: continue
            x, y = X[v], Y[v]
            if x.ndim >= 1 and y.shape[0] >= n: y = y[:n]
            res["n_vars"] += 1
            if eq(x, y): res["n_identical"] += 1
            else: res["different"][f + ":" + v] = maxdiff(x, y)
    out[label] = res; print(label, res["n_vars"], "vars,", res["n_identical"], "identical, different:", len(res["different"]), list(res["different"].items())[:6])
# restart arrays: B50 restart vs P100 restart
a, b = arrs("N2_T_R133_B50", "restart-eq.nc"), arrs("N2_T_R133_P100", "restart-eq.nc"); d = {v: maxdiff(a[v], b[v]) for v in a if v in b and not eq(a[v], b[v])}
out["restart_B50_vs_P100"] = {"n_vars": len(a), "different": d}; print("restart B50 vs P100:", len(a), "vars; different:", d)
sc = {}
for suf in ("", ".nstarve_y0_x0.txt", ".orgreinit.txt", ".thermal.txt"):
    p, q = S / "N2_T_R133_B50/output" / ("restart-eq.nc" + suf), S / "N2_T_R133_P100/output" / ("restart-eq.nc" + suf)
    if suf and p.exists() and q.exists(): sc[suf] = p.read_text() == q.read_text()
out["restart_sidecars_equal"] = sc; print("sidecars equal", sc)
json.dump(out, open(sys.argv[1], "w"), default=float, indent=1)
