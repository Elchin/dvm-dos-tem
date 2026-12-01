#!/usr/bin/env python3
"""§81 item 1 scoring v2 (v1 used the wrong window, see notes): X3's metrics 'win' = tr years 0..9 (1901-1910; verified: mean of ALD_by_year[0:10] = 0.559817586 = metrics.win.ALD) and 'late' = years 105..114. The union run covers tr years 0..69, so 'win' is
covered; 'late' is not run. Also a byte comparison of every common output file over the 70 common tr years. T5 JJA = Jun-Aug TLAYER interpolated to 0.05 m at layer mid depths (December LAYERDZ). Gate bands as §78 R6. usage: an81x3b.py OUT.json"""
import sys, json, numpy as np, netCDF4
from pathlib import Path
H = Path.home(); XO = H / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage2a_hist"; UO = H / "tem-dev/hg_t2/sites2/N2_T_R81_X3/output"; NY = 70
def arr(f, v):
    x = netCDF4.Dataset(f); x.set_auto_mask(False); a = np.array(x.variables[v][:], dtype=float); return a
def rd(d, v, kind):
    f = d / f"{v}_{kind}_tr.nc"
    if not f.exists(): return None
    a = arr(f, v); a[(a < -1e30) | (a > 1e30) | (a <= -9990)] = np.nan
    return a[..., 0, 0] if a.ndim >= 3 else a
def annual(d, v):
    a = rd(d, v, "yearly")
    if a is not None: return np.nansum(a.reshape(a.shape[0], -1), axis=1)[:NY]
    a = rd(d, v, "monthly"); return np.nan_to_num(a)[:NY * 12].reshape(NY, 12, -1).sum((1, 2))
def score(d, w0=0, w1=10):
    ald = rd(d, "ALD", "yearly").reshape(-1)[:NY]; Tl = rd(d, "TLAYER", "monthly")[:NY * 12]; dz = rd(d, "LAYERDZ", "yearly")
    if dz is None: dzm = rd(d, "LAYERDZ", "monthly"); dz = dzm.reshape(-1, 12, dzm.shape[1])[:, 11, :]
    dz = dz[:NY]; T5 = []
    for y in range(w0, w1):
        z = np.nan_to_num(dz[y], nan=0.0); top = np.concatenate([[0], np.cumsum(z)[:-1]]); mid = top + z / 2; ok = z > 0
        T5.append(np.mean([np.interp(0.05, mid[ok], Tl[y * 12 + m][ok]) for m in (5, 6, 7)]))
    r = dict(ALD_win=float(np.nanmean(ald[w0:w1])), T5_JJA_win=float(np.mean(T5)), ALD_series_win=[round(float(x), 3) for x in ald[w0:w1]])
    for v in ("GPP", "NPP", "RHSOM", "NETNMIN"): r[v + "_win"] = float(annual(d, v)[w0:w1].mean())
    return r
def common_identity():
    out = {"identical": [], "differing": [], "skipped_not_common": []}
    for f in sorted(p.name for p in UO.glob("*_tr.nc")):
        if not (XO / f).exists(): out["skipped_not_common"].append(f); continue
        v = f.split("_")[0]
        try: a, b = arr(UO / f, v), arr(XO / f, v)
        except Exception as e: out["skipped_not_common"].append(f + ":" + str(e)[:30]); continue
        n = min(a.shape[0], b.shape[0]); k = NY * 12 if "_monthly_" in f else (NY if "_yearly_" in f else None)
        if k is None or a.shape[1:] != b.shape[1:]: out["skipped_not_common"].append(f); continue
        (out["identical"] if a[:k].tobytes() == b[:k].tobytes() else out["differing"]).append(f)
    return out
X = score(XO); U = score(UO); m = json.load(open(H / "cal-cmt06/j4/runs/R0_X3_fl03/metrics.json")); w = m["win"]
rep = {"ALD": w["ALD"], "T5_JJA": 4.35, "GPP": w["GPP"], "NPP": w["NPP"], "RHSOM": w["RHSOM"], "NETNMIN": w["NETNMIN"]}
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
dA = (U["ALD_win"] - X["ALD_win"]) * 100; dT = U["T5_JJA_win"] - X["T5_JJA_win"]; ci = common_identity()
R = dict(window="tr years 0..9 (1901-1910) = X3 metrics 'win'", X3_own_output_recomputed=X, union_from_X3_sp_restart=U, X3_reported=rep, dALD_cm_union_minus_X3=dA, dT5_JJA_K_union_minus_X3=dT, ALD_verdict=band(dA, 2, 5), T5_verdict=band(dT, 0.1, 0.5),
         dALD_cm_vs_reported=(U["ALD_win"] - rep["ALD"]) * 100, dT5_K_vs_reported=U["T5_JJA_win"] - rep["T5_JJA"], common_file_identity_70yr=ci)
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in ("ALD", "T5_JJA", "GPP", "NPP", "RHSOM", "NETNMIN"): print(k, "X3 recomputed %.4f | union %.4f | X3 reported %.4f" % (X[k + "_win"], U[k + "_win"], rep[k]))
print("dALD %.2f cm (%s), dT5 %.3f K (%s); vs reported: %.2f cm, %.3f K" % (dA, R["ALD_verdict"], dT, R["T5_verdict"], R["dALD_cm_vs_reported"], R["dT5_K_vs_reported"]))
print("identical files", len(ci["identical"]), "differing", ci["differing"], "not common", len(ci["skipped_not_common"]))
