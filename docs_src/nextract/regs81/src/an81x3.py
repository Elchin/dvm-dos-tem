#!/usr/bin/env python3
"""§81 item 1 scoring (read-only): union-build tr run from a copy of X3's end-of-sp restart vs X3's own stage2a output, window 1940-1970 (tr years 39..69, 1901 = 0; X3 baseline_start/end).
T5 JJA = mean of Jun-Aug TLAYER interpolated to 0.05 m at the layer mid depths (December LAYERDZ of the year). Tolerances as the §78 R6 gate: T5 pass <= 0.1 K, REVIEW 0.1-0.5, fail > 0.5; ALD pass <= 2 cm, REVIEW 2-5, fail > 5. usage: an81x3.py OUT.json"""
import sys, json, numpy as np, netCDF4
from pathlib import Path
H = Path.home(); XO = H / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage2a_hist"; UO = H / "tem-dev/hg_t2/sites2/N2_T_R81_X3/output"
def rd(d, v, kind):
    f = d / f"{v}_{kind}_tr.nc"
    if not f.exists(): return None
    x = netCDF4.Dataset(f); x.set_auto_mask(False); a = np.array(x.variables[v][:], dtype=float); a[(a < -1e30) | (a > 1e30) | (a <= -9990)] = np.nan
    return a[..., 0, 0] if a.ndim >= 3 else a
def score(d, nyr, w0=39, w1=70):
    ald = rd(d, "ALD", "yearly").reshape(-1)[:nyr]; Tl = rd(d, "TLAYER", "monthly")[:nyr * 12]; dz = rd(d, "LAYERDZ", "yearly")
    if dz is None: dzm = rd(d, "LAYERDZ", "monthly"); dz = dzm.reshape(-1, 12, dzm.shape[1])[:, 11, :]
    dz = dz[:nyr]; T5 = []
    for y in range(w0, w1):
        z = np.nan_to_num(dz[y], nan=0.0); top = np.concatenate([[0], np.cumsum(z)[:-1]]); mid = top + z / 2; ok = z > 0
        T5.append(np.mean([np.interp(0.05, mid[ok], Tl[y * 12 + m][ok]) for m in (5, 6, 7)]))
    r = dict(ALD_win=float(np.nanmean(ald[w0:w1])), T5_JJA_win=float(np.mean(T5)), ALD_series_win=[round(float(x), 3) for x in ald[w0:w1]], T5_JJA_series_win=[round(float(x), 2) for x in T5])
    for v, k in (("GPP", "monthly"), ("NPP", "monthly"), ("RHSOM", "monthly"), ("NETNMIN", "monthly")):
        a = rd(d, v, k)
        if a is not None: a = np.nan_to_num(a)[:nyr * 12].reshape(nyr, 12, -1).sum((1, 2)); r[v + "_win"] = float(a[w0:w1].mean())
    return r
X = score(XO, 70); U = score(UO, 70); m = json.load(open(H / "cal-cmt06/j4/runs/R0_X3_fl03/metrics.json"))
chk = {"X3_metrics_ALD_win": m["win"]["ALD"], "X3_metrics_T5_JJA_win": 4.35, "X3_metrics_GPP_win": m["win"]["GPP"], "X3_metrics_NPP_win": m["win"]["NPP"], "X3_metrics_RHSOM_win": m["win"]["RHSOM"], "X3_metrics_NETNMIN_win": m["win"]["NETNMIN"]}
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
dA = (U["ALD_win"] - X["ALD_win"]) * 100; dT = U["T5_JJA_win"] - X["T5_JJA_win"]
R = dict(window="tr years 39..69 (1940-1970)", X3_own_output_recomputed=X, union_from_X3_sp_restart=U, X3_reported=chk, dALD_cm_union_minus_X3=dA, dT5_JJA_K_union_minus_X3=dT, ALD_verdict=band(dA, 2, 5), T5_verdict=band(dT, 0.1, 0.5))
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in ("ALD_win", "T5_JJA_win", "GPP_win", "NPP_win", "RHSOM_win", "NETNMIN_win"): print(k, "X3(recomputed) %.4f | union %.4f | X3 reported %s" % (X[k], U[k], chk.get("X3_metrics_" + k)))
print("dALD %.1f cm (%s), dT5 %.2f K (%s)" % (dA, R["ALD_verdict"], dT, R["T5_verdict"])); print("X3 ALD win series", X["ALD_series_win"]); print("union ALD win series", U["ALD_series_win"])
