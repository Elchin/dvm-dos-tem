#!/usr/bin/env python3
"""Section 75 M1RND analysis (read-only): observed double-precision N residual of the INITM eq budget (restart-pr -> restart-eq store change minus sum(NINPUT - NLOST), as m1res74.py)
against the float32 rounding accumulated by the diagnostic (TEM_ROUNDDIAG, dataN2/m1rnd_acc.txt). store change = flux - sum(err), so the observed residual should equal -sum(err)."""
import netCDF4 as nc, numpy as np, os, json, re
T = os.path.expanduser("~/tem-dev/hg_t2/"); S = T + "sites2/N2_T_M1RND_M1/output/"; POOLS = ("orgn", "avln", "strn", "labn", "deadn", "wdebrisn")
def store(f):
    r = nc.Dataset(f); r.set_auto_mask(False); s = {}
    for v in POOLS:
        a = np.array(r[v][:], dtype=float); a[(a < -1e30) | (a > 1e30)] = np.nan; s[v] = float(np.nansum(a))
    return s
def Y(v):
    d = nc.Dataset(S + f"{v}_yearly_eq.nc"); a = np.ma.filled(d[v][:], np.nan).astype(float); a[a < -1e30] = np.nan; return np.nansum(a.reshape(a.shape[0], -1), axis=1)
pr, eq = store(S + "restart-pr.nc"), store(S + "restart-eq.nc")
fl_in, fl_lo = float(Y("NINPUT").sum()), float(Y("NLOST").sum()); dn = {v: eq[v] - pr[v] for v in POOLS}
resid = sum(dn.values()) - (fl_in - fl_lo)
A = {}; Yc = []
for ln in open(T + "dataN2/m1rnd_acc.txt"):
    m = re.match(r"ROUNDDIAG months (\d+) skipped (\d+) total_err (\S+)", ln)
    if m: A.update(months=int(m[1]), skipped=int(m[2]), total_err=float(m[3]))
    m = re.match(r"ROUNDDIAG (start|end) (\w+) n (\d+) sum (\S+) abs (\S+) rms (\S+)", ln)
    if m: A[m[1] + "_" + m[2]] = dict(n=int(m[3]), sum=float(m[4]), abs=float(m[5]), rms=float(m[6]))
    m = re.match(r"ROUNDDIAG Y (\d+) (.*)", ln)
    if m: Yc.append([float(x) for x in m[2].split()])
Yc = np.array(Yc); tot_by_year = Yc.sum(1)
end_o = A["end_orgn"]; z_emp = -end_o["sum"] / (np.sqrt(end_o["n"]) * end_o["rms"])
out = dict(observed=dict(dN=sum(dn.values()), NINPUT=fl_in, NLOST=fl_lo, flux=fl_in - fl_lo, resid=resid, dpool=dn), accumulator=A,
           minus_sum_err=-A["total_err"], difference=resid + A["total_err"], explained_fraction=-A["total_err"] / resid,
           z_empirical_end_orgn=float(z_emp), cum_total_err_by_year={str(y): float(tot_by_year[y - 1]) for y in (1, 10, 50, 100, 200, 300, 500, 700, 900, 1000)},
           slope_last200=float((tot_by_year[-1] - tot_by_year[-201]) / 200), slope_first100=float(tot_by_year[99] / 100))
json.dump(out, open(T + "dataN2/m1rnd.json", "w"), indent=1)
print("observed resid (store change - flux) %.6e   -sum(err) %.6e   difference %.2e   explained %.4f" % (resid, -A["total_err"], resid + A["total_err"], -A["total_err"] / resid))
for k in ("start_orgn", "start_avln", "start_wdebrisn", "end_orgn", "end_avln", "end_wdebrisn"): print("  %-15s n %7d sum % .4e abs %.4e rms %.3e" % (k, A[k]["n"], A[k]["sum"], A[k]["abs"], A[k]["rms"]))
print("months", A["months"], "skipped", A["skipped"], "empirical z of END orgn sum vs sqrt(n)*rms: %.2f" % z_emp)
print("cum err by year", out["cum_total_err_by_year"]); print("slope g/yr: first100 %.2e last200 %.2e" % (out["slope_first100"], out["slope_last200"]))
print("dN %.6f NINPUT %.6f NLOST %.6f" % (sum(dn.values()), fl_in, fl_lo), {k: round(v, 5) for k, v in dn.items()})
