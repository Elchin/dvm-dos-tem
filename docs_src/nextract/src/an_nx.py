#!/usr/bin/env python3
"""NEXTRACT analysis (0 core-h): production 29f26b5d give-up frequency, safety-net share of plant N uptake and
the G1 / G2 counterfactual, from existing runs (regress/out/e0_neutral_base_prod/A, bin_base 29f26b5d) and the new
NX copies. Writes dataNX/an_nx.json."""
import json, re, glob, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home() / "tem-dev"; T = H / "hg_t2"
BASE = H / "regress/out/e0_neutral_base_prod/A"
CASES = ["TVC_Warming_nfeed", "TVC_NoWarming_nfeed", "HPC_Warming_nfeed", "HPC_NoWarming_nfeed",
         "TVC_Warming_nonfeed", "TVC_NoWarming_nonfeed", "HPC_Warming_nonfeed", "HPC_NoWarming_nonfeed"]
EV = re.compile(r"safety net: stage=(\S+) .*?year_index=(\d+) month=(\d+) t0=(\S+) C_delivered=(\S+) N_delivered=(\S+)\n\s+n_safetynet_conserve: root N extraction to debit=(\S+) debited=(\S+) carried_debt=(\S+)")
EV0 = re.compile(r"safety net: stage=(\S+) .*?year_index=(\d+) month=(\d+) t0=(\S+) C_delivered=(\S+) N_delivered=(\S+)")
def events(log):
    t = Path(log).read_text(errors="ignore")
    m = EV.findall(t)
    if m: return [dict(stage=a, y=int(b), m=int(c), t0=float(d), Cdel=float(e), Ndel=float(f), need=float(g), deb=float(h), debt=float(i)) for a, b, c, d, e, f, g, h, i in m]
    return [dict(stage=a, y=int(b), m=int(c), t0=float(d), Cdel=float(e), Ndel=float(f), need=np.nan, deb=np.nan, debt=0.) for a, b, c, d, e, f in EV0.findall(t)]
def summ(log):
    t = Path(log).read_text(errors="ignore")
    m = re.findall(r"retries=(\d+) retry_failures=(\d+) forced_months=(\d+)", t)
    return dict(zip(["retries", "retry_failures", "forced_months"], map(int, m[-1]))) if m else {}
def rd(o, v, kind):
    f = glob.glob(str(o / f"{v}_{kind}_*.nc"))
    if not f: return None
    x = nc.Dataset(f[0])[v][:]
    x = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(x, dtype=float)), np.nan); x[np.abs(x) > 1e5] = np.nan
    while x.ndim > 2 and x.shape[-1] == 1: x = x[..., 0]
    return x
def yearly(o, v):
    y = rd(o, v, "yearly")
    if y is not None:
        y = np.nansum(y, axis=tuple(range(1, y.ndim))) if y.ndim > 1 else y
        return y[np.isfinite(y)]
    m = rd(o, v, "monthly")
    if m is None: return None
    if m.ndim > 1: m = m.sum(axis=tuple(range(1, m.ndim)))
    return m.reshape(-1, 12).sum(1)
def stock_yearly(o, v):  # pools: Dec value if monthly
    y = rd(o, v, "yearly")
    if y is not None:
        y = np.nansum(y, axis=tuple(range(1, y.ndim))) if y.ndim > 1 else y
        return y[np.isfinite(y)]
    m = rd(o, v, "monthly")
    if m is None: return None
    if m.ndim > 1: m = m.sum(axis=tuple(range(1, m.ndim)))
    return m.reshape(-1, 12)[:, 11]
def thawed_months(o):
    tl = rd(o, "TLAYER", "monthly"); lt = rd(o, "LAYERTYPE", "monthly")
    if tl is None or lt is None: return None
    tl = tl.reshape(tl.shape[0], -1); lt = lt.reshape(lt.shape[0], -1)
    th = np.zeros(tl.shape[0], bool)
    for i in range(tl.shape[0]):
        k = np.where(lt[i] > 0)[0]
        if len(k): th[i] = tl[i, k[0]] > 0
    return th.reshape(-1, 12)
def stage_stats(d, nyr, label):
    o = d / "output"; log = d / "run.log"
    ev = events(log); r = dict(label=label, nyr=nyr, n_events=len(ev))
    r["events_per_yr"] = len(ev) / nyr
    r["skipped_month_frac_per_yr"] = sum(1 - e["t0"] for e in ev) / nyr
    r["debit_per_yr"] = float(np.nansum([e["deb"] for e in ev])) / nyr if ev else 0.0
    r["need_per_yr"] = float(np.nansum([e["need"] for e in ev])) / nyr if ev else 0.0
    r["carried_debt_max"] = max([e["debt"] for e in ev], default=0.0)
    r["months_hist"] = {str(k): sum(1 for e in ev if e["m"] == k) for k in range(12)}
    r.update(summ(log))
    up = None
    st, lb = yearly(o, "NUPTAKEST"), yearly(o, "NUPTAKELAB")
    if st is not None and lb is not None: up = st + lb
    if up is not None:
        r["uptake_per_yr"] = float(up.mean())
        r["safetynet_share_of_uptake"] = r["debit_per_yr"] / r["uptake_per_yr"] if r["uptake_per_yr"] > 0 else None
        # by year: share time series
        evy = np.zeros(len(up))
        for e in ev:
            if e["y"] < len(up) and not np.isnan(e["deb"]): evy[e["y"]] += e["deb"]
        r["share_by_year"] = (evy / np.where(up > 0, up, np.nan)).tolist()
    th = thawed_months(o)
    if th is not None:
        r["thawed_months_per_yr"] = float(th.sum(1).mean())
        r["skipped_frac_of_thawed_season"] = r["skipped_month_frac_per_yr"] / r["thawed_months_per_yr"] if r["thawed_months_per_yr"] else None
        r["events_in_thawed_months"] = sum(1 for e in ev if e["y"] < th.shape[0] and th[e["y"], e["m"]])
    for v in ["NPP", "GPP", "RHSOM", "NETNMIN", "NIMMOB", "NUPTAKEST", "NUPTAKELAB", "NLOST", "NINPUT"]:
        y = yearly(o, v)
        if y is not None: r[v] = float(y.mean()); r[v + "_last10"] = float(y[-10:].mean())
    for v in ["VEGNTOT", "ORGN", "AVLN", "VEGC", "SHLWC", "DEEPC", "MINEC", "SOC"]:
        y = stock_yearly(o, v)
        if y is not None: r[v] = float(y.mean()); r[v + "_end"] = float(y[-1]); r[v + "_start"] = float(y[0])
    # skipped-soil estimate: RH / NETNMIN that the (1 - t0) part of event months would have produced,
    # at the same-calendar-month mean rate of event-free years (monthly outputs only)
    rhm, nmm = rd(o, "RHSOM", "monthly"), rd(o, "NETNMIN", "monthly")
    if rhm is not None and ev:
        rhm = rhm.reshape(-1, 12); nmm = nmm.reshape(-1, 12) if nmm is not None else None
        evset = {(e["y"], e["m"]) for e in ev if e["y"] < rhm.shape[0]}
        def clim(a, mo):
            vals = [a[y, mo] for y in range(a.shape[0]) if (y, mo) not in evset]
            return float(np.mean(vals)) if vals else np.nan
        r["skipped_RH_per_yr_est"] = sum((1 - e["t0"]) * clim(rhm, e["m"]) for e in ev if e["y"] < rhm.shape[0]) / nyr
        if nmm is not None:
            r["skipped_NETNMIN_per_yr_est"] = sum((1 - e["t0"]) * clim(nmm, e["m"]) for e in ev if e["y"] < nmm.shape[0]) / nyr
        r["event_month_RH_vs_clim"] = float(np.mean([rhm[e["y"], e["m"]] / clim(rhm, e["m"]) for e in ev if e["y"] < rhm.shape[0] and clim(rhm, e["m"]) > 0]))
    gd = o / "integrator_giveup_diag.csv"
    if gd.exists():
        import csv
        rows = list(csv.DictReader(open(gd)))
        gv = [x for x in rows if x["giveup"] == "1" or x["retried"] == "1"]
        r["diag_rows"] = len(rows)
        r["diag_reason"] = {k: sum(1 for x in rows if x["reason"] == k) for k in set(x["reason"] for x in rows)}
        r["diag_pool"] = {k: sum(1 for x in rows if x["pool"] == k) for k in set(x["pool"] for x in rows)}
        r["diag_layer"] = {k: sum(1 for x in rows if x["layer"] == k) for k in set(x["layer"] for x in rows)}
        rat = [float(x["sum_rtnextract"]) / float(x["sum_avln_monthstart"]) for x in rows if float(x["sum_avln_monthstart"]) > 0]
        r["diag_extract_over_avln0_median"] = float(np.median(rat)) if rat else None
        r["diag_frac_extract_gt_avln0"] = float(np.mean([q > 1 for q in rat])) if rat else None
        r["diag_ratios"] = rat
    return r
def run_dir(rd_, label, kind="prod"):
    if kind == "prod":
        meta = json.loads((rd_ / "meta.json").read_text())
        out = dict(status=meta["status"], bin_md5=meta["bin_md5"])
        out["spin"] = stage_stats(rd_ / "spin000", 20, label + "/spin")
        out["main"] = stage_stats(rd_ / "main", 75, label + "/main")
        return out
    return dict(status="OK" if "EXIT=0" in (rd_ / "run.log").read_text() else "FAIL", sp=stage_stats(rd_, 200, label + "/sp"))
def ident(a, b):
    """bitwise compare all nc outputs (main + spin000) of two prod runs"""
    nd = 0; nv = 0
    for st in ("spin000", "main"):
        for f in sorted(glob.glob(str(a / st / "output/*_sc.nc"))):
            g = b / st / "output" / Path(f).name
            if not g.exists(): continue
            A, B = nc.Dataset(f), nc.Dataset(g)
            for v in A.variables:
                if v in ("time", "x", "y") or v not in B.variables: continue
                nv += 1
                x, y = np.asarray(A[v][:]), np.asarray(B[v][:])
                if x.shape != y.shape or not np.array_equal(x, y, equal_nan=True): nd += 1
    return dict(n_vars=nv, n_differ=nd)
R = {"base": {}, "D": {}, "G1": {}, "G2": {}, "tlk": {}, "ident_D_vs_base": {}}
for c in CASES:
    R["base"][c] = run_dir(BASE / c, "base/" + c)
for a in ("D", "G1", "G2"):
    for d in sorted((T / "out" / f"NX_{a}").glob("*")):
        if (d / "meta.json").exists():
            R[a][d.name] = run_dir(d, f"{a}/{d.name}")
for d in sorted((T / "out" / "NX_D").glob("*")):
    if (d / "meta.json").exists(): R["ident_D_vs_base"][d.name] = ident(BASE / d.name, d)
for a, d in [("P01", T / "sites2/NL_P01_S"), ("D", T / "sites2/NX_T_D"), ("G1", T / "sites2/NX_T_G1"), ("G2", T / "sites2/NX_T_G2")]:
    if (d / "run.log").exists(): R["tlk"][a] = run_dir(d, "tlk/" + a, "tlk")
Path(T / "dataNX").mkdir(exist_ok=True)
(T / "dataNX/an_nx.json").write_text(json.dumps(R, indent=1, default=float))
def p(r, k): v = r.get(k); return "-" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))
for grp in ("base", "D", "G1", "G2"):
    for c, x in R[grp].items():
        for st in ("spin", "main"):
            s = x[st]
            print(grp, c, st, *(f"{k}={p(s,k)}" for k in ["events_per_yr", "skipped_month_frac_per_yr", "thawed_months_per_yr", "skipped_frac_of_thawed_season", "debit_per_yr", "uptake_per_yr", "safetynet_share_of_uptake", "NPP", "GPP", "VEGNTOT", "ORGN", "AVLN", "RHSOM", "NETNMIN", "retries", "retry_failures", "diag_extract_over_avln0_median", "diag_frac_extract_gt_avln0", "skipped_RH_per_yr_est", "skipped_NETNMIN_per_yr_est"]))
for a, x in R["tlk"].items():
    s = x["sp"]; print("tlk", a, x["status"], *(f"{k}={p(s,k)}" for k in ["events_per_yr", "skipped_month_frac_per_yr", "debit_per_yr", "uptake_per_yr", "safetynet_share_of_uptake", "NPP", "GPP", "VEGNTOT", "ORGN", "AVLN", "RHSOM", "NETNMIN", "retries", "retry_failures", "diag_extract_over_avln0_median", "diag_frac_extract_gt_avln0", "diag_pool", "diag_layer"]))
print("ident", R["ident_D_vs_base"])
