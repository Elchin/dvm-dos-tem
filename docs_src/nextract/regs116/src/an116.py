#!/usr/bin/env python3
# §116: an113 v2 + env CKSITE (control/start site for N drift), CMT (calparbgc block), LAYERS "O0,O1,M0,M1" (default Toolik CMT06 1,4,4,7).
"""S113 scoring (v2: chained series for window stats, env REFSITE, per-layer fits) of the litter C:N lever (CMT06 sedge/grass cnevenbr on param copies). usage: an113.py OUT.json Y0 Y1 TAG=SITE[+EXTSITE] ...
Window = arm years Y0+1..Y1 (REF = N2_T_R111_X_REF200, same years). '+EXTSITE' concatenates a restart-chained extension (trajectory only; end state = EXTSITE).
L1-L3 = layer idx 1-3 (yearly SOM C pools / ORGN; restart for end state), as an112. Attractor fit: x(t) = A - (A - x0) exp(-t/tau) on t >= 10 (grid on A, log-linear for tau).
Litter: per PFT/part monthly C = cfall*vegc, N = min(nfall*strn, C/(vegc/strn)) from the end-state restart and the arm's own param copy; per-layer litter C:N = 12-month mean of prvltrfcnA.
N drift = (N_end - N_CK - re-init external N) / N_CK per 100 yr."""
import sys, re, json, numpy as np, netCDF4 as nc, os
O0, O1, M0, M1 = (int(v) for v in os.environ.get("LAYERS", "1,4,4,7").split(","))   # §116: organic idx O0..O1-1, mineral M0..M1-1
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
def rs(s):
    d = nc.Dataset(D + s + "/output/restart-eq.nc"); g = lambda v: m(d[v][0, 0, ...])
    c = g("rawc") + g("soma") + g("sompr") + g("somcr"); n = g("orgn")
    N = n.sum() + g("avln").sum() + float(g("wdebrisn")) + g("strn").sum() + g("labn").sum() + g("deadn").sum()
    return dict(c=c, n=n, av=g("avln"), N=N, vegc=g("vegc"), strn=g("strn"), c2n=g("vegC2N"), lcn=g("prvltrfcnA"))
def ser(s, v, mon=False):
    a = m(nc.Dataset(D + s + "/output/%s_%s_eq.nc" % (v, "monthly" if mon else "yearly"))[v][:]); a = a[..., 0, 0] if a.shape[-2:] == (10, 10) else a
    a = a.reshape(a.shape[0], -1).sum(1); return a.reshape(-1, 12).sum(1) if mon else a
def traj(s):
    C = sum(m(nc.Dataset(D + s + "/output/%s_yearly_eq.nc" % v)[v][:])[:, O0:O1, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    N = m(nc.Dataset(D + s + "/output/ORGN_yearly_eq.nc")["ORGN"][:])[:, O0:O1, 0, 0]
    return C.sum(1) / N.sum(1), C / N
def calpar(s):
    L = open(D + s + "/params/cmt_calparbgc.txt").read().splitlines(); cur = None; P = {}
    for l in L:
        mm = re.match(r"//\s*CMT(\d+)", l)
        if mm: cur = int(mm.group(1)); continue
        if cur == int(__import__("os").environ.get("CMT", "6")):
            k = re.search(r"//(cfall|nfall)\((\d)\)", l)
            if k: P[(k.group(1), int(k.group(2)))] = np.array(l.split("//")[0].split(), float)
    return P
def litter(s, r):
    P = calpar(s); out = {}; Ct = Nt = 0.0; PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; part = ["leaf", "stem", "root"]
    for j in range(3):
        for p in range(7):
            vc, sn = r["vegc"][j, p], r["strn"][j, p]
            if vc <= 0 or sn <= 0: continue
            lc = P[("cfall", j)][p] * vc; ln = min(P[("nfall", j)][p] * sn, lc / (vc / sn)) if lc > 0 else 0.0
            if lc > 0: out["%s_%s" % (PFT[p], part[j])] = dict(C_yr=12 * lc, CN=lc / ln if ln > 0 else None, tissueCN=vc / sn, resorb=1 - (ln / (lc / (vc / sn)))); Ct += lc; Nt += ln
    for k in out: out[k]["Cshare"] = out[k]["C_yr"] / (12 * Ct)
    lcn = np.where(r["lcn"] > 0, r["lcn"], np.nan)
    return dict(parts=out, bulkCN=Ct / Nt, C_yr=12 * Ct, N_yr=12 * Nt, layerCN_12mo=[None if np.isnan(x) else float(x) for x in np.nanmean(lcn, 0)[:7]])
def fit(x, t0=10):
    t = np.arange(1, len(x) + 1, dtype=float); sel = t >= t0; tt, xx = t[sel], x[sel]; best = None; up = xx[-1] >= xx[0]
    grid = np.arange(xx.max() + 0.2, 400.0, 0.1) if up else np.arange(xx.min() - 0.2, 1.0, -0.1)
    for A in grid:
        y = np.log(np.abs(A - xx)); b, a0 = np.polyfit(tt, y, 1)
        if b >= 0: continue
        pred = A - (1 if up else -1) * np.exp(a0 + b * tt); sse = float(((pred - xx) ** 2).sum())
        if best is None or sse < best[0]: best = (sse, A, -1 / b, A - (1 if up else -1) * np.exp(a0))
    if best is None: return dict(A=float("nan"), tau=float("nan"), x0=float(xx[0]), rising=bool(up), rmse=float("nan"), exit79_yr=None, slope_last50_per100=float(np.polyfit(t[-50:], x[-50:], 1)[0] * 100))   # §116 guard
    sse, A, tau, x0 = best; ex = None if (A <= 79 or not up) else float(tau * np.log((A - x0) / (A - 79)))
    return dict(A=float(A), tau=float(tau), x0=float(x0), rising=bool(up), rmse=(sse / sel.sum()) ** .5, exit79_yr=ex, slope_last50_per100=float(np.polyfit(t[-50:], x[-50:], 1)[0] * 100))
out, Y0, Y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
arms = dict(a.split("=") for a in sys.argv[4:]); REFS = __import__("os").environ.get("REFSITE", "N2_T_R111_X_REF200"); arms = {"REF": REFS, **arms}
ck = rs(__import__("os").environ.get("CKSITE", "N2_T_R89_C_K")); N0 = ck["N"]; o = {"CK": dict(cn13=float(ck["c"][1:4].sum() / ck["n"][1:4].sum()), N=N0)}
for k, ss in arms.items():
    sites = ss.split("+"); end = sites[-1]; r = rs(end)
    x = np.concatenate([traj(s)[0] for s in sites]); xl = np.concatenate([traj(s)[1] for s in sites])
    sc = lambda v, mon=False: np.concatenate([ser(q, v, mon) for q in sites]); c, n, av = r["c"], r["n"], r["av"]
    log = "".join(open(D + s + "/run.log").read() for s in sites); ad = re.findall(r"ORGREINIT external N added g/m2 ([\d.]+)", log); add = float(ad[0]) if ad else 0.0
    yrs = len(x)
    a = dict(sites=sites, years=yrs, cn_end=list(np.round(c[O0:M1] / np.where(n[O0:M1] > 0, n[O0:M1], np.nan), 1)), cn13_end=float(c[O0:O1].sum() / n[O0:O1].sum()), soc13=float(c[O0:O1].sum()), soc46=float(c[M0:M1].sum()),
             ugg=float(av[O0:O1].sum() / (c[O0:O1].sum() / 0.5) * 1e6), N=float(r["N"]), reinit_N=add, Ndrift_pct_per100=float((r["N"] - N0 - add) / N0 * 100 / (yrs / 100)),
             npp=float(sc("NPP", True)[Y0:Y1].mean()), gpp=float(sc("GPP", True)[Y0:Y1].mean()), rh=float(sc("RHSOM", True)[Y0:Y1].mean()), ald=float(sc("ALD")[Y1 - 10:Y1].mean()),
             U=float(sum(sc(f)[Y0:Y1].mean() for f in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"))), Uorg=float(sc("NUPTAKEORG")[Y0:Y1].mean()),
             sn_lines=len(re.findall(r"(?im)^.*(\bSN\b|give.?up).*$", log)), traj_bulk={str(y): round(float(x[y - 1]), 2) for y in (1, 10, 25, 50, 100, 150, 200, 250, 300) if y <= yrs},
             traj_layers_end=list(np.round(xl[-1], 1)), fit=fit(x) if k != "REF" else None, litter=litter(end, r), c2n_root_sedge=float(r["c2n"][2, 1]), fit_layers=[fit(xl[:, i], 10 if k != "REF" else 1) for i in range(O1 - O0)])
    if k == "REF": a["fit_ref"] = fit(x, 1)
    o[k] = a
R = o["REF"]
for k in arms:
    a = o[k]; a.update(soc13_vs_ref_pct=(a["soc13"] / R["soc13"] - 1) * 100, soc46_vs_ref_pct=(a["soc46"] / R["soc46"] - 1) * 100, npp_vs_ref_pct=(a["npp"] / R["npp"] - 1) * 100, gpp_vs_ref_pct=(a["gpp"] / R["gpp"] - 1) * 100,
                       rh_vs_ref_pct=(a["rh"] / R["rh"] - 1) * 100, U_vs_ref_pct=(a["U"] / R["U"] - 1) * 100)
json.dump(o, open(out, "w"), indent=0, default=float)
for k in arms:
    a = o[k]; f = a["fit"] or a.get("fit_ref"); L = a["litter"]
    print("%-6s y%d L1-3 end %s bulk %.1f traj %s | fit A %.1f tau %.0f exit79 %s slope %.2f/100y | litter bulk CN %.1f layers %s | NPP %+.1f%% GPP %+.1f%% Rh %+.1f%% U %+.1f%% Uorg %.3f ald %.3f | soc13 %+.1f%% soc46 %+.1f%% | drift %.2f%%/100y sn %d"
          % (k, a["years"], a["cn_end"][:3], a["cn13_end"], a["traj_bulk"], f["A"], f["tau"], None if f["exit79_yr"] is None else round(f["exit79_yr"]), f["slope_last50_per100"], L["bulkCN"], [None if v is None else round(v, 1) for v in L["layerCN_12mo"][:4]],
             a["npp_vs_ref_pct"], a["gpp_vs_ref_pct"], a["rh_vs_ref_pct"], a["U_vs_ref_pct"], a["Uorg"], a["ald"], a["soc13_vs_ref_pct"], a["soc46_vs_ref_pct"], a["Ndrift_pct_per100"], a["sn_lines"]))
