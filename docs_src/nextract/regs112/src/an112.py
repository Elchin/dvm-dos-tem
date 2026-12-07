#!/usr/bin/env python3
"""S112 scoring: RI300/REF300 = 100-yr extensions (R112) of R111 RI200/REF200 from their yr-200 restarts; window = extension y1-100 (= y201-300); drift vs the yr-200 restart (an110 adapted: REF200 binR110, window y101-200, RI trajectory 0/25/50/100 from S110 RI25/RI50/RI + RI200 end) vs REF100 (same setup, switch off, binR109). Organic L1-L3 = restart layer idx 1-3; L4-L6 = idx 4-6. Fill values masked (|x|>1e20 or x<-9000).
Grid cell [0,0]. Window y51-100 (ALD y91-100). OM = C/0.5 for ug/g. N stock = soil orgn+avln (all layers) + wdebrisn + veg strn/labn/deadn."""
import json, re, numpy as np, netCDF4 as nc
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
def rs(s):
    d = nc.Dataset(D + s + "/output/restart-eq.nc"); g = lambda v: m(d[v][0, 0, ...])
    c = g("rawc") + g("soma") + g("sompr") + g("somcr"); n = g("orgn")
    N = n.sum() + g("avln").sum() + float(g("wdebrisn")) + g("strn").sum() + g("labn").sum() + g("deadn").sum()
    return c, n, g("avln"), N
def ser(s, f, v, mon=False):
    a = m(nc.Dataset(D + s + "/output/%s_%s_eq.nc" % (f, "monthly" if mon else "yearly"))[v][:]); a = a[..., 0, 0] if a.shape[-2:] == (10, 10) else a
    a = a.reshape(a.shape[0], -1).sum(1); return a.reshape(-1, 12).sum(1) if mon else a
c0, n0, _, N0 = rs("N2_T_R89_C_K"); o = {"CK": dict(cn13=list(np.round(c0[1:4] / n0[1:4], 1)), N=N0)}
arms = {"REF300": "N2_T_R112_X_REF300", "RI300": "N2_T_R112_X_RI300"}
ST = {"REF300": rs("N2_T_R111_X_REF200")[3], "RI300": rs("N2_T_R111_X_RI200")[3]}
for k, s in arms.items():
    c, n, av, N = rs(s); r = dict(cn=list(np.round(c[1:7] / np.where(n[1:7] > 0, n[1:7], np.nan), 1)), cn13=float(c[1:4].sum() / n[1:4].sum()), soc13=float(c[1:4].sum()),
                                  soc46=float(c[4:7].sum()), ugg=float(av[1:4].sum() / (c[1:4].sum() / 0.5) * 1e6), N=float(N))
    if True:
        r.update(npp=float(ser(s, "NPP", "NPP", True)[0:100].mean()), rh=float(ser(s, "RHSOM", "RHSOM", True)[0:100].mean()), ald=float(ser(s, "ALD", "ALD")[90:100].mean()),
                 U=float(sum(ser(s, f, f)[0:100].mean() for f in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"))),
                 sn=len(re.findall(r"(?im)^.*(\bSN\b|give.?up).*$", open(D + s + "/run.log").read())))
    o[k] = r
R = o["REF300"]; add = 86.326687882163299
for k in arms:
    a = o[k]; a["dN_minus_input"] = a["N"] - ST[k]; a["Ndrift_pct_per100"] = a["dN_minus_input"] / ST[k] * 100; a["soc13_vs_ref_pct"] = (a["soc13"] / R["soc13"] - 1) * 100; a["soc46_vs_ref_pct"] = (a["soc46"] / R["soc46"] - 1) * 100
    if "U" in a: a.update(pa=(a["U"] / R["U"] - 1) * 100, pb=a["cn13"] / R["cn13"], pc=a["ugg"] / R["ugg"], npp_ratio=a["npp"] / R["npp"], rh_extra_pct=(a["rh"] - R["rh"]) / a["rh"] * 100)
json.dump(o, open("/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs112/an112.json", "w"), indent=0)
for k in arms:
    a = o[k]; print(k, a["cn"], "drift %.3f%%/100y cn13 %.1f soc13 %+.2f%% soc46 %+.2f%% ugg %.2f dN-in %.3f" % (a["Ndrift_pct_per100"], a["cn13"], a["soc13_vs_ref_pct"], a["soc46_vs_ref_pct"], a["ugg"], a["dN_minus_input"]),
          "" if "U" not in a else "a %+.2f%% b %.3f c %.3f npp %.4f rhx %+.2f%% ald %.3f sn %d U %.4f" % (a["pa"], a["pb"], a["pc"], a["npp_ratio"], a["rh_extra_pct"], a["ald"], a["sn"], a["U"]))
