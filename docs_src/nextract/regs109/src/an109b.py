#!/usr/bin/env python3
"""S109 scoring: arms X_{G100,G20,R100,REF100} (100 yr from CK copy) at y100; window y51-100. Layer C:N, L1-L3 SOC from restart [0,0,:].
Organic = L1-L3; org AVLN ug/g assumes OM = C/0.5. Also yearly identity checks ID10 vs REF (first 10 yr) and L3 vs B1b (last yr)."""
import json, glob, re, numpy as np, netCDF4 as nc
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"
def rs(s):
    d = nc.Dataset(D + s + "/output/restart-eq.nc"); g = lambda v: np.array(d[v][0, 0, :], float)
    c = g("rawc") + g("soma") + g("sompr") + g("somcr"); return c, g("orgn"), g("avln")
def yr(s, f, v): return np.array(nc.Dataset(D + s + "/output/%s_yearly_eq.nc" % f)[v][:], float)
c0, n0, _ = rs("N2_T_R89_C_K"); cn0 = c0[:3] / n0[:3]; o = {"CK_cn": list(np.round(c0[:7] / n0[:7], 1))}
for a in ("G100", "G12", "G20", "R100", "REF100"):
    s = "N2_T_R109_X_" + a; c, n, av = rs(s); cn = c / np.where(n > 0, n, np.nan)
    npp = np.array(nc.Dataset(D + s + "/output/NPP_monthly_eq.nc")["NPP"][:], float); npp = npp.reshape(100, 12, *npp.shape[1:]).sum(1)
    while npp.ndim > 1: npp = npp[..., 0] if npp.shape[-1] > 1 else npp[..., 0]
    up = sum(yr(s, f, f).reshape(100, -1).sum(1) for f in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"))
    ald = yr(s, "ALD", "ALD").reshape(100, -1)[:, 0]; rh = np.array(nc.Dataset(D + s + "/output/RHSOM_monthly_eq.nc")["RHSOM"][:], float).reshape(100, 12, -1)[:, :, 0].sum(1)
    log = open(D + s + "/run.log").read(); sn = len(re.findall(r"(?im)^.*(\bSN\b|give.?up).*$", log))
    o[a] = dict(cn=list(np.round(cn[:7], 1)), rise=list(np.round(cn[:3] / cn0 * 100 - 100, 1)), soc13=float(c[:3].sum()), cn13=float(c[:3].sum() / n[:3].sum()),
                avln13=float(av[:3].sum()), ugg=float(av[:3].sum() / (c[:3].sum() / 0.5) * 1e6), colN=float(n.sum() + av.sum()),
                npp=float(npp[50:].mean()), up=float(up[50:].mean()), ald=float(ald[90:].mean()), rh=float(rh[50:].mean()), sn=sn)
g3 = np.array(nc.Dataset(D + "N2_T_R98_G_G3T/output/NPP_monthly_eq.nc")["NPP"][:], float); g3 = g3.reshape(-1, 12, *g3.shape[1:]).sum(1).reshape(g3.shape[0] // 12, -1)[:, 0]
o["G3T_npp51_100"] = float(g3[50:100].mean()); o["G3T_ald91_100"] = float(yr("N2_T_R98_G_G3T", "ALD", "ALD").reshape(-1, 100)[90:100, 0].mean())
idv = []; bv = []
for f in glob.glob(D + "N2_T_R109_W_ID10/output/*_yearly_eq.nc"):
    b = f.split("/")[-1]; x = nc.Dataset(f); y = nc.Dataset(D + "N2_T_R101_W_REF/output/" + b)
    for v in x.variables:
        if x[v].ndim >= 3: idv.append(bool(np.array_equal(np.array(x[v][:10]), np.array(y[v][:10]))))
for f in glob.glob(D + "N2_T_R109_R_B1b/output/*_yearly_eq.nc"):
    b = f.split("/")[-1]; x = nc.Dataset(f); y = nc.Dataset(D + "N2_T_R109_R_L3/output/" + b)
    for v in x.variables:
        if x[v].ndim >= 3: bv.append(bool(np.array_equal(np.array(x[v][-1]), np.array(y[v][-1]))))
o["ID10_yearly"] = [sum(idv), len(idv)]; o["B1b_yearly"] = [sum(bv), len(bv)]
json.dump(o, open("/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs109/an109.json", "w"), indent=0); print(json.dumps(o))
