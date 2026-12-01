#!/usr/bin/env python3
"""§83 WINN smoke (NOT scored): winter_nmin 2 (site D) vs key absent (site A), tr 4 yr from the same sp restart. Is the scheme active, and only where specified?
usage: an83w3.py OUT.json SITE"""
import sys, json, numpy as np, netCDF4 as nc
SITE = sys.argv[2]
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def rd(site, v, kind):
    d = nc.Dataset(S / f"N2_T_R83_W_{site}/output/{v}_{kind}_tr.nc"); a = np.ma.filled(d.variables[v][:].astype(float), np.nan); return a
def px(a):   # the one run pixel
    m = np.isfinite(a).reshape(a.shape[0], -1).any(0); i = int(np.argmax(m)); return a.reshape(a.shape[0], -1, *([] if False else []))[:, :, i] if a.ndim == 4 and False else a.reshape(a.shape[0], a.shape[1], -1)[:, :, i] if a.ndim == 4 else a.reshape(a.shape[0], -1)[:, i]
R = {}
net = {s: px(rd(s, "NETNMIN", "monthly")) for s in ("A", SITE)}; rh = {s: px(rd(s, "RHSOM", "monthly")) for s in ("A", SITE)}   # (48, 22) / (48,)
dz = px(rd(SITE, "LAYERDZ", "yearly")); ald = px(rd(SITE, "ALD", "yearly")); av = {s: px(rd(s, "AVLN", "yearly")) for s in ("A", SITE)}
nl = 22; R["ald_by_year"] = [round(float(x), 3) for x in ald]
R["rhsom_maxabs_diff_by_month"] = [float(np.nanmax(np.abs(rh[SITE][i] - rh["A"][i]))) if np.ndim(rh[SITE][i]) else float(abs(rh[SITE][i] - rh["A"][i])) for i in range(48)]
dn = np.nan_to_num(net[SITE] - net["A"])   # (48, nl) monthly NETNMIN difference, g N m-2 month-1
top = np.cumsum(np.nan_to_num(dz), axis=1) - np.nan_to_num(dz)   # (4, nl) layer top depth by year
yrs = {}
for y in range(4):
    mo = dn[12 * y:12 * y + 12]; janapr = mo[0:4].sum(0); rest = mo[4:].sum(0); wint_all = mo[[10, 11, 0, 1, 2, 3]].sum(0)
    above = top[y] < ald[y]   # layers whose top is above this year's ALD
    # frozen-season (Jan-Apr) change split by whether the layer top is above / at or below this year's max thaw depth (ALD)
    yrs[y] = dict(ald=round(float(ald[y]), 3), janapr_dNET_by_layer=[round(float(x), 6) for x in janapr[:12]], janapr_dNET_above_ald=float(janapr[above].sum()), janapr_dNET_below_ald=float(janapr[~above].sum()),
                  year_dNET_total=float(mo.sum()), year_dNET_L1_5=float(mo[:, :5].sum()), mayDec_dNET_total=float(rest.sum()), layers_above_ald=int(above.sum()),
                  tops=[round(float(x), 3) for x in top[y][:12]], any_dNET_in_layers_with_top_below_ALD_janapr=float(np.abs(janapr[~above]).max()) if (~above).any() else 0.0)
R["by_year"] = yrs
R["avln_total_D_minus_A_by_year"] = [float(np.nansum(av[SITE][y]) - np.nansum(av["A"][y])) for y in range(4)]
R["avln_by_layer_D_minus_A_last_year_L1_12"] = [round(float(np.nan_to_num(av[SITE][3][i] - av["A"][i][3] if False else av[SITE][3][i]) - np.nan_to_num(av["A"][3][i])), 6) for i in range(12)]
R["n_months_dNET_nonzero_before_first_winter"] = int((np.abs(dn[:4]).sum(1) > 0).sum())
json.dump(R, open(sys.argv[1], "w"), indent=1); print(json.dumps({k: R[k] for k in R if k != "by_year"})[:1500]); 
for y, v in yrs.items(): print(y, {k: v[k] for k in ("ald", "janapr_dNET_above_ald", "janapr_dNET_below_ald", "year_dNET_total", "year_dNET_L1_5", "layers_above_ald", "any_dNET_in_layers_with_top_below_ALD_janapr")})
