#!/usr/bin/env python3
"""TOOLIK_N item 2: N budget split from EXISTING outputs (0 core-h). Pools VEGNTOT, ORGN, AVLN, DEADN, DWDN (g N/m2), fluxes NINPUT
(= BNF into AVLN; the model has no N deposition term: Soil_Bgc.cpp avlninput = bnf_soil_month when bnf_scheme > 0), NLOST (= AVLN
leaching, drainage + overland; no gaseous loss in the code; orgnlost 'not yet done' except the baseline C:N adjustment), BNF_VEG
(tr only). The residual R = d(total N)/dt - (NINPUT - NLOST) is the un-output baseline flux (baseline = true: orgninput / orgnlost that
force SOM C:N to nmincnsoil, Soil_Bgc.cpp 'End baseline'). Windows: eq last 100 yr (A, yearly eq files) and tr 1946-1975 (Cp).
usage: tcn_budget.py SET [SET ..] > json"""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
T2 = Path.home() / 'tem-dev/hg_t2'
def rd(d, v, st):
    p = d / f'{v}_yearly_{st}.nc'
    if not p.exists(): return None
    with nc.Dataset(p) as ds: a = np.array(ds.variables[v][:], float); dims = ds.variables[v].dimensions
    a = np.where((np.abs(a) > 1e30) | (a <= -9999.0), np.nan, a)[..., 0, 0]   # cell (0,0), as tcscore.rd
    if a.ndim > 1: a = np.nansum(a.reshape(a.shape[0], -1), 1)                 # pft / pftpart dims summed
    return a
POOLS = ['VEGNTOT', 'ORGN', 'AVLN', 'DEADN', 'DWDN']; FLX = ['NINPUT', 'NLOST', 'BNF_VEG', 'NETNMIN', 'NUPTAKELAB', 'NUPTAKEST', 'NIMMOB', 'NPP']
def win(d, st, sl, y0):
    o = {}
    P = {v: rd(d, v, st) for v in POOLS}; F = {v: rd(d, v, st) for v in FLX}
    n = len(P['ORGN']); i = np.arange(n)[sl]; t = i + y0
    for v, a in P.items():
        if a is None: continue
        o[v] = float(np.mean(a[i])); o['d' + v] = float(np.polyfit(t, a[i], 1)[0])   # g N/m2/yr
    tot = sum(P[v] for v in POOLS if P[v] is not None); o['Ntot'] = float(np.mean(tot[i])); o['dNtot'] = float(np.polyfit(t, tot[i], 1)[0])
    o['dNtot_pct_cent'] = o['dNtot'] / o['Ntot'] * 1e4
    for v, a in F.items():
        if a is not None: o[v] = float(np.mean(a[i]))
    o['net_open'] = o['NINPUT'] - o['NLOST'] + o.get('BNF_VEG', 0.0)
    o['R_baseline_resid'] = o['dNtot'] - o['net_open']
    return o
out = {}
for s in sys.argv[1:]:
    A, C = T2 / f'sites2/TC_{s}_A/output', T2 / f'sites2/TC_{s}_Cp/output'
    r = {}
    if (A / 'ORGN_yearly_eq.nc').exists(): r['eq_last100'] = win(A, 'eq', slice(-100, None), 0)
    if (C / 'ORGN_yearly_tr.nc').exists(): r['tr_1946_75'] = win(C, 'tr', slice(45, 75), 1901)
    out[s] = r
print(json.dumps(out, indent=1))
