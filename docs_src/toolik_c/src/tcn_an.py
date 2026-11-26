#!/usr/bin/env python3
"""TOOLIK_N analysis: (1) nf0 vs ctl (tr 1946-75 cstats + eq last 100 yr); (3a) sp 200 continuations s01..s30 from the b4f1 eq state:
N totals from the yearly outputs (VEGNTOT + ORGN + AVLN + DEADN + DWDN), drift vs the b4f1 eq end (%/century over the 200 yr, and the
last-100-yr slope), NINPUT, NLOST, NLOST / NINPUT, NPP, GPP, AVLN (first and last 20 yr). usage: tcn_an.py > json"""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
T2 = Path.home() / 'tem-dev/hg_t2'; sys.path.insert(0, str(T2 / 'src/toolik_c')); import tcscore as TS
def rd(d, v, st):
    p = d / f'{v}_yearly_{st}.nc'
    if not p.exists(): return None
    with nc.Dataset(p) as ds: a = np.array(ds.variables[v][:], float)
    a = np.where((np.abs(a) > 1e30) | (a <= -9999.0), np.nan, a)[..., 0, 0]
    return np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a
POOLS = ['VEGNTOT', 'ORGN', 'AVLN', 'DEADN', 'DWDN']
def ntot(d, st): return sum(rd(d, v, st) for v in POOLS)
out = {}
for s in ('ctl', 'nf0', 'b4f30'):
    o = {'tr': TS.cstats(str(T2 / f'sites2/TC_{s}_Cp/output'))}
    A = T2 / f'sites2/TC_{s}_A/output'
    o['eq_last100'] = {v: float(np.mean(rd(A, v, 'eq')[-100:])) for v in ('GPP', 'NPP', 'VEGC', 'LAI', 'AVLN', 'NINPUT', 'NLOST') if rd(A, v, 'eq') is not None}
    out[s] = o
NA = ntot(T2 / 'sites2/TC_b4f1_A/output', 'eq'); n0 = float(NA[-1])
for s, fl in (('s01', 0.01), ('s10', 0.1), ('s20', 0.2), ('s30', 0.3)):
    d = T2 / f'sites2/TC_{s}_S/output'; N = ntot(d, 'sp'); y = np.arange(N.size)
    o = {'fnloss': fl, 'n_years': int(N.size), 'Ntot_eq_end': n0, 'Ntot_end': float(N[-1]),
         'drift_pct_cent_200': float((N[-1] - n0) / n0 * 100 / (N.size / 100)), 'slope_last100_pct_cent': float(np.polyfit(y[-100:], N[-100:], 1)[0] / N[-100:].mean() * 1e4)}
    for v in ('NINPUT', 'NLOST', 'NPP', 'GPP', 'AVLN', 'VEGC', 'LAI'):
        a = rd(d, v, 'sp')
        if a is not None: o[v + '_first20'] = float(np.mean(a[:20])); o[v + '_last20'] = float(np.mean(a[-20:])); o[v + '_series'] = a.tolist()
    o['Ntot_series'] = N.tolist(); o['loss_frac_last20'] = o['NLOST_last20'] / o['NINPUT_last20']
    out[s] = o
print(json.dumps(out))
