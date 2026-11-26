#!/usr/bin/env python3
"""NLOSS analysis of sp continuations (sites2/NAME): N totals (VEGNTOT+ORGN+AVLN+DEADN+DWDN, yearly outputs) and restart-based N
(tcgates.rtot: restart_in/restart-eq.nc vs output/restart-sp.nc); drift %/century over the run; last-100-yr slope; NINPUT, NLOST
(+ DONLOST if output), NPP, GPP, AVLN, ORGN first/last 20 yr; loss/input; d(pool)/dt shares. usage: an_nl.py NAME [NAME ..] > json"""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
T2 = Path.home() / 'tem-dev/hg_t2'; sys.path.insert(0, str(T2 / 'src/toolik_c'))
import tcgates as TG
def rd(d, v, st='sp'):
    p = d / f'{v}_yearly_{st}.nc'
    if not p.exists(): return None
    with nc.Dataset(p) as ds: a = np.array(ds.variables[v][:], float)
    a = np.where((np.abs(a) > 1e30) | (a <= -9999.0), np.nan, a)[..., 0, 0]
    return np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a
POOLS = ['VEGNTOT', 'ORGN', 'AVLN', 'DEADN', 'DWDN']
out = {}
for name in sys.argv[1:]:
    D = T2 / 'sites2' / name; d = D / 'output'
    P = {v: rd(d, v) for v in POOLS}; N = sum(P.values()); y = np.arange(N.size)
    e, s = TG.rtot(D / 'restart_in/restart-eq.nc'), TG.rtot(d / 'restart-sp.nc')
    o = {'n_years': int(N.size), 'exit': (D / 'run.log').read_text().strip().splitlines()[-1],
         'N_restart_eq': e['N'], 'N_restart_sp': s['N'],
         'drift_restart_pct_cent': (s['N'] - e['N']) / e['N'] * 100 / (N.size / 100),
         'slope_last100_pct_cent': float(np.polyfit(y[-100:], N[-100:], 1)[0] / N[-100:].mean() * 1e4),
         'C_restart_eq': e['C'], 'C_restart_sp': s['C']}
    for v, a in P.items(): o['d' + v + '_last100'] = float(np.polyfit(y[-100:], a[-100:], 1)[0])
    for v in ('NINPUT', 'NLOST', 'DONLOST', 'NPP', 'GPP', 'AVLN', 'ORGN', 'VEGC', 'LAI'):
        a = rd(d, v) if v not in P else P[v]
        if a is not None: o[v + '_first20'] = float(np.nanmean(a[:20])); o[v + '_last20'] = float(np.nanmean(a[-20:])); o[v + '_series'] = a.tolist()
    o['Ntot_series'] = N.tolist(); o['loss_frac_last20'] = o['NLOST_last20'] / o['NINPUT_last20'] if o.get('NINPUT_last20') else None
    o['resid_last100'] = float(np.polyfit(y[-100:], N[-100:], 1)[0] - (np.mean(rd(d, 'NINPUT')[-100:]) - np.mean(rd(d, 'NLOST')[-100:])))
    out[name] = o
print(json.dumps(out))
