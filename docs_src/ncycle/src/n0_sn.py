#!/usr/bin/env python3
"""NCYCLE N0: does the yearly AVLN-budget gap come from soil-integrator safety-net months (Fix L1 debits the remaining
root N extraction from ORGN, outside NETNMIN)? Regress the yearly gap on sum(1 - t0) of that year's events. usage: n0_sn.py RUNDIR"""
import sys, json, csv
from pathlib import Path
import numpy as np, netCDF4 as nc
d = Path(sys.argv[1]) / 'output'
def rd(v):
    with nc.Dataset(d / f'{v}_yearly_tr.nc') as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index('y'), dims.index('x')], [-2, -1])[..., 0, 0]; a = np.where(np.abs(a) > 1e20, np.nan, a)
    return a
up = np.nansum(rd('NUPTAKEST')[:, :7], 1) + np.nansum(rd('NUPTAKELAB')[:, :7], 1)
av = rd('AVLN'); av = np.nansum(av.reshape(av.shape[0], -1), 1) if av.ndim > 1 else av
gap = (rd('NINPUT') + rd('NETNMIN') - rd('NLOST') - up)[1:] - np.diff(av)   # year k = 1..74
n = len(av); f = np.zeros(n); c = np.zeros(n)
for r in csv.DictReader(open(d / 'integrator_safety_net.csv')):
    if r['stage'].startswith('tr'): i = int(r['year_index']); f[i] += 1 - float(r['t0']); c[i] += 1
x = f[1:]; z = c[1:] == 0
A = np.vstack([x, np.ones_like(x)]).T; k, b = np.linalg.lstsq(A, gap, rcond=None)[0]
print(json.dumps({'run': Path(sys.argv[1]).name, 'events': int(c.sum()), 'years_no_event': int(z.sum()),
  'gap_mean': round(float(gap.mean()), 4), 'gap_mean_no_event_years': round(float(gap[z].mean()), 4) if z.any() else None,
  'gap_mean_event_years': round(float(gap[~z].mean()), 4) if (~z).any() else None,
  'slope_per_unit_1mt0': round(float(k), 4), 'intercept': round(float(b), 4), 'r': round(float(np.corrcoef(x, gap)[0, 1]), 3),
  'uptake_mean': round(float(up.mean()), 4)}))
