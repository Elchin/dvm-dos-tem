#!/usr/bin/env python3
"""NCYCLE N0 audit (0 core-h): yearly N budgets of existing runs (tr 1946-75 or given window).
AVLN budget: dAVLN(end-year) vs NINPUT + NETNMIN - NLOST - uptake (vasc PFT0-3, nonvasc 4-6; ST + LAB).
Total-N budget: d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) vs NINPUT + BNF_VEG - NLOST.  usage: n0_budget.py RUNDIR [stage i0 i1]"""
import sys, json
from pathlib import Path
import numpy as np, netCDF4 as nc
d = Path(sys.argv[1]); st = sys.argv[2] if len(sys.argv) > 2 else 'tr'
i0 = int(sys.argv[3]) if len(sys.argv) > 3 else 45; i1 = int(sys.argv[4]) if len(sys.argv) > 4 else 75
def rd(v):
    p = d / f'{v}_yearly_{st}.nc'
    if not p.exists(): return None
    with nc.Dataset(p) as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index('y'), dims.index('x')], [-2, -1])[..., 0, 0]
    a = np.where(np.abs(a) > 1e20, np.nan, a); return a
def tot(v):
    a = rd(v)
    return None if a is None else (np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a)
o = {}
st_ = rd('NUPTAKEST'); lab = rd('NUPTAKELAB')
up_v = np.nansum(st_[:, :4], 1) + np.nansum(lab[:, :4], 1); up_n = np.nansum(st_[:, 4:7], 1) + np.nansum(lab[:, 4:7], 1)
nin, net, nl, av = tot('NINPUT'), tot('NETNMIN'), tot('NLOST'), tot('AVLN')
dav = np.diff(av); s = slice(i0, i1)
res_all = (nin + net - nl - up_v - up_n)[1:] - dav
res_v = (nin + net - nl - up_v)[1:] - dav
W = lambda a: float(np.nanmean(a[i0 - 1:i1 - 1]))
o['AVLN_resid_all'] = W(res_all); o['AVLN_resid_vascOnly'] = W(res_v)
o.update({k: float(np.nanmean(v[s])) for k, v in dict(NINPUT=nin, NETNMIN=net, NLOST=nl, AVLN=av, up_vasc=up_v, up_nonvasc=up_n).items()})
bv = tot('BNF_VEG'); o['BNF_VEG'] = None if bv is None else float(np.nanmean(bv[s]))
N = sum(tot(v) for v in ('VEGNTOT', 'ORGN', 'AVLN') ) + sum((tot(v) if tot(v) is not None else 0) for v in ('DEADN', 'DWDN'))
inp = nin + (bv if bv is not None else 0) - nl
o['totN_resid'] = W(inp[1:] - np.diff(N))
nim = tot('NIMMOB'); o['NIMMOB'] = None if nim is None else float(np.nanmean(nim[s]))
print(json.dumps({d.parent.name: {k: (round(v, 5) if isinstance(v, float) else v) for k, v in o.items()}}))
