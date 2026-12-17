#!/usr/bin/env python3
"""HG_ON_PROD item 1: Toolik thermal / carbon summary of cal06 arms (cell 0,0, proxy driver, tr 1901-1975).
usage: an06.py [ARM ...]  (default: all arms with tr output) -> prints a table and writes cal06/an06.json"""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
C = Path.home() / 'tem-dev/hg_on_prod/cal06'; T2 = Path.home() / 'tem-dev/hg_t2/sites2'
def g(d, v, f):
    with nc.Dataset(d / f'{v}_{f}_tr.nc') as x: a = np.asarray(x[v][:], dtype=float)
    return a[..., 0, 0]
def one(d):
    ald = g(d, 'ALD', 'yearly'); T = g(d, 'TLAYER', 'monthly'); Z = g(d, 'LAYERDEPTH', 'monthly'); DZ = g(d, 'LAYERDZ', 'monthly')
    TY = g(d, 'LAYERTYPE', 'monthly'); npp = g(d, 'NPP', 'yearly'); sn = g(d, 'SNOWTHICK', 'daily'); swe = g(d, 'SWE', 'daily')
    r = dict(ald_5675=float(ald[-20:].mean()), ald_1975=float(ald[-1]), ald_1901=float(ald[0]), npp_5675=float(npp[-20:].mean()))
    pf_years = 0; tops = []
    for y in range(55, 75):
        m = slice(12 * y, 12 * y + 12); ok = (DZ[12 * y + 11] > 0) & (TY[12 * y + 11] >= 0) & (np.abs(T[12 * y + 11]) < 100)
        tmax = T[m].max(0); fr = ok & (tmax <= 0.0)
        if fr.any():
            # permafrost table: top of the shallowest layer from which every deeper valid layer stays <= 0 C all year
            idx = np.where(ok)[0]; k = None
            for j in idx[::-1]:
                if fr[j]: k = j
                else: break
            if k is not None: pf_years += 1; tops.append(float(Z[12 * y + 11, k]))
    r['pf_years_5675'] = pf_years; r['pf_table_m'] = float(np.mean(tops)) if tops else None
    ok = (DZ[-1] > 0) & (np.abs(T[-1]) < 100); nl = int(ok.sum()); Tb = T[-240:, nl - 1]
    r['col_bottom_m'] = float(Z[-1, nl - 1] + DZ[-1, nl - 1]); r['T_bottom_5675'] = float(Tb.mean())
    j1 = int(np.argmin(np.abs(Z[-1, :nl] - 1.0))); r['T_1m_5675'] = float(T[-240:, j1].mean())
    r['org_thick_1975'] = float(DZ[-1][(TY[-1] >= 0) & (TY[-1] < 3) & (DZ[-1] > 0)].sum())
    days = np.arange(sn.size) % 365; mar = (days >= 59) & (days < 90) & (np.arange(sn.size) >= 365 * 55)
    r['snow_mar_m'] = float(sn[mar].mean()); s = sn[mar] > 0.02
    r['snow_den_mar'] = float((swe[mar][s] / sn[mar][s]).mean()) if s.any() else None
    return r
arms = sys.argv[1:] or sorted({p.name[:-9] for p in C.glob('*_proxy_tr') if (p / 'output/ALD_yearly_tr.nc').exists()})
out = {}
for a in arms:
    d = (T2 / f'{a}_proxy_tr' if a.startswith('HP') else C / f'{a}_proxy_tr') / 'output'
    try: out[a] = one(d)
    except Exception as e: out[a] = dict(err=str(e))
    meta = C / f'{a}.json'
    if meta.exists(): out[a]['ov'] = json.loads(meta.read_text())['overrides']
ks = ['ald_5675', 'pf_years_5675', 'pf_table_m', 'T_1m_5675', 'T_bottom_5675', 'npp_5675', 'org_thick_1975', 'snow_mar_m', 'snow_den_mar']
print('arm'.ljust(10), ' '.join(k[:13].rjust(13) for k in ks))
for a, r in out.items():
    print(a.ljust(10), ' '.join((f'{r.get(k):13.3f}' if isinstance(r.get(k), float) else str(r.get(k)).rjust(13)) for k in ks))
prev = json.loads((C / 'an06.json').read_text()) if (C / 'an06.json').exists() else {}
prev.update(out); (C / 'an06.json').write_text(json.dumps(prev, indent=1) + '\n')
