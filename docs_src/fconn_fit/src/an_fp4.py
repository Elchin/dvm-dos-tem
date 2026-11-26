#!/usr/bin/env python3
"""FCONN F-P4: Toolik drainage cells c00 / c02, F2 pick (FC4_<c>_C) vs T3K constant f (T3D_<c>_C): THg export, organic export,
f_eff, phi, MeHg export May-Oct, %MeHg (an_m2 site2), last 20 yr. usage: an_fp4.py > json"""
import json
from pathlib import Path
import numpy as np
H = Path.home() / 'tem-dev/hg_t2'
src = (H / 'src/m2/an_m2.py').read_text(); src = src[: src.index('\nout = {}\n')]
G = {'__file__': str(H / 'src/m2/an_m2.py')}; exec(compile(src, 'an_m2', 'exec'), G); rd, site2 = G['rd'], G['site2']
def m20(d, v):
    f, a = rd(d, 'tr', v)
    if a is None: return None
    a = np.asarray(a, dtype='f8').ravel(); return a[: a.size // 12 * 12].reshape(-1, 12)[-20:] if f == 'monthly' else a[-20:]
out = {}
for n in ('T3D', 'FC4'):
    for c in ('c00', 'c02'):
        d = H / f'sites2/{n}_{c}_C/output'; x = site2(d, 'tr') or {}
        o = {k: x.get(k) for k in ('pct_act', 'MEHGEXP_ng_MayOct')}
        ex = m20(d, 'HG_EXPORT'); o['THg_export'] = float(np.mean(ex.sum(1) if ex.ndim == 2 else ex))
        oe = m20(d, 'HG_ORGEXP'); o['ORGEXP'] = float(np.mean(oe.sum(1))) if oe is not None else None
        rt = m20(d, 'HG_RETAIN'); ph = m20(d, 'HG_FCPHI')
        if rt is not None: o['f_eff'] = float(oe.sum() / (oe.sum() + rt.sum()))
        if ph is not None: o['phi_JJAS'] = float(np.nanmean(ph[:, 5:9]))
        out[f'{n}_{c}'] = o
print(json.dumps(out, indent=1))
