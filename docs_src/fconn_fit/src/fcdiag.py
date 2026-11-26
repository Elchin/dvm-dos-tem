#!/usr/bin/env python3
"""FCONN F-P1..P4 diagnostics of a variant N (last 20 yr): export-weighted f_eff = sum ORGEXP / sum(ORGEXP + RETAIN), Hg-weighted
and JJAS phi (HG_FCPHI), organic-layer May-Jun share of ORGEXP, THg export (yearly), mineral export = export - ORGEXP, and the
monthly climatologies (pre-retention organic export P = ORGEXP + RETAIN, phi) that the offline f_ref / b model uses.
Without the switch (T3K): f = hg_f_conn, RETAIN = ORGEXP (1 - f) / f [as FCONN_design.md section 2]. usage: fcdiag.py N [f_const]"""
import json, sys
from pathlib import Path
import numpy as np
H = Path.home() / 'tem-dev/hg_t2'
src = (H / 'src/m1/an_m1.py').read_text(); src = src[: src.index('out = {}')]
G = {}; exec(compile(src, 'an_m1', 'exec'), G); rd = G['rd']
N = sys.argv[1]; fconst = float(sys.argv[2]) if len(sys.argv) > 2 else 0.582
P = {'TVC': ('out/{N}_TVC_Warming_nfeed/main/output', 'sc'), 'HPC': ('out/{N}_HPC_Warming_nfeed/main/output', 'sc'),
     'TLK_proxy': ('sites2/{N}_proxy_tr/output', 'tr'), 'TLK_ch4': ('sites2/{N}_ch4_tr/output', 'tr')}
def mon(d, st, v):
    f, a = rd(d, st, v)
    if a is None or f != 'monthly': return None
    a = np.ma.filled(np.asarray(a, dtype='f8').ravel() if np.ndim(a) == 1 else np.asarray(a, dtype='f8'), np.nan)
    if a.ndim > 1: a = a.reshape(a.shape[0], -1)[:, 0]
    return a[: a.size // 12 * 12].reshape(-1, 12)[-20:]
out = {'N': N}
for s, (p, st) in P.items():
    d = H / p.format(N=N)
    if not d.exists(): continue
    oe = mon(d, st, 'HG_ORGEXP'); re_ = mon(d, st, 'HG_RETAIN'); ph = mon(d, st, 'HG_FCPHI'); fc = mon(d, st, 'HG_FCONN')
    if re_ is None: re_ = oe * (1 - fconst) / fconst
    fe, ex = rd(d, st, 'HG_EXPORT'); ex = np.asarray(ex, dtype='f8').ravel()
    ex = ex[: ex.size // 12 * 12].reshape(-1, 12).sum(1)[-20:] if fe == 'monthly' else ex[-20:]
    pre = oe + re_; o = {}
    o['THg_export'] = float(np.mean(ex)); o['ORGEXP'] = float(np.mean(oe.sum(1))); o['RETAIN'] = float(np.mean(re_.sum(1)))
    o['mineral_export'] = o['THg_export'] - o['ORGEXP']; o['f_eff'] = float(oe.sum() / max(pre.sum(), 1e-30))
    o['org_MayJun_share'] = float(oe[:, 4:6].sum() / max(oe.sum(), 1e-30))
    if ph is not None:
        w = np.where(np.isfinite(ph), pre, 0.0); o['phi_hgw'] = float(np.nansum(np.where(np.isfinite(ph), ph, 0) * w) / max(w.sum(), 1e-30))
        o['phi_JJAS'] = float(np.nanmean(ph[:, 5:9])); o['phi_clim'] = [None if not np.isfinite(x) else round(float(x), 4) for x in np.nanmean(ph, 0)]
        o['phi_m'] = np.where(np.isfinite(ph), ph, 1.0).tolist()
    if fc is not None: o['f_clim'] = [None if not np.isfinite(x) else round(float(x), 4) for x in np.nanmean(fc, 0)]
    o['pre_m'] = pre.tolist()
    out[s] = o
print(json.dumps(out))
