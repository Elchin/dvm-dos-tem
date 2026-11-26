#!/usr/bin/env python3
"""FCONN F-P1 / F-P2 offline model (first order, from the b = 1 run's own monthly state; FCONN_design.md section 5-6):
  per site, month m (last 20 yr): pre-retention organic export P_m and phi_m from fcdiag of the b = 1 run (BASE);
  f_m = clamp(f_ref (phi_m / 0.704)^b, 0, 1); THg = mineral (fixed) + sum P_m f_m / 20; MeHg export = MeHg(BASE) x f_eff / f_eff(BASE)
  (organic-share upper-bound scaling); organic May-Jun share = sum_{May,Jun} P f / sum P f; Rm = Rm(T3K) x exp(-s (f_eff - 0.582)),
  s per site from BASE vs T3K (if |df| > 0.005, else the design proxy 0.39 / 0.25 / 0.19 / 0.19).
Fit: f_ref minimising sum over the fit sites of [ln(THg / THg_T3K)]^2 + [ln(MeHg / MeHg_T3K)]^2 (MeHg at TVC, HPC, fen; THg at
TVC, HPC, Toolik proxy, fen), grid 0.30..1.00 step 0.0005. LOSO: hold out one of TVC / HPC / Toolik (proxy + fen), fit on the
rest, predict the held-out site. Constant f (F0, b = 0) is run through the same code (P_m from T3K, b = 0).
usage: fcfit.py BASE > json"""
import json, sys, numpy as np
from pathlib import Path
H = Path.home() / 'tem-dev/hg_t2'; BASE = sys.argv[1]; PHR = 0.704
dg = lambda n: json.load(open(H / f'an2/fconn/diag_{n}.json')) if (H / f'an2/fconn/diag_{n}.json').exists() else json.load(open(H / f'an2/fconn/fconn_diag_{n}.json'))
s2 = lambda n: json.load(open(H / f'an2/s2/{n}.json'))[n]
def sc(n):   # T3K bands: score9_TCK_ref.json (TOOLIK_C alias of the T3K runs, = T3K 9/9; WORK_NOTES 29.5)
    k = 'TCK_ref' if n == 'T3K' else n; return json.load(open(H / f'an2/r/score9_{k}.json'))[k]['bands']
DB, DT = dg(BASE), dg('T3K'); MB, MT = s2(BASE), s2('T3K'); SB, ST = sc(BASE), sc('T3K')
SITES = ['TVC', 'HPC', 'TLK_proxy', 'TLK_ch4']; MEHG = {'TVC': 'TVC', 'HPC': 'HPC', 'TLK_ch4': 'TLK_ch4'}
RMK = {'TVC': 'TVC:Rm', 'HPC': 'HPC:Rm', 'TLK_proxy': 'TLK_proxy:Rm'}; SPROXY = {'TVC': .39, 'HPC': .25, 'TLK_proxy': .19, 'TLK_ch4': .19}
def model(D, Mref, s, fr, b, feff0):
    P = np.array(D[s]['pre_m']); ph = np.array(D[s]['phi_m']) if 'phi_m' in D[s] else np.ones_like(P)
    f = np.clip(fr * (ph / PHR) ** b, 0, 1); org = (P * f).sum(1).mean(); fe = (P * f).sum() / P.sum()
    r = {'THg': D[s]['mineral_export'] + org, 'f_eff': fe, 'MayJun': (P * f)[:, 4:6].sum() / (P * f).sum()}
    if s in MEHG: r['MeHg'] = Mref[MEHG[s]]['MEHGEXP_ng_MayOct'] * fe / feff0
    return r
def slope(s):
    if SB and ST and s in RMK:
        df = DB[s]['f_eff'] - 0.582
        if abs(df) > 0.005: return -np.log(SB[RMK[s]][0] / ST[RMK[s]][0]) / df, 'fit'
    return SPROXY[s], 'proxy'
def pred(D, Mref, feff0, fr, b, sites):
    o = {}
    for s in sites:
        r = model(D, Mref, s, fr, b, feff0[s])
        if s in RMK: k, _ = slope(s); r['Rm'] = ST[RMK[s]][0] * np.exp(-k * (r['f_eff'] - 0.582))
        o[s] = r
    return o
def obj(o):
    j = 0.0
    for s, r in o.items():
        j += np.log(r['THg'] / DT[s]['THg_export']) ** 2
        if 'MeHg' in r: j += np.log(r['MeHg'] / MT[MEHG[s]]['MEHGEXP_ng_MayOct']) ** 2
    return j
G = np.arange(0.30, 1.0001, 0.0005)
def fit(D, Mref, feff0, b, sites):
    J = [obj(pred(D, Mref, feff0, fr, b, sites)) for fr in G]; i = int(np.argmin(J)); return float(G[i]), float(J[i])
F2 = (DB, MB, {s: DB[s]['f_eff'] for s in SITES}); F0 = (DT, MT, {s: 0.582 for s in SITES})
out = {'BASE': BASE, 'slopes': {s: slope(s) for s in SITES}}
for b in (0.5, 1.0, 2.0):
    fr, J = fit(*F2, b, SITES); out[f'b{b}'] = {'f_ref': fr, 'J': J, 'pred': pred(*F2, fr, b, SITES), 'at_0582': pred(*F2, 0.582, b, SITES)}
fr0, J0 = fit(*F0, 0.0, SITES); out['F0'] = {'f_ref': fr0, 'J': J0}
HO = {'TVC': ['TVC'], 'HPC': ['HPC'], 'Toolik': ['TLK_proxy', 'TLK_ch4']}
lo = {}
for h, hs in HO.items():
    rest = [s for s in SITES if s not in hs]; e = {}
    for nm, (D, Mr, fe0), b in (('F2_b1', F2, 1.0), ('F0', F0, 0.0)):
        fr, _ = fit(D, Mr, fe0, b, rest); p = pred(D, Mr, fe0, fr, b, hs)
        err = {s: {'THg_lnerr': float(np.log(p[s]['THg'] / DT[s]['THg_export'])), **({'MeHg_lnerr': float(np.log(p[s]['MeHg'] / MT[MEHG[s]]['MEHGEXP_ng_MayOct']))} if 'MeHg' in p[s] else {})} for s in hs}
        e[nm] = {'f_ref_fit': fr, 'pred': p, 'err': err, 'rms_lnerr': float(np.sqrt(np.mean([v ** 2 for s in err.values() for v in s.values()])))}
    lo[h] = e
out['LOSO'] = lo
print(json.dumps(out, indent=1, default=float))
