#!/usr/bin/env python3
"""FCONN F-P1 second rescale (secant): THg export and MeHg export May-Oct per site are linear in f_ref between two verified runs at the
same b (A, B); f_ref minimising sum [ln(THg / THg_T3K)]^2 + [ln(MeHg / MeHg_T3K)]^2 (THg: TVC, HPC, Toolik proxy, fen; MeHg: TVC, HPC, fen).
Also LOSO on the same linear model (hold out TVC / HPC / Toolik), and for F0 (constant f; the same objective is exact at 0.582 because
the targets are the T3K values). usage: fcfit2.py A frA B frB > json"""
import json, sys, numpy as np
from pathlib import Path
H = Path.home() / 'tem-dev/hg_t2'; A, fa, B, fb = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4])
dg = lambda n: json.load(open(H / f'an2/fconn/{"fconn_" if n == "T3K" else ""}diag_{n}.json'))
s2 = lambda n: json.load(open(H / f'an2/s2/{n}.json'))[n]
def sc(n): k = 'TCK_ref' if n == 'T3K' else n; return json.load(open(H / f'an2/r/score9_{k}.json'))[k]['bands']
S = ['TVC', 'HPC', 'TLK_proxy', 'TLK_ch4']; M = {'TVC': 'TVC', 'HPC': 'HPC', 'TLK_ch4': 'TLK_ch4'}
RM = {'TVC': 'TVC:Rm', 'HPC': 'HPC:Rm', 'TLK_proxy': 'TLK_proxy:Rm'}
V = {n: (dg(n), s2(n), sc(n)) for n in (A, B, 'T3K')}
def lin(get, fr):
    ya, yb = get(A), get(B); return ya + (yb - ya) * (fr - fa) / (fb - fa)
def pred(fr, sites):
    o = {}
    for s in sites:
        r = {'THg': lin(lambda n: V[n][0][s]['THg_export'], fr), 'f_eff': lin(lambda n: V[n][0][s]['f_eff'], fr)}
        if s in M: r['MeHg'] = lin(lambda n: V[n][1][M[s]]['MEHGEXP_ng_MayOct'], fr)
        if s in RM: r['Rm'] = lin(lambda n: V[n][2][RM[s]][0], fr)
        o[s] = r
    return o
T = {s: V['T3K'][0][s]['THg_export'] for s in S}; TM = {s: V['T3K'][1][M[s]]['MEHGEXP_ng_MayOct'] for s in M}
def obj(o): return sum(np.log(r['THg'] / T[s]) ** 2 + (np.log(r['MeHg'] / TM[s]) ** 2 if 'MeHg' in r else 0) for s, r in o.items())
G = np.arange(0.30, 1.0001, 0.0005)
def fit(sites): J = [obj(pred(f, sites)) for f in G]; i = int(np.argmin(J)); return float(G[i]), float(J[i])
fr, J = fit(S); out = {'A': [A, fa], 'B': [B, fb], 'f_ref': fr, 'J': J, 'pred': pred(fr, S)}
HO = {'TVC': ['TVC'], 'HPC': ['HPC'], 'Toolik': ['TLK_proxy', 'TLK_ch4']}; lo = {}
for h, hs in HO.items():
    f2, _ = fit([s for s in S if s not in hs]); p = pred(f2, hs)
    e = [np.log(p[s]['THg'] / T[s]) for s in hs] + [np.log(p[s]['MeHg'] / TM[s]) for s in hs if 'MeHg' in p[s]]
    lo[h] = {'f_ref_fit': f2, 'pred': p, 'rms_lnerr': float(np.sqrt(np.mean(np.square(e)))), 'F0_rms_lnerr': 0.0}
out['LOSO'] = lo
print(json.dumps(out, indent=1, default=float))
