#!/usr/bin/env python3
"""NCYCLE figures: fig63 N0 audit (yearly AVLN-budget gap vs skipped soil-month fraction of safety-net months; give-up months);
fig64 N1 screen (NPP, net N mineralisation, vascular N uptake, MINEC, SOM C:N, safety-net months per arm). usage: plots_nc.py OUTDIR"""
import json, sys, csv, collections
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T2 = Path.home() / 'tem-dev/hg_t2'; S2 = T2 / 'sites2'; F = Path(sys.argv[1])
def rd(d, v):
    with nc.Dataset(d / f'output/{v}_yearly_tr.nc') as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index('y'), dims.index('x')], [-2, -1])[..., 0, 0]; return np.where(np.abs(a) > 1e20, np.nan, a)
def gap_skip(d):
    up = np.nansum(rd(d, 'NUPTAKEST')[:, :7], 1) + np.nansum(rd(d, 'NUPTAKELAB')[:, :7], 1); av = rd(d, 'AVLN')
    gap = (rd(d, 'NINPUT') + rd(d, 'NETNMIN') - rd(d, 'NLOST') - up)[1:] - np.diff(av)
    sk = np.zeros(av.size)
    for r in csv.DictReader(open(d / 'output/integrator_safety_net.csv')):
        if r['stage'].startswith('tr'): sk[int(r['year_index'])] += 1 - float(r['t0'])
    return sk[1:], gap
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
for n, lab, c in (('TC_ctl_Cp', 'TC_ctl (X3 fl0.03, BNF 0.15)', 'k'), ('TC_b4f1_Cp', 'TC_b4f1 (BNF 0.6)', 'tab:orange'), ('NL_H01_C', 'NL_H01_C (BNF 0.6, Hg off)', 'tab:blue')):
    x, y = gap_skip(S2 / n); k, b = np.polyfit(x, y, 1)
    ax[0].scatter(x, y, s=10, c=c, alpha=0.6, label=f'{lab}: slope {k:.3f}, r {np.corrcoef(x, y)[0, 1]:.2f}')
ax[0].axhline(0, c='grey', lw=0.5); ax[0].set_xlabel('skipped soil-month fraction per yr, sum(1 - t0)')
ax[0].set_ylabel('AVLN budget gap from outputs (g N m$^{-2}$ yr$^{-1}$)'); ax[0].legend(fontsize=7.5); ax[0].set_title('(a) tr 1901-1975: the gap is the safety-net ORGN debit', fontsize=9.5)
L = [l for l in open(S2 / 'NC_ref_S/run.log') if l.startswith('GIVEUP_DIAG')]
import re
kv = [dict(re.findall(r'(\w+)=(\S+)', l)) for l in L]; lay = collections.Counter(int(d['layer']) for d in kv)
ratio = np.array([float(d['sum_rtnextract']) / max(1e-12, float(d['sum_avln_monthstart'])) for d in kv])
ax[1].hist(np.clip(ratio, 0, 4), bins=40, color='tab:red', alpha=0.8)
ax[1].axvline(1, c='k', ls='--', lw=1); ax[1].set_xlabel('month extraction (roots + moss) / month-start column AVLN (clip 4)')
ax[1].set_ylabel('give-up months (NC_ref sp 200)')
ax[1].set_title(f'(b) {len(kv)} give-ups, all negative AVLN\nby layer ' + ', '.join(f'{k}:{v}' for k, v in sorted(lay.items())), fontsize=8.5)
fig.tight_layout(); fig.savefig(F / 'hg_t2_fig63_ncycle_n0_safetynet.png', dpi=130); plt.close(fig)
D = json.load(open(T2 / 'dataNC/an_n1.json'))
A = ['ref', 'sompr2', 'sompr3', 'soma2', 'micb07', 'nmin40', 'knup05', 'g2']
lab = ['ref (X3)', 'kdcsompr x2', 'kdcsompr x3', 'kdcsoma x2', 'micbnup x0.7', 'nmincnsoil 40', 'knuptake x0.5', 'G2 retry']
P = [('NPP (g C m$^{-2}$ yr$^{-1}$; target 144.9, band 109-181)', lambda r: r['C']['NPP']),
     ('net N mineralisation (g N m$^{-2}$ yr$^{-1}$)', lambda r: r['N']['NETNMIN']),
     ('vascular N uptake (g N m$^{-2}$ yr$^{-1}$)', lambda r: r['N']['up_vasc']),
     ('MINEC (g C m$^{-2}$; target 44252)', lambda r: r['C']['MINEC']),
     ('SOM C:N (SOC / ORGN)', lambda r: r['N']['SOM_CN']),
     ('safety-net months skipped per yr (tr)', lambda r: r['tr_skip_per_yr'])]
fig, ax = plt.subplots(2, 3, figsize=(13, 6.8)); ax = ax.ravel()
for i, (t, f) in enumerate(P):
    v = [f(D[a]) for a in A]; col = ['k'] + ['tab:blue'] * 6 + ['tab:red']
    ax[i].bar(range(len(A)), v, color=col); ax[i].set_xticks(range(len(A))); ax[i].set_xticklabels(lab, rotation=55, ha='right', fontsize=7.5)
    ax[i].set_title(t, fontsize=9); ax[i].axhline(v[0], c='k', lw=0.6, ls=':')
ax[0].text(0.02, 0.92, 'all arms 37-43 vs target 145', transform=ax[0].transAxes, fontsize=8)
fig.suptitle('NCYCLE N1: continuation screen (sp 200 Hg on from the TC_ctl eq state + tr 75), Toolik proxy, tr 1946-1975, BNF 0.15', fontsize=10)
fig.tight_layout(); fig.savefig(F / 'hg_t2_fig64_ncycle_n1_screen.png', dpi=130); plt.close(fig); print('ok')
