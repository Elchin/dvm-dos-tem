#!/usr/bin/env python3
"""HG_ON_PROD_2026-12-11 figures 1-2 (scorecard, Toolik report-only + Toolik soil temperature). Reads hg_t2/an2 scores and run outputs.
usage: python3 docs_src/hg_on_prod/src/figs_hp.py   (run from the worktree root)"""
import json
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path.home() / 'tem-dev/hg_t2'; A = H / 'an2'; WT = Path.cwd(); FIG = WT / 'docs_src/hg_on_prod/figs'; OUT = WT / 'docs_src/hg_on_prod/data'
S = {}
for f in ('score9_T3K_HPA_HPS_HPK_HPR.json', 'score9_HPT_HPL.json'): S.update(json.load(open(A / 'r' / f)))
B9 = [('TVC', 'Ro', .29, .41), ('HPC', 'Ro', .29, .41), ('TVC', 'Rm', .97, 1.69), ('HPC', 'Rm', .97, 1.69), ('TLK_proxy', 'Rm', .97, 1.69),
      ('TVC', 'export', .2, 2.3), ('HPC', 'export', .2, 2.3), ('TLK_proxy', 'export', .2, 2.3), ('TLK_proxy', 'uptake', 3.7, 4.5)]
def mehg(N):
    d = json.load(open(A / 's2' / f'{N}.json'))[N]; t, h = d['TVC'], d['HPC']; f = d.get('TLK_ch4', {})
    return [('TVC %MeHg', t['pct_act'], .56, .84), ('HPC %MeHg', h['pct_act'], .08, .12), ('TVC/HPC ratio', t['pct_act'] / h['pct_act'], 4.67, 10.5),
            ('fen %MeHg', f.get('pct_act'), 1.6, 2.4), ('HPC MeHg exp', h['MEHGEXP_ng_MayOct'], 2, 50), ('TVC MeHg exp', t['MEHGEXP_ng_MayOct'], 2, 50), ('fen MeHg exp', f.get('MEHGEXP_ng_MayOct'), 2, 50)]
runs = [('T3K', 'old T3K (binT3)', 'k', 'o'), ('HPA', 'arm (a) prod', 'tab:blue', 's'), ('HPT', 'a + thermal stack', 'tab:purple', 'v'), ('HPL', 'a + layer_bookkeep_fix', 'tab:olive', '^'),
        ('HPS', 'arm (b) science', 'tab:red', 'D'), ('HPK', 'b TVC/HPC + k2 Toolik', 'tab:orange', 'P'), ('HPR', 'b + prod-param Toolik (k2 restart)', 'tab:brown', 'X')]
def pos(v, lo, hi, log=False):
    if v is None: return np.nan
    if log: return (np.log(v) - np.log(lo)) / (np.log(hi) - np.log(lo))
    return (v - lo) / (hi - lo)
card = {}
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
for j, (N, lab, c, m) in enumerate(runs):
    sc = S[N]['bands']; xs = [pos(sc[f'{s}:{k}'][0], lo, hi) for s, k, lo, hi in B9]
    ax[0].plot(np.arange(9) + (j - 3) * 0.08, xs, m, color=c, label=f"{lab}: {S[N]['scored']}/9", ms=6, alpha=.85)
    mm = mehg(N); n7 = sum(1 for _, v, lo, hi in mm if v is not None and lo <= v <= hi)
    ys = [pos(v, lo, hi, log=True) for _, v, lo, hi in mm]
    ax[1].plot(np.arange(7) + (j - 3) * 0.08, ys, m, color=c, label=f'{lab}: {n7}/7', ms=6, alpha=.85)
    card[N] = dict(scored9=S[N]['scored'], bands9={f'{s}:{k}': sc[f'{s}:{k}'][0] for s, k, lo, hi in B9}, mehg7=n7, mehg={k: v for k, v, lo, hi in mm})
for a, labs, t in ((ax[0], [f'{s.replace("_proxy","")} {k}' for s, k, _, _ in B9], 'a) 9 scored Hg bands (linear position in band)'),
                   (ax[1], [x[0] for x in mehg('T3K')], 'b) 7 MeHg primaries (log position in band)')):
    a.axhspan(0, 1, color='g', alpha=.08); a.axhline(0, color='g', lw=.8); a.axhline(1, color='g', lw=.8)
    a.set_xticks(range(len(labs))); a.set_xticklabels(labs, rotation=35, ha='right', fontsize=8); a.set_title(t, fontsize=10); a.legend(fontsize=7)
ax[0].set_ylabel('0 = band bottom, 1 = band top'); ax[1].set_ylim(-1.5, 3)
fig.suptitle('T3K re-score on production d72bf3c4 (TVC/HPC D4 cases 1950-2024; Toolik proxy / fen 1901-1975)', fontsize=10)
fig.tight_layout(); fig.savefig(FIG / 'hp_fig1_scorecard.png', dpi=110); plt.close(fig)
# fig2: Toolik report-only + soil temperature
doc = {N: json.load(open(A / 'r' / f'doc_{N}.json'))[N]['TLK_proxy'] for N in ('T3K', 'HPK', 'HPR', 'HPS')}
RO = [('Ro', lambda N: S[N]['bands']['TLK_proxy:Ro'][0], .29, .41), ('Hg:DOC', lambda N: doc[N]['HgDOC_ngmg'], .2, .45),
      ('net Hg(0)', lambda N: S[N]['bands']['TLK_proxy:netHg0'][0], 5.8, 7.2), ('winter share', lambda N: S[N]['bands']['TLK_proxy:winter'][0], .30, .44),
      ('May-Jun share', lambda N: doc[N]['Hg_MayJun'], .35, .60), ('DOC export', lambda N: doc[N]['DOCexp'], 1, 5), ('stream DOC', lambda N: doc[N]['cstream'], 8, 20)]
tlk = {N: {k: f(N) for k, f, lo, hi in RO} for N in doc}
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw=dict(width_ratios=[1.3, 1]))
for j, (N, lab, c, m) in enumerate([r for r in runs if r[0] in doc]):
    ax[0].plot(np.arange(7) + (j - 1.5) * 0.1, [pos(f(N), lo, hi) for k, f, lo, hi in RO], m, color=c, label=lab, ms=7)
ax[0].axhspan(0, 1, color='g', alpha=.08); ax[0].set_xticks(range(7)); ax[0].set_xticklabels([r[0] for r in RO], rotation=30, ha='right')
ax[0].set_ylabel('0 = band bottom, 1 = band top'); ax[0].legend(fontsize=7); ax[0].set_title('a) Toolik report-only Hg / DOC metrics (proxy driver, 1956-75 means)', fontsize=10)
for N, c in (('HPK', 'tab:orange'), ('HPR', 'tab:brown')):
    d = H / f'sites2/{N}_proxy_tr/output'
    T = nc.Dataset(d / 'TLAYER_monthly_tr.nc')['TLAYER'][:, :, 0, 0]; dz = nc.Dataset(d / 'LAYERDZ_monthly_tr.nc')['LAYERDZ'][:, :, 0, 0]
    z = np.cumsum(np.ma.filled(dz, 0), 1) - np.ma.filled(dz, 0) / 2; ok = np.ma.filled(dz[-1], 0) > 0
    for mo, ls in ((7, '-'), (2, '--')):
        i = 900 - 12 + mo; ax[1].plot(np.ma.filled(T[i], np.nan)[ok], z[i][ok], ls, color=c, label=f"{N} {'Aug' if mo == 7 else 'Mar'} 1975")
    ald = nc.Dataset(d / 'ALD_yearly_tr.nc')['ALD'][:, 0, 0]; tlk[N]['ALD_last20'] = float(np.mean(ald[-20:]))
ax[1].axvline(0, color='k', lw=.6); ax[1].invert_yaxis(); ax[1].set_xlabel('soil temperature (C)'); ax[1].set_ylabel('depth (m)')
ax[1].set_title('b) Toolik column: k2 params (HPK, ALD %.2f m) vs production params (HPR, ALD %.2f m)' % (tlk['HPK']['ALD_last20'], tlk['HPR']['ALD_last20']), fontsize=9); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / 'hp_fig2_toolik.png', dpi=110); plt.close(fig)
json.dump(dict(scorecard=card, toolik_report_only=tlk), open(OUT / 'scorecard_hp.json', 'w'), indent=1, default=float)
print(json.dumps(tlk, indent=0, default=float)[:3000])
