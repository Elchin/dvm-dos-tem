#!/usr/bin/env python3
"""HG_ON_PROD_2026-12-16 figures 6-9: Toolik CMT06 thermal isolation (cal06), TVC / HPC re-spin under the new solver,
T3K scorecard on re-spun arm (b), W6 +8 C check. usage: python3 docs_src/hg_on_prod/src/figs_hp2.py (from the worktree root)"""
import json, re
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path.home() / 'tem-dev'; P = H / 'hg_on_prod'; F = Path('docs_src/hg_on_prod/figs'); D = Path('docs_src/hg_on_prod/data')
A = json.loads((P / 'cal06/an06.json').read_text())
# fig 6: ALD / T(1 m) / NPP vs snwdenmax for nfactor(w) curves (R protocol = from the frozen k2 restart, prod params copy)
def ov(a): o = A[a].get('ov', {}); return o.get('cmt_dimground.txt:snwdenmax', 135.995), o.get('cmt_envground.txt:nfactor(w)', 0.5288154)
grid = {}
for a, r in A.items():
    if 'err' in r or r.get('ald_5675') is None: continue
    if not (a.startswith('W') or a in ('R0', 'RN', 'RS', 'RNS')): continue
    if a.endswith('b') and a[:-1] in A and A[a[:-1]].get('ald_5675') is not None: continue
    s, n = ov(a); grid[(round(float(n), 3), float(s))] = r
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
for n in sorted({k[0] for k in grid}):
    xs = sorted(s for (nn, s) in grid if nn == n); rs = [grid[(n, s)] for s in xs]
    for i, key in enumerate(('ald_5675', 'T_1m_5675', 'npp_5675')):
        l, = ax[i].plot(xs, [r[key] for r in rs], 'o-', label=f'nfactor(w) {n}')
        if i == 0:
            for x, r in zip(xs, rs):
                if not r['pf_years_5675']: ax[0].plot(x, r[key], 'x', color='k', ms=10)
ax[0].axhspan(0.4, 0.6, color='g', alpha=0.15, label='Toolik / Imnavait MAT thaw depth (CALM, ~0.4-0.6 m)')
ax[0].set_ylabel('ALD 1956-75 (m)'); ax[0].set_yscale('log'); ax[0].set_title('a) thaw depth (x = no permafrost)')
ax[1].axhline(0, color='k', lw=0.8); ax[1].set_ylabel('T at 1 m, 1956-75 (C)'); ax[1].set_title('b) ground temperature at 1 m')
ax[2].axhspan(109, 181, color='g', alpha=0.15, label='CMT06 NPP band'); ax[2].axhline(144.9, color='g', lw=0.8)
ax[2].set_ylabel('NPP 1956-75 (g C/m2/yr)'); ax[2].set_title('c) NPP')
for a_ in ax:
    a_.set_xlabel('snwdenmax (kg/m3)'); a_.axvline(135.995, color='r', ls=':', lw=1); a_.axvline(300, color='b', ls='--', lw=1)
ax[0].legend(fontsize=7); ax[2].legend(fontsize=7)
fig.suptitle('Toolik CMT06 on production parameters (COPIES): snwdenmax x nfactor(w); red dotted = production, blue dashed = proposal P1 (300, 0.8)', fontsize=10)
fig.tight_layout(); fig.savefig(F / 'hp_fig6_cmt06_thermal.png', dpi=110); plt.close(fig)
# fig 7: re-spin drift + scorecard
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
for c, col in (('TVC_Warming_nfeed', 'C0'), ('HPC_Warming_nfeed', 'C1')):
    s = json.loads((P / f'respin/{c}/drift.json').read_text())['segments']
    y = [r['years'] for r in s]; ax[0].plot(y, [r['soilc'] / s[0]['soilc'] for r in s], '-', color=col, label=c[:3] + ' soil C / start')
    ax[0].plot(y, [r['orgc'] / s[0]['orgc'] for r in s], '--', color=col, label=c[:3] + ' organic C / start')
    ax[1].plot(y[1:], [r['ald_last5'] for r in s[1:]], '-o', ms=3, color=col, label=c[:3])
ax[0].set_xlabel('re-spin years (20-yr sc segments, 1950-69 forcing)'); ax[0].legend(fontsize=7); ax[0].set_title('a) carbon drift under thermal_solver 1')
ax[1].set_xlabel('re-spin years'); ax[1].set_ylabel('ALD, last 5 yr of segment (m)'); ax[1].legend(fontsize=7); ax[1].set_title('b) thaw depth during re-spin')
txt = (P / 'logs/mehg7_c5.txt').read_text()
def g(set_, key):
    m = re.search(set_ + r': primary.*?' + re.escape(key) + r' ([0-9.]+)', txt); return float(m.group(1)) if m else np.nan
mets = [('TVC %MeHg', 0.56, 0.84), ('HPC %MeHg', 0.08, 0.12), ('ratio', 4.67, 10.5), ('fen %MeHg', 1.6, 2.4)]
sets = ['T3K', 'HPS', 'HPX', 'HPQ']
for j, (k, lo, hi) in enumerate(mets):
    vals = [g(s_, k) for s_ in sets]; norm = [(v - lo) / (hi - lo) for v in vals]
    ax[2].scatter(np.arange(4) + j * 0.12 - 0.18, norm, label=k, s=30)
ax[2].axhspan(0, 1, color='g', alpha=0.12); ax[2].set_xticks(range(4)); ax[2].set_xticklabels(['old T3K', 'arm b old restart (HPS)', 'arm b re-spun (HPX)', 'HPX + prod CMT06 P1 Toolik (HPQ)'], fontsize=7, rotation=10)
ax[2].set_ylabel('position in band (0 = low edge, 1 = high edge)'); ax[2].set_yscale('symlog', linthresh=1); ax[2].legend(fontsize=7); ax[2].set_title('c) MeHg primaries, T3K unrefitted')
fig.tight_layout(); fig.savefig(F / 'hp_fig7_respin_score.png', dpi=110); plt.close(fig)
# fig 8: W6
W = json.loads((P / 'logs/w6_an.json').read_text())
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); bases = [b for b in ('T3K', 'HPS', 'HPX', 'HPQ') if b in W]
for i, v in enumerate(('HG_EXPORT_last20', 'HG_EVASION_last20', 'MEHGPROD_last20')):
    for j, site in enumerate(('TVC', 'HPC', 'TLK_ch4')):
        xs, ys = [], []
        for k, b in enumerate(bases):
            c, w = W[b].get(site + '_ctl', {}).get(v), W[b].get(site + '_w8', {}).get(v)
            if c and w: xs.append(k); ys.append(w / c)
        ax[i].plot(np.array(xs) + 0.1 * (j - 1), ys, 'o', ms=8, label=site)
    ax[i].axhline(1, color='k', lw=0.8); ax[i].set_xticks(range(len(bases))); ax[i].set_xticklabels(bases); ax[i].set_title(v.replace('_last20', '') + ': w8 / ctl (last 20 yr)')
    ax[i].legend(fontsize=7)
fig.suptitle('W6: +8 C linear ramp vs present-day control, 75 yr from the 2024 (TVC / HPC) or 1975 (Toolik fen) state', fontsize=10)
fig.tight_layout(); fig.savefig(F / 'hp_fig8_w6.png', dpi=110); plt.close(fig)
print('figs ok')
