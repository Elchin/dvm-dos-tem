"""FCONN F-P1..P4 figures: fig55 -> named hg_t2_fig57_fconn_fit.png (fit, b scan, LOSO verification) and hg_t2_fig58_fconn_w6.png."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'data2/an2/'
def dg(n): return json.load(open(D + ('fconn/fconn_diag_T3K.json' if n == 'T3K' else f'fconn/diag_{n}.json')))
def sc(n): k = 'TCK_ref' if n == 'T3K' else n; return json.load(open(D + f'r/score9_{k}.json'))[k]['bands']
def mh(n): k = 'TCK_ref' if n == 'T3K' else n; return json.load(open(D + (f'toolik_c/mehg7_{k}.json' if n == 'T3K' else f'fconn/mehg7_{k}.json')))
R = [('T3K', 'T3K (b 0, f 0.582)', '0.5'), ('FC1', 'b 1, f_ref 0.582', 'C1'), ('FC1R', 'b 1, f_ref 0.493 (pick)', 'C2'),
     ('FCH', 'b 0.5, f_ref 0.502', 'C0'), ('FCLW', 'b 1, f_ref 0.533 (LOSO-worst)', 'C3')]
fig, ax = plt.subplots(1, 4, figsize=(19, 4.6)); w = 0.16
S = ['TVC', 'HPC', 'TLK_proxy', 'TLK_ch4']
for i, (n, l, c) in enumerate(R):
    d = dg(n); ax[0].bar(np.arange(4) + (i - 2) * w, [d[s]['THg_export'] for s in S], w, color=c, label=l)
    m = mh(n)['crit']; ax[1].bar(np.arange(3) + (i - 2) * w, [m['TVC exp MayOct'][0], m['HPC exp MayOct'][0], m['TLK fen exp'][0]], w, color=c)
    b = sc(n); ax[2].bar(np.arange(3) + (i - 2) * w, [b['TVC:MayJun'][0], b['HPC:MayJun'][0], b['TLK_proxy:MayJun'][0]], w, color=c)
ax[0].set_xticks(range(4), ['TVC', 'HPC', 'Toolik proxy', 'Toolik fen']); ax[0].set_ylabel('THg export ug/m2/yr (band 0.2-2.3)'); ax[0].legend(fontsize=7)
ax[0].set_title('a) THg export (last 20 yr); T3K = fit target', fontsize=9)
ax[1].axhline(50, c='r', ls='--', lw=.8); ax[1].set_xticks(range(3), ['TVC', 'HPC', 'Toolik fen']); ax[1].set_ylabel('MeHg export May-Oct ng/m2 (band 2-50)')
ax[1].set_title('b) MeHg export: LOSO-worst f_ref breaks fen 50', fontsize=9)
ax[2].axhspan(.35, .60, color='g', alpha=.12); ax[2].set_xticks(range(3), ['TVC', 'HPC', 'Toolik proxy (r-o)']); ax[2].set_ylabel('THg export May-Jun share (goal 0.35-0.60)')
ax[2].set_title('c) freshet share (reported)', fontsize=9)
d = dg('FC1R'); mo = np.arange(1, 13)
for s, c in zip(S, ['C0', 'C1', 'C2', 'C3']): ax[3].plot(mo, d[s]['f_clim'], 'o-', c=c, label=s, ms=3)
ax[3].axhline(0.582, c='k', ls=':', label='T3K constant 0.582'); ax[3].set_xticks(mo); ax[3].set_ylim(0, 1)
ax[3].set_ylabel('f_conn of the month (pick)'); ax[3].legend(fontsize=7); ax[3].set_title('d) seasonal f_conn, pick (b 1, f_ref 0.493)', fontsize=9)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig57_fconn_fit.png', dpi=130)
W = json.load(open(D + 'fconn/w6_FC1R_T3K.json')); F4 = {n: json.load(open(D + f'fconn/fp4_tc_{n}.json')) for n in ('T3D', 'FC4')}
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); ss = [('TVC', 'TVC'), ('HPC', 'HPC'), ('TLK_ch4', 'Toolik fen')]
for j, (n, c, l) in enumerate([('T3K', '0.5', 'T3K constant f'), ('FC1R', 'C2', 'F2 pick')]):
    r = [W[n][f'{s}_w8']['HG_EXPORT_last20'] / W[n][f'{s}_ctl']['HG_EXPORT_last20'] for s, _ in ss]
    ax[0].bar(np.arange(3) + (j - .5) * .35, r, .35, color=c, label=l)
    for k, v in enumerate(r): ax[0].text(k + (j - .5) * .35, v + .03, f'{v:.2f}', ha='center', fontsize=7)
    ax[1].bar(np.arange(3) + (j - .5) * .35, [W[n][f'{s}_w8']['HG_EXPORT_last20'] for s, _ in ss], .35, color=c, label=l + ' w8')
    ax[1].bar(np.arange(3) + (j - .5) * .35, [W[n][f'{s}_ctl']['HG_EXPORT_last20'] for s, _ in ss], .12, color='k', alpha=.5, label=('ctl' if j == 0 else None))
ax[0].axhline(1, c='k', lw=.8); ax[0].set_xticks(range(3), [l for _, l in ss]); ax[0].set_ylabel('THg export w8 / ctl (last 20 yr)'); ax[0].legend(fontsize=8)
ax[0].set_title('a) W6 +8 C: export response', fontsize=9); ax[1].set_xticks(range(3), [l for _, l in ss]); ax[1].set_ylabel('THg export ug/m2/yr, last 20 yr')
ax[1].legend(fontsize=7); ax[1].set_title('b) W6 export, w8 (bars) and ctl (thin)', fontsize=9)
for j, (n, c, l) in enumerate([('T3D', '0.5', 'T3K constant f'), ('FC4', 'C2', 'F2 pick')]):
    ax[2].bar(np.arange(2) + (j - .5) * .35, [F4[n][k]['MEHGEXP_ng_MayOct'] for k in ('c00_pd', 'c02_wd')], .35, color=c, label=l)
ax[2].axhline(50, c='r', ls='--', lw=.8); ax[2].set_xticks(range(2), ['c00 poorly drained', 'c02 well drained']); ax[2].set_ylabel('fen MeHg export May-Oct ng/m2')
ax[2].legend(fontsize=8); ax[2].set_title('c) F-P4 Toolik drainage cells (fresh-spin T3D restarts, copies)', fontsize=9)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig58_fconn_w6.png', dpi=130); print('ok')
