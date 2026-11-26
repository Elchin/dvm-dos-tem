"""TOOLIK_C figures fig55 (C levers vs targets + gates) and fig56 (Toolik Hg items + MeHg 7/7) from VM json copies."""
import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
D = 'data/'; g1 = json.load(open(D+'gates_P1.json')); g2 = json.load(open(D+'gates_P2p.json')); cs = json.load(open(D+'cstats_P2.json'))
G = {**g1, **{k: v for k, v in g2.items() if k != 'ctl'}}
sets = ['ctl', 'bnf2', 'bnf4', 'micb05', 'fnl01', 'sompr03', 'b2f1', 'b4f1']
lab = ['ctl\n(X3 fl0.03)', 'bnf_asym\n0.30', 'bnf_asym\n0.60', 'micbnup\nx0.5', 'fnloss\n0.01', 'kdcsompr\nx0.3', 'b2f1\n0.30+0.01', 'b4f1\n0.60+0.01']
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={'width_ratios': [1.5, 1, 1]})
x = np.arange(len(sets)); w = 0.2
for i, (k, t, c) in enumerate([('NPP', 144.9, 'C2'), ('GPP', 165.1, 'C1'), ('VEGC', 276.0, 'C4'), ('MINEC', 44252, 'C7')]):
    ax[0].bar(x + (i - 1.5) * w, [G[s]['C'][k] / t for s in sets], w, color=c, label=f'{k} / target ({t:g})')
ax[0].axhspan(109/144.9, 181/144.9, color='C2', alpha=.12, label='NPP band 109-181 (C2)'); ax[0].axhline(1, c='k', lw=.8)
for i, s in enumerate(sets):
    f = [k for k, v in G[s]['gates'].items() if not v and k != 'cn']
    ax[0].text(i, 2.65, 'PASS' if not f else 'FAIL\n' + '\n'.join(f), ha='center', va='top', fontsize=7, color='g' if not f else 'r')
ax[0].set_xticks(x, lab, fontsize=7.5); ax[0].set_ylim(0, 2.7); ax[0].set_ylabel('model / CMT06 target (1946-75 mean, proxy driver)')
ax[0].legend(fontsize=7, loc='center left'); ax[0].set_title('a) P1 one-lever screen + P2 combinations (fresh pr100+eq1000)\nkit gates (cn: baseline DOC/CH4 accounting, excluded)', fontsize=9)
ax[1].bar(x, [G[s]['N_drift_pct_cent'] for s in sets], color=['g' if G[s]['N_drift_pct_cent'] <= .5 else 'r' for s in sets])
ax[1].axhline(.5, c='k', ls='--', lw=.8); ax[1].axhline(-.5, c='k', ls='--', lw=.8); ax[1].set_ylim(-1, 1.5)
ax[1].text(3, 1.4, 'micb05: -23.9', ha='center', fontsize=7, color='r')
ax[1].set_xticks(x, lab, fontsize=6.5); ax[1].set_ylabel('N drift, % / century (gate |x| <= 0.5)'); ax[1].set_title('b) n_drift gate and J_T_est (text)', fontsize=9)
for i, s in enumerate(sets): ax[1].text(i, -0.9, f"{G[s]['J_T_est']:.3f}", ha='center', fontsize=7, rotation=90)
bs = [('ctl', 'T3K (k2 restart)'), ('b2f1', 'b2f1'), ('b4f1', 'b4f1')]
for j, (s, l) in enumerate(bs):
    a = cs[f'{s}_p']['NPP'] if s != 'ctl' else cs['T3K_p']['NPP']; b = cs[f'{s}k_p']['NPP'] if s != 'ctl' else cs['T3K_p']['NPP']
    fr = cs[f'{s}_p']['NPP']
    ax[2].bar(j - .2, fr, .4, color='C0', label='fresh spin-up' if j == 0 else None)
    ax[2].bar(j + .2, b, .4, color='C3', label='k2 restart copy (+sp15+tr75)' if j == 0 else None)
ax[2].axhspan(109, 181, color='C2', alpha=.12); ax[2].set_xticks(range(3), ['ctl (k2 = T3K)', 'b2f1', 'b4f1']); ax[2].set_ylim(0, 190)
ax[2].set_ylabel('NPP g C/m2/yr, 1946-75'); ax[2].legend(fontsize=7); ax[2].set_title('c) bistability / start-state check', fontsize=9)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig55_toolik_c_levers.png', dpi=130)
H = json.load(open(D+'hg_P3_summary.json')); S = {s: json.load(open(D+f'score9_TCK_{s}.json'))[f'TCK_{s}'] for s in H}
ss = ['ref', 'ctl', 'b2f1', 'b2f1k', 'b4f1', 'b4f1k']; ll = ['T3K', 'ctl fresh', 'b2f1', 'b2f1 k2', 'b4f1', 'b4f1 k2']
items = [('Ro', lambda s: S[s]['bands']['TLK_proxy:Ro'][0], (.29, .41)), ('Hg:DOC ng/mg', lambda s: S[s]['bands']['TLK_proxy:HgDOC'][0], (.2, .45)),
         ('net Hg(0) uptake (T3K units)', lambda s: S[s]['bands']['TLK_proxy:netHg0'][0], (5.8, 7.2)), ('DOC export g C/m2/yr', lambda s: H[s]['TLK_proxy']['DOCexp'], (1, 5)),
         ('stream DOC mg/L', lambda s: H[s]['TLK_proxy']['cstream'], (8, 20)), ('fen %MeHg', lambda s: H[s]['crit']['fen %MeHg'], (1.6, 2.4)),
         ('TLK fen MeHg exp ng/m2 MayOct', lambda s: H[s]['crit']['TLK fen exp'], (2, 50))]
fig, ax = plt.subplots(1, len(items), figsize=(18, 4.2))
for a, (n, f, b) in zip(ax, items):
    v = [f(s) for s in ss]; a.bar(range(len(ss)), v, color=['0.5', 'C0', 'C2', 'C2', 'C1', 'C1'], hatch=None)
    a.axhspan(*b, color='g', alpha=.15); a.set_xticks(range(len(ss)), ll, rotation=60, fontsize=7); a.set_title(n, fontsize=8.5)
ax[0].set_ylabel('Toolik proxy (fen for MeHg)')
fig.suptitle('TOOLIK_C P3 Hg re-score (T3K ms, no refit): 9/9 scored bands in all; MeHg 7/7: ' + ', '.join(f"{l} {H[s]['mehg7']}" for s, l in zip(ss, ll)) + '   (green = band; first 5 panels report-only)', fontsize=9)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig56_toolik_c_hg.png', dpi=130); print('ok')
