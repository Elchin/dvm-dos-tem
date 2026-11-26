"""TOOLIK_N figures: fig59 (N-unlimited, N budget split, fnloss sweep) and fig60 (sp 200 series)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'dataN/'; A = json.load(open(D + 'tcn_an.json')); NB = json.load(open(D + 'nbudget.json'))
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
k = [('GPP', 288.7, 'GPP vs GPPAllIgnoringN 288.7'), ('NPP', 144.9, 'NPP vs NPPAll 144.9'), ('VEGC', 276.0, 'VEGC vs 276')]
for j, (s, c, l) in enumerate([('ctl', '0.5', 'X3 fl0.03 (nfeed on)'), ('nf0', 'C2', 'nfeed off (N-unlimited)'), ('b4f30', 'C1', 'bnf 0.6 + fnloss 0.3')]):
    v = [A[s]['tr'][q] / t for q, t, _ in k]; ax[0].bar(np.arange(3) + (j - 1) * .27, v, .27, color=c, label=l)
    for i, x in enumerate(v): ax[0].text(i + (j - 1) * .27, x + .03, f"{A[s]['tr'][k[i][0]]:.0f}", ha='center', fontsize=7)
ax[0].axhline(1, c='k', lw=.8); ax[0].set_xticks(range(3), [l for *_, l in k], fontsize=7.5); ax[0].set_ylabel('model / CMT06 target (tr 1946-75, proxy)')
ax[0].legend(fontsize=7); ax[0].set_title('a) N-unlimited diagnostic: N is the limiter', fontsize=9)
S = ['ctl', 'b2f1', 'b4f1']; e = [NB[s]['eq_last100'] for s in S]; x = np.arange(3)
ax[1].bar(x - .2, [o['NINPUT'] for o in e], .4, color='C0', label='input: BNF to AVLN (no N deposition in the model)')
ax[1].bar(x + .2, [o['NLOST'] for o in e], .4, color='C3', label='loss: AVLN leaching (no gas / organic N loss)')
ax[1].bar(x + .2, [o['dORGN'] for o in e], .4, bottom=[o['NLOST'] for o in e], color='C5', label='storage: d ORGN / dt')
ax[1].bar(x + .2, [o['dVEGNTOT'] + o['dAVLN'] for o in e], .4, bottom=[o['NLOST'] + o['dORGN'] for o in e], color='C2', label='storage: d (veg N + AVLN) / dt')
ax[1].set_xticks(x, ['ctl (bnf 0.15)', 'b2f1 (0.30)', 'b4f1 (0.60)']); ax[1].set_ylabel('g N/m2/yr (eq last 100 yr)'); ax[1].legend(fontsize=6.5)
ax[1].set_title('b) N budget: the surplus all goes to soil organic N', fontsize=9)
fl = [0.01, 0.1, 0.2, 0.3]; ss = ['s01', 's10', 's20', 's30']
ax[2].plot(fl, [A[s]['loss_frac_last20'] for s in ss], 'o-', c='C3', label='NLOST / NINPUT (last 20 yr)')
a2 = ax[2].twinx(); a2.plot(fl, [A[s]['drift_pct_cent_200'] for s in ss], 's-', c='C0', label='N drift %/century (sp 200)')
a2.axhline(.5, c='C0', ls='--', lw=.8); a2.set_ylabel('N drift %/century (gate 0.5)', color='C0'); a2.set_ylim(0, 1.5)
a2.plot([0.3], [json.load(open(D + 'gates_N1.json'))['b4f30']['N_drift_pct_cent']], 'D', c='C1', label='fresh b4f30 gate drift')
ax[2].set_ylim(0, 1); ax[2].set_xlabel('fnloss (bnf_asym 0.6)'); ax[2].set_ylabel('loss fraction', color='C3')
h1, l1 = ax[2].get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); ax[2].legend(h1 + h2, l1 + l2, fontsize=7, loc='lower right')
ax[2].set_title('c) high leaching: losses saturate at ~74 %, drift stays > 0.5', fontsize=9)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig59_toolik_n.png', dpi=130)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for s, f in zip(ss, fl):
    ax[0].plot(A[s]['Ntot_series'], label=f'fnloss {f}'); ax[1].plot(A[s]['NLOST_series'], label=f'fnloss {f}'); ax[2].plot(A[s]['NPP_series'], label=f'fnloss {f}')
ax[0].set_ylabel('total N g/m2'); ax[1].set_ylabel('NLOST g N/m2/yr (input 0.6)'); ax[2].set_ylabel('NPP g C/m2/yr')
for a, t in zip(ax, ['a) total N', 'b) leaching', 'c) NPP']): a.set_xlabel('sp year (from the b4f1 eq state, bnf 0.6)'); a.set_title(t, fontsize=9); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig('figs/hg_t2_fig60_toolik_n_sp200.png', dpi=130); print('ok')
