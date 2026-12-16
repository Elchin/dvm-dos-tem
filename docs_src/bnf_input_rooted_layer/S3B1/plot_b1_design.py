
import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
from pathlib import Path
HY = Path.home()/'tem-dev/recal_campaign/hybrid_20261213'; D = json.load(open(HY/'design_S3B1_CMT06.json'))
out = Path.home()/'tem-dev/bnf_layer/wt/docs/bnf_input_rooted_layer'; out.mkdir(parents=True, exist_ok=True)
K = ['kdcrawc_x', 'kdcsoma_x', 'kdcsompr_x', 'kdcsomcr_x', 's2df_x', 'd2mf_x', 'f', 'k']; R = D['ranges']
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[2.2, 1]))
col = dict(core='C0', oat='C2', aggr='C3', s2d='C4', lhs='0.6'); col['struct+nrev'] = 'C1'; col['struct+veg05'] = 'C5'
for m in D['members']:
    y = []
    for kk in K:
        lo, hi = R[kk.replace('_x', '')]; v = m[kk]
        y.append((np.log(v) - np.log(lo))/(np.log(hi) - np.log(lo)) if kk.replace('_x', '') in R['log_uniform'] else (v - lo)/(hi - lo))
    c = col.get(m['role'], 'k'); ax[0].plot(range(len(K)), y, '-o', color=c, lw=1.6 if m['role'] != 'lhs' else 0.8, ms=3, alpha=0.9)
    ax[0].annotate('%02d' % m['idx'], (len(K) - 1, y[-1]), fontsize=6, xytext=(3, 0), textcoords='offset points')
ax[0].set_xticks(range(len(K))); ax[0].set_xticklabels(['%s\n[%g-%g]' % (kk, *R[kk.replace('_x', '')]) for kk in K], fontsize=7)
ax[0].set_ylabel('position in range (log for rates/fractions)'); ax[0].set_title('S3B1_CMT06 design: 21 members (multipliers on S3L6_CMT06_09)', fontsize=9)
for r, c in col.items(): ax[0].plot([], [], color=c, label=r)
ax[0].legend(fontsize=7, ncol=4, loc='upper center', bbox_to_anchor=(0.5, -0.15))
# right: starting point = GEN_f05 vs targets (from step3_BNFG.json)
G = json.load(open(Path.home()/'tem-dev/bnf_layer/step3_BNFG.json')); rows = {r['run']: r for r in G['rows'] if r.get('status') == 'ok'}
S = ['SHLWC', 'DEEPC', 'MINEC', 'ORGN']; w = 0.2
for i, n in enumerate([x for x in ('GEN_f03', 'GEN_f05', 'GEN_f07', 'GEN_f05_k02') if x in rows]):
    ax[1].bar(np.arange(4) + (i - 1.5)*w, [rows[n]['soil']['rows'][s]['rel_err_pct'] for s in S], w, label=n)
ax[1].axhspan(-25, 25, color='g', alpha=0.15); ax[1].axhline(0, color='k', lw=0.6)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(S); ax[1].set_ylabel('% error vs target'); ax[1].set_title('starting point: routing on, soil levers of S3L6_09', fontsize=9); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(out/'fig3_S3B1_design.png', dpi=130); print('ok')
