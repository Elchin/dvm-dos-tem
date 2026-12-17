#!/usr/bin/env python3
"""Sanity analysis for the initsoln change (CMT06 2206 -> 7564, CMT31 4138 -> 10209): n=1 pr100+eq1000 runs in
~/tem-dev/initcheck/sanity_20261216/{C06,C31}_{old,new}. Reads yearly eq ORGN and layer C (SOMRAWC+SOMA+SOMPR+SOMCR).
Writes data/initsoln_sanity.json and the figure."""
import json, os, numpy as np, netCDF4
B = os.path.expanduser('~/tem-dev/initcheck/sanity_20261216')
OUT = os.path.dirname(os.path.abspath(__file__))
def rd(run, v):
    a = netCDF4.Dataset(f'{B}/{run}/output/{v}_yearly_eq.nc').variables[v][:]
    m = ~np.ma.getmaskarray(a)[0, 0] if np.ma.isMaskedArray(a) else np.ones(a.shape[2:], bool)
    iy, ix = np.argwhere(np.asarray(m) & (np.abs(np.ma.filled(a[0, 0], 0)) < 1e30))[0]
    return np.asarray(a[:, :, iy, ix], dtype=float)
res = {}
for run, soln, cmt in [('C06_old', 2206, 6), ('C06_new', 7564, 6), ('C31_old', 4138, 31), ('C31_new', 10209, 31)]:
    N = rd(run, 'ORGN')
    C = sum(rd(run, v) for v in ('SOMRAWC', 'SOMA', 'SOMPR', 'SOMCR'))
    ok = (C[0] > 0)
    nl = int(ok.sum())
    def cn(t0, t1, sl):
        return float(C[t0:t1, sl].sum(1).mean() / N[t0:t1, sl].sum(1).mean())
    top = slice(0, 5); col = slice(0, 22)
    res[run] = dict(cmt=cmt, initsoln=soln, layers_with_C=nl,
        ORGN_total_y0=float(N[0].sum()), SOMC_total_y0=float(C[0].sum()),
        ORGN_top5_y0=float(N[0, top].sum()), SOMC_top5_y0=float(C[0, top].sum()),
        CN_col_y0=cn(0, 1, col), CN_col_decade1=cn(0, 10, col), CN_top5_decade1=cn(0, 10, top),
        CN_col_y100=cn(95, 105, col), CN_col_end=cn(990, 1000, col), CN_top5_end=cn(990, 1000, top),
        ORGN_total_end=float(N[990:1000].sum(1).mean()), ORGN_total_decade1=float(N[0:10].sum(1).mean()),
        CN_layer_y0=[round(float(C[0, i] / N[0, i]), 2) if N[0, i] > 0 else None for i in range(22)],
        CN_col_series=[float(C[t].sum() / N[t].sum()) for t in range(1000)],
        CN_top5_series=[float(C[t, top].sum() / N[t, top].sum()) for t in range(1000)])
os.makedirs(OUT + '/data', exist_ok=True)
json.dump(res, open(OUT + '/data/initsoln_sanity.json', 'w'))
for k, v in res.items():
    print(k, 'soln', v['initsoln'], 'ORGN y0 %.0f (top5 %.0f)' % (v['ORGN_total_y0'], v['ORGN_top5_y0']), 'SOMC y0 %.0f' % v['SOMC_total_y0'],
          'CN y0 col %.1f | decade1 col %.1f top5 %.1f | y100 %.1f | end col %.1f top5 %.1f' % (v['CN_col_y0'], v['CN_col_decade1'], v['CN_top5_decade1'], v['CN_col_y100'], v['CN_col_end'], v['CN_top5_end']),
          'ORGN end %.0f' % v['ORGN_total_end'])
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
x = np.arange(1000)
for j, (cmt, nm, lo, hi) in enumerate([(6, 'CMT06 wet sedge (Toolik cell)', 18.4, 37.1), (31, 'CMT31 boreal bog (Toolik forcing, CMT forced to 31)', 22, 29)]):
    a = ax[j]
    for tag, c, ls in [('old', 'tab:red', '-'), ('new', 'tab:blue', '-')]:
        r = res[f'C{cmt:02d}_{tag}']
        a.plot(x, r['CN_col_series'], color=c, ls=ls, label=f"{tag} initsoln {r['initsoln']}: column")
        a.plot(x, r['CN_top5_series'], color=c, ls=':', label=f"{tag}: top-5 layers")
    a.axhspan(lo, hi, color='g', alpha=0.15, label='literature band (table, doc sec 6)')
    a.set_xlabel('eq year'); a.set_ylabel('soil C:N (SOMC / ORGN)'); a.set_title(nm, fontsize=10); a.set_xscale('symlog', linthresh=10); a.legend(fontsize=7)
ax[2].bar([0, 1, 2, 3], [84.22, 24.56, 56.26, 22.81], color=['tab:red', 'tab:blue', 'tab:red', 'tab:blue'])
ax[2].set_xticks([0, 1, 2, 3]); ax[2].set_xticklabels(['CMT06\nold', 'CMT06\nnew', 'CMT31\nold', 'CMT31\nnew'])
for i, v in enumerate([84.22, 24.56, 56.26, 22.81]): ax[2].text(i, v + 1, '%.1f' % v, ha='center')
ax[2].axhline(40, color='k', ls='--', lw=0.8); ax[2].set_ylabel('start C:N (checker)'); ax[2].set_title('start C:N from cmt_bgcsoil.txt (limit 40)', fontsize=10)
plt.tight_layout(); plt.savefig(OUT + '/../../figures_hg_t2/hg_t2_fig_initsoln_apply_before_after.png', dpi=130)
print('fig ok')
