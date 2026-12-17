#!/usr/bin/env python3
"""hp_fig10: (a) HPC Ro per candidate vs 0.29-0.41 band; (b) TVC organic C / organic thickness over the 5800-yr continuation, with the two scored states."""
import json, ast
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path.home() / 'tem-dev/hg_on_prod'
rows = json.load(open(H / 'logs/hpc_cands.json'))
D = [ast.literal_eval(l[l.index('{'):]) for l in open(H / 'logs/respin_TVC_c3.log') if l[:1].isdigit() and '{' in l]
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
a = ax[0]; a.axhspan(.29, .41, color='g', alpha=.18, label='band 0.29-0.41')
cols = ['k' if r['n'] == 'HPX' else ('C0' if r['n'].startswith('HC') else 'C1') for r in rows]
a.bar(range(len(rows)), [r['Ro_HPC'] for r in rows], color=cols); a.set_xticks(range(len(rows))); a.set_xticklabels([r['n'] for r in rows], rotation=60, fontsize=8)
a.set_ylim(0, .45); a.set_ylabel('HPC organic-layer Hg:C (Ro), 2005-24'); a.legend(fontsize=8)
a.set_title('HPC Ro: baseline (black), carbon/thermal candidates (blue), Hg-key candidates (orange)', fontsize=9)
b = ax[1]; y = [d['years'] for d in D]
b.plot(y, [d['soilc'] / 1e3 for d in D], label='soil C (kg C/m2 x 1e3 = Mg/ha-scale units of the log)'); b.plot(y, [d['orgc'] / 1e3 for d in D], label='organic-horizon C')
b.set_xlabel('model year of the continuation'); b.set_ylabel('C pool (x1e3, log units)'); b2 = b.twinx(); b2.plot(y, [d['org_thick'] for d in D], 'r', label='organic thickness (m)'); b2.set_ylabel('organic thickness (m)', color='r')
for yr, t in [(1600, 'HPX-era state'), (4960, 'TVCL scored state')]: b.axvline(yr, color='gray', ls=':'); b.text(yr, b.get_ylim()[0] + 2, t, rotation=90, fontsize=8)
b.legend(fontsize=8, loc='upper left'); b.set_title('TVC long run: pools still growing at year 5800', fontsize=9)
fig.tight_layout(); fig.savefig('docs_src/hg_on_prod/figs/hp_fig10_hpc_ro_tvc_long.png', dpi=110); print('ok')
