#!/usr/bin/env python3
"""D5 default identity figure (2026-12-16): variables compared / differing per check. usage: from the worktree root."""
import re, json
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C = Path.home() / 'tem-dev/hg_on_prod/d6chk'; rows = []
for l in (C / 'summary.txt').read_text().splitlines():
    m = re.match(r'(\S+) vs (\S+): files (\d+) vars (\d+) diffs (\d+) (.*)', l)
    if m:
        d = int(m.group(5)) - (1 if 'total_runtime' in m.group(6) else 0)
        rows.append((m.group(1) + ' vs ' + m.group(2), int(m.group(4)), d))
    if l.startswith('SUMMARY'):
        s = eval(l.split('SUMMARY ', 1)[1].split(' not run')[0])
        for k, (f, nv, nd) in s.items(): rows.append(('HPA6 vs HPA ' + k, nv, nd))
fig, ax = plt.subplots(figsize=(10, 6)); y = range(len(rows))
ax.barh(list(y), [r[1] for r in rows], color='C0', label='variables compared')
ax.barh(list(y), [r[2] for r in rows], color='C3', label='variables differing (wall-clock runtime excluded)')
ax.set_yticks(list(y)); ax.set_yticklabels([r[0] for r in rows], fontsize=7); ax.legend(fontsize=8)
ax.set_title('D5 default (absent hg_t2_mehg_preset -> 2 with Hg + MeHg on): bitwise checks, binHPD6')
for i, r in enumerate(rows): ax.text(r[1] + 3, i, f'{r[2]} diff', va='center', fontsize=7)
fig.tight_layout(); fig.savefig('docs_src/hg_on_prod/figs/hp_fig9_d5_default_identity.png', dpi=110)
print(len(rows), 'rows', sum(r[2] for r in rows), 'diffs')
