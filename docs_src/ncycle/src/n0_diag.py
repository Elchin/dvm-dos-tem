#!/usr/bin/env python3
"""NCYCLE N0: summarise GIVEUP_DIAG lines (soil_giveup_diag 1) of a run.log: reason / pool / layer counts, and how often the month's
total root+moss extraction exceeded the month-start column AVLN (sum_rtnextract > sum_avln_monthstart). usage: n0_diag.py RUN.LOG"""
import sys, re, json, collections
L = [l for l in open(sys.argv[1]) if l.startswith('GIVEUP_DIAG')]
kv = [dict(re.findall(r'(\w+)=(\S+)', l)) for l in L]
c = lambda k: dict(collections.Counter(d.get(k) for d in kv).most_common(8))
ex = [float(d['sum_rtnextract']) > float(d['sum_avln_monthstart']) for d in kv if 'sum_rtnextract' in d]
lay_over = [float(d['rtnextract']) > float(d['avln_monthstart']) for d in kv if 'rtnextract' in d]
print(json.dumps({'n': len(kv), 'reason': c('reason'), 'pool': c('pool'), 'layer': c('layer'), 'month': c('month'),
  'frac_total_extraction_gt_column_avln': round(sum(ex) / max(1, len(ex)), 3), 'frac_layer_extraction_gt_layer_avln': round(sum(lay_over) / max(1, len(lay_over)), 3),
  'median_sum_rtnextract_over_sum_avln0': round(float(sorted(float(d['sum_rtnextract']) / max(1e-12, float(d['sum_avln_monthstart'])) for d in kv)[len(kv) // 2]), 3) if kv else None}))
