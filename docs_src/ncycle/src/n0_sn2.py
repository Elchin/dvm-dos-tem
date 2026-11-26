#!/usr/bin/env python3
"""NCYCLE N0: safety-net month statistics per run (events/yr, skipped month fraction/yr, by month). usage: n0_sn2.py DIR[,DIR..] [stage-prefix]"""
import sys, csv, json, collections
from pathlib import Path
pre = sys.argv[2] if len(sys.argv) > 2 else 'tr'
for d in sys.argv[1].split(','):
    p = Path(d) / 'output/integrator_safety_net.csv'
    if not p.exists(): print(json.dumps({'run': d, 'missing': True})); continue
    R = [r for r in csv.DictReader(open(p)) if r['stage'].startswith(pre)]
    yrs = sorted({int(r['year_index']) for r in R}); ny = (max(yrs) + 1) if yrs else 1
    bym = collections.Counter(int(r['month']) for r in R); sk = sum(1 - float(r['t0']) for r in R)
    print(json.dumps({'run': Path(d).name, 'stage': pre, 'n': len(R), 'years': ny, 'events_per_yr': round(len(R) / ny, 2),
                      'skipped_month_frac_per_yr': round(sk / ny, 3), 'by_month': dict(sorted(bym.items()))}))
