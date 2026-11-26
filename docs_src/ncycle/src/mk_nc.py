#!/usr/bin/env python3
"""NCYCLE N1 continuation arms (new dirs only). From the TC control chain configs (TC_ctl_Bp = T3K Hg ms sp, TC_ctl_Cp = tr):
  NC_NAME_S : sp 200 (Hg on as TC_ctl_Bp, yearly sp outputs on) from a NEW COPY of TC_ctl_A/output/restart-eq.nc
  NC_NAME_C : tr 75 (= TC_ctl_Cp) from a NEW COPY of NC_NAME_S/output/restart-sp.nc (copied by runNC.sh after S ends)
params = params_tc/PSET (copies made by src/toolik_c/mkparams_tc.py); OV = model_settings overlay (JSON, added/replaced).
The originals are only read. usage: mk_nc.py NAME PSET 'OV json'"""
import json, shutil, sys
from pathlib import Path
T2 = Path.home() / 'tem-dev/hg_t2'; S2 = T2 / 'sites2'
name, pset, ov = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
P = T2 / 'params_tc' / pset; assert P.is_dir(), P
for st, src in (('S', 'TC_ctl_Bp'), ('C', 'TC_ctl_Cp')):
    d = S2 / f'NC_{name}_{st}'; assert not d.exists(), d
    s0 = S2 / src; c = json.load(open(s0 / 'config.js')); io = c['IO']
    d.mkdir(); (d / 'output').mkdir(); (d / 'restart_in').mkdir(); shutil.copytree(P, d / 'params'); shutil.copy2(s0 / 'spec.csv', d / 'spec.csv')
    rn = 'restart-eq.nc' if st == 'S' else 'restart-sp.nc'
    io['parameter_dir'] = f'{d}/params/'; io['output_dir'] = f'{d}/output/'; io['output_spec_file'] = f'{d}/spec.csv'
    io['restart_from'] = f'{d}/restart_in/{rn}'
    if st == 'S':
        io['output_nc_sp'] = 1; shutil.copy2(S2 / 'TC_ctl_A/output/restart-eq.nc', d / 'restart_in' / rn)   # new copy
    for k, v in ov.items(): c['model_settings'][k] = v
    t = json.dumps(c, indent=2); assert str(s0) + '/' not in t, 'stale path'
    (d / 'config.js').write_text(t)
print('made', name, pset, ov)
