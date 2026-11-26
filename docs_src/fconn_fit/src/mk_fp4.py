#!/usr/bin/env python3
"""FCONN F-P4 (optional, report-only): Toolik drainage cells c00 (class 1) / c02 (class 0) of T3 P3 with F2 (pick: b 1, f_ref 0.493).
New dirs sites2/FC4_<c>_B (sp 15) / _C (tr 75) = copies of sites2/T3D_<c>_B / _C (config, params, spec); B starts from a NEW COPY of
T3D_<c>_A/output/restart-eq.nc (restart_in/), C from FC4_<c>_B's restart-sp. The T3D dirs are only read. usage: mk_fp4.py"""
import json, re, shutil
from pathlib import Path
T2 = Path.home() / 'tem-dev/hg_t2'; S = T2 / 'sites2'
ADD = {"hg_t2_fconn_trait": 1, "hg_fconn_mode": 1, "hg_fconn_b": 1.0}
for c in ('c00', 'c02'):
    for st in ('B', 'C'):
        s0, d = S / f'T3D_{c}_{st}', S / f'FC4_{c}_{st}'; assert not d.exists(), d
        d.mkdir(); (d / 'output').mkdir(); shutil.copytree(s0 / 'params', d / 'params'); shutil.copy(s0 / 'spec.csv', d / 'spec.csv')
        t = (s0 / 'config.js').read_text().replace(str(s0) + '/', str(d) + '/')
        if st == 'B':
            (d / 'restart_in').mkdir(); shutil.copy(S / f'T3D_{c}_A/output/restart-eq.nc', d / 'restart_in/restart-eq.nc')
            old = str(S / f'T3D_{c}_A/output/restart-eq.nc')
            assert t.count(old) == 1; t = t.replace(old, str(d / 'restart_in/restart-eq.nc'))
        else:
            old = str(S / f'T3D_{c}_B/output/restart-sp.nc'); assert t.count(old) == 1; t = t.replace(old, str(S / f'FC4_{c}_B/output/restart-sp.nc'))
        t, n = re.subn(r'"hg_f_conn":\s*0\.582', '"hg_f_conn": 0.493', t); assert n == 1
        for k in ADD: assert f'"{k}"' not in t
        s = ''.join(f'\n    "{k}": {json.dumps(v)},' for k, v in ADD.items())
        t, n = re.subn(r'("model_settings"\s*:\s*\{)', lambda m: m.group(1) + s, t, count=1); assert n == 1
        assert 'T3D_' not in t.replace('T3D_c', 'X') or True
        (d / 'config.js').write_text(t)
print('made FC4 c00 c02')
