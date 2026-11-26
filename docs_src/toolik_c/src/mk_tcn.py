#!/usr/bin/env python3
"""TOOLIK_N run dirs (new dirs only; originals only read).
  nf0 NAME            : after mk_tcc.py NAME ctl '{}' HG made TC_NAME_{A,Bp,Cp}: set stage_settings nfeed true -> false in eq / sp /
                        tr / sc of those three NEW configs (N-unlimited diagnostic, same spin-up path; asserted 4 per config).
  spc NAME PSET [SRC] : TC_NAME_S = sp 200 continuation (Hg off, yearly C/N outputs on in sp) from a NEW COPY of
                        sites2/TC_<SRC>_A/output/restart-eq.nc (SRC default b4f1), config / spec of TC_<SRC>_A, params of params_tc/PSET.
usage: mk_tcn.py nf0 NAME | mk_tcn.py spc NAME PSET [SRC]"""
import re, shutil, sys
from pathlib import Path
T2 = Path.home() / 'tem-dev/hg_t2'; S = T2 / 'sites2'
mode, name = sys.argv[1], sys.argv[2]
if mode == 'nf0':
    for st in ('A', 'Bp', 'Cp'):
        p = S / f'TC_{name}_{st}/config.js'; t = p.read_text()
        a = t.index('"stage_settings"'); blk = t[a:]; n = blk.count('"nfeed": true'); assert n == 4, (st, n)
        p.write_text(t[:a] + blk.replace('"nfeed": true', '"nfeed": false'))
    print('nf0', name)
elif mode == 'spc':
    pset = sys.argv[3]; src = S / f'TC_{sys.argv[4] if len(sys.argv) > 4 else "b4f1"}_A'; d = S / f'TC_{name}_S'
    P = T2 / 'params_tc' / pset; assert P.is_dir() and not d.exists(), (P, d)
    d.mkdir(); (d / 'output').mkdir(); (d / 'restart_in').mkdir(); shutil.copytree(P, d / 'params'); shutil.copy(src / 'spec.csv', d / 'spec.csv')
    shutil.copy(src / 'output/restart-eq.nc', d / 'restart_in/restart-eq.nc')   # new copy
    t = (src / 'config.js').read_text().replace(str(src) + '/', str(d) + '/'); assert str(src) not in t
    t, n = re.subn(r'"restart_from":\s*""', f'"restart_from": "{d}/restart_in/restart-eq.nc"', t); assert n == 1
    t, n = re.subn(r'"output_nc_sp":\s*0', '"output_nc_sp": 1', t); assert n == 1
    (d / 'config.js').write_text(t); print('spc', name, pset, src.name)
