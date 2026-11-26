#!/usr/bin/env python3
"""TOOLIK_C site sets (new dirs only). From the k2 config (proxy: wetland off, = the kit calibration config; fen: ch4
config, wetland on), with the params of params_tc/PSET and model_settings overlay OV (existing keys replaced in place):
  fresh start: TC_NAME_A  pr 100 + eq 1000 (Hg off; eq yearly C/N outputs on for the N-drift gate), TC_NAME_Bp sp 15
  (T3K Hg ms) from A's restart-eq, TC_NAME_Cp tr 75 from Bp's restart-sp; --fen also TC_NAME_Bf / TC_NAME_Cf from the same A.
  --k2start: no A; TC_NAME_Bp/f start from a NEW COPY of the k2 restart-sp (bistability check). The originals are only read.
usage: mk_tcc.py NAME PSET 'OV json' 'HG ms json' [--fen] [--k2start] [--fenonly]"""
import json, re, shutil, sys
from pathlib import Path
T1 = Path.home() / 'tem-dev/hg_t1/sites'; T2 = Path.home() / 'tem-dev/hg_t2'
name, pset, ov, hg = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), json.loads(sys.argv[4])
fen, k2 = '--fen' in sys.argv, '--k2start' in sys.argv
fenonly = '--fenonly' in sys.argv   # fen B/C only, from the EXISTING TC_NAME_A restart-eq (e.g. the fresh control)
P = T2 / 'params_tc' / pset; assert P.is_dir(), P
SPEC_HG = T2 / 'sites2/T3K_proxy_tr/spec.csv'
def ins(t, add):
    s = ''.join(f'\n    "{k}": {json.dumps(v)},' for k, v in add.items())
    t, n = re.subn(r'("model_settings"\s*:\s*\{)', lambda m: m.group(1) + s, t, count=1); assert n == 1; return t
def setms(t, k, v):
    t2, n = re.subn(r'("' + re.escape(k) + r'"\s*:\s*)[^,\n}]+', lambda m: m.group(1) + json.dumps(v), t)
    assert n == 1, (k, n); return t2
def specA():
    L = (T1 / 'toolik_proxy_k2/spec.csv').read_text().split('\n'); out = [L[0]]
    keep = ['AVLN', 'DEADN', 'DWDN', 'NINPUT', 'NLOST', 'NPP', 'ORGN', 'VEGC', 'VEGNTOT', 'SHLWC', 'DEEPC', 'MINEC', 'GPP', 'LAI', 'NETNMIN']
    for l in L[1:]:
        f = l.split(',')
        if f[0] in keep: f[3] = 'y'; f[4] = ''; f[6] = '' if f[6] == 'p' else f[6]; out.append(','.join(f))
    assert len(out) == len(keep) + 1, out; return '\n'.join(out) + '\n'
kinds = [('p', 'toolik_proxy_k2')] + ([('f', 'toolik_ch4_k2')] if fen else [])
if fenonly: assert (T2 / 'sites2' / f'TC_{name}_A/output/restart-eq.nc').exists() and not k2; kinds = [('f', 'toolik_ch4_k2')]
stages = ([] if k2 or fenonly else [('A', 'toolik_proxy_k2')]) + [(s + k, src) for k, src in kinds for s in ('B', 'C')]
for st, srcn in stages:
    s0 = T1 / srcn; d = T2 / 'sites2' / f'TC_{name}_{st}'; assert not d.exists(), d
    d.mkdir(parents=True); (d / 'output').mkdir(); shutil.copytree(P, d / 'params')
    t = (s0 / 'config.js').read_text().replace(str(s0) + '/', str(d) + '/').replace('//"', '/"')   # '//' breaks closure.py's comment strip
    rf = str(d) + '/restart_in/restart-sp.nc'; assert rf in t; assert str(s0) not in t
    for k, v in ov.items(): t = setms(t, k, v)
    if st == 'A':
        (d / 'spec.csv').write_text(specA())
        t = t.replace(f'"restart_from": "{rf}"', '"restart_from": ""'); assert '"restart_from": ""' in t
        t = t.replace('"hg_tracer": 1', '"hg_tracer": 0').replace('"hg_mehg": 1', '"hg_mehg": 0')
        t = setms(t, 'output_nc_eq', 1)
    else:
        shutil.copy(SPEC_HG, d / 'spec.csv')
        if st[0] == 'B':
            if k2:
                (d / 'restart_in').mkdir(); shutil.copy(s0 / 'restart_in/restart-sp.nc', d / 'restart_in/restart-sp.nc')   # new copy
            else:
                t = t.replace(rf, str(T2 / 'sites2' / f'TC_{name}_A') + '/output/restart-eq.nc')
        else:
            t = t.replace(rf, str(T2 / 'sites2' / f'TC_{name}_B{st[1]}') + '/output/restart-sp.nc')
        t = ins(t, hg)
    assert '//"' not in t
    (d / 'config.js').write_text(t)
print('made', name, [s for s, _ in stages])
