#!/usr/bin/env python3
"""HG_ON_PROD item 1 (2026-12-16): Toolik CMT06 thermal isolation / recalibration sets. Parameter COPIES only.
usage: mk06.py ARM PROTO 'JSON overrides' [kinds]
  PROTO R: from HPR (science config, COPY of production parameters/, sp from a COPY of the k2 restart-sp = frozen
           old chain), sp 15 + tr 75.  F: from HPS (fresh pr 10 + eq NEQ, sp 15, tr 75; NEQ from env, default 50).
  overrides: {"cmt_envground.txt:nfactor(w)": 0.8, "cmt_dimground.txt:snwdenmax": 250, "k2block": ["cmt_calparbgc.txt"],
              "scale:cmt_calparbgc.txt:cmax": 1.2, "ms:some_key": value}   (CMT06 block of the parameter COPY is edited; repo parameters/ untouched)
  kinds: proxy (default) or proxy,ch4. New dirs only under ~/tem-dev/hg_on_prod/cal06."""
import json, re, shutil, sys
from pathlib import Path
H = Path.home() / 'tem-dev'; T1 = H / 'hg_t1'; T2 = H / 'hg_t2'; C = H / 'hg_on_prod/cal06'; C.mkdir(exist_ok=True)
arm, proto, ov = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]); kinds = (sys.argv[4] if len(sys.argv) > 4 else 'proxy').split(',')
base = {'R': 'HPR', 'F': 'HPS'}[proto]; stages = ('sp', 'tr') if proto == 'R' else ('A', 'sp', 'tr')
def cmt06_block(lines):
    i0 = next(i for i, l in enumerate(lines) if re.match(r'\s*//\s*CMT06\b', l))
    i1 = next((i for i in range(i0 + 1, len(lines)) if re.match(r'\s*//\s*CMT\d\d\b', lines[i])), len(lines))
    return i0, i1
def setpar(f, key, val):
    L = f.read_text().split('\n'); i0, i1 = cmt06_block(L); hit = 0
    for i in range(i0 + 1, i1):
        m = re.match(r'(\s*)(\S+)(\s+//\s*)' + re.escape(key) + r'\s*:', L[i])
        if m: L[i] = f'{m.group(1)}{val:<12}{m.group(3)}{L[i][m.end(3):]}'; hit += 1
    assert hit == 1, (f, key, hit); f.write_text('\n'.join(L))
def scalepar(f, key, fac):
    L = f.read_text().split('\n'); i0, i1 = cmt06_block(L); hit = 0
    for i in range(i0 + 1, i1):
        m = re.match(r'(\s*)([-0-9.eE+\s]+?)(\s+//\s*)' + re.escape(key) + r'\s*:', L[i])
        if m:
            vals = [float(x) * fac for x in m.group(2).split()]
            L[i] = m.group(1) + ' '.join(f'{x:12.6f}' for x in vals) + m.group(3) + L[i][m.end(3):]; hit += 1
    assert hit == 1, (f, key, hit); f.write_text('\n'.join(L))
def k2block(f, k2f):
    L = f.read_text().split('\n'); K = k2f.read_text().split('\n'); a, b = cmt06_block(L); c, d = cmt06_block(K)
    f.write_text('\n'.join(L[:a] + K[c:d] + L[b:]))
def setms(t, k, v):
    m = re.search(r'"model_settings"\s*:\s*\{', t); head, body = t[:m.end()], t[m.end():]
    pat = re.compile(r'("' + re.escape(k) + r'"\s*:\s*)([^,\n}]+)'); n = len(pat.findall(body)); assert n <= 1
    body = pat.sub(lambda mm: mm.group(1) + json.dumps(v), body, count=1) if n else f'\n    "{k}": {json.dumps(v)},' + body
    return head + body
for kind in kinds:
    for st in stages:
        s = T2 / 'sites2' / f'{base}_{kind}_{st}'; d = C / f'{arm}_{kind}_{st}'; assert not d.exists(), d
        d.mkdir(parents=True); (d / 'output').mkdir()
        shutil.copytree(s / 'params', d / 'params'); shutil.copy(s / 'spec.csv', d / 'spec.csv')
        if (s / 'restart_in').exists(): shutil.copytree(s / 'restart_in', d / 'restart_in')
        t = (s / 'config.js').read_text().replace(str(T2 / 'sites2' / f'{base}_{kind}_'), str(C / f'{arm}_{kind}_'))
        assert f'sites2/{base}_' not in t, 'path left'
        for k, v in ov.items():
            if k == 'k2block':
                for fn in v: k2block(d / 'params' / fn, T1 / 'sites' / f'toolik_{kind}_k2' / 'params' / fn)
            elif k.startswith('scale:'):
                _, fn, key = k.split(':', 2); scalepar(d / 'params' / fn, key, v)
            elif k.startswith('ms:'):
                if st != 'A' or not k[3:].startswith('hg_'): t = setms(t, k[3:], v)
            else:
                fn, key = k.split(':', 1); setpar(d / 'params' / fn, key, v)
        (d / 'config.js').write_text(t)
(C / f'{arm}.json').write_text(json.dumps(dict(arm=arm, proto=proto, base=base, overrides=ov, kinds=kinds), indent=1) + '\n')
print('made', arm)
