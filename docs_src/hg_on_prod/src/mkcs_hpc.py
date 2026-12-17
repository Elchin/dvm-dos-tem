#!/usr/bin/env python3
"""2026-12-16 follow-up item 3: HPC candidate caseset = COPY of cs/sites_d4sci with HPC parameter / model_settings edits.
usage: mkcs_hpc.py NAME 'JSON'  keys "cmt_envground.txt:nfactor(s)" (HPC CMT01 block of the case parameter COPY) or "ms:org_tc_kunf"
(both stage configs). -> ~/tem-dev/hg_on_prod/cs/sites_hpc_NAME (new dir). Repo parameters/ untouched."""
import json, re, shutil, sys
from pathlib import Path
P = Path.home() / 'tem-dev/hg_on_prod'; src = P / 'cs/sites_d4sci'; name, ed = sys.argv[1], json.loads(sys.argv[2])
dst = P / f'cs/sites_hpc_{name}'; assert not dst.exists(); shutil.copytree(src, dst)
c = dst / 'HPC_Warming_nfeed'
def setpar(f, key, val, cmt='CMT01'):
    L = f.read_text().split('\n'); i0 = next(i for i, l in enumerate(L) if re.match(r'\s*//\s*' + cmt + r'\b', l))
    i1 = next(i for i in range(i0 + 1, len(L)) if re.match(r'\s*//\s*CMT\d\d\b', L[i])); hit = 0
    for i in range(i0 + 1, i1):
        m = re.match(r'(\s*)(\S+)(\s*//\s*)' + re.escape(key) + r'\s*:', L[i])
        if m: L[i] = f'{m.group(1)}{val:<12} {m.group(3).strip()}' + L[i][m.end(3):] if False else f'{m.group(1)}{val}                {m.group(3).strip()}{L[i][m.end(3):]}'; hit += 1
    assert hit == 1, (f, key, hit); f.write_text('\n'.join(L))
def setk(t, k, v):
    m = re.search(r'"model_settings"\s*:\s*\{', t); head, body = t[:m.end()], t[m.end():]
    pat = re.compile(r'("' + re.escape(k) + r'"\s*:\s*)([^,\n}]+)'); n = len(pat.findall(body)); assert n <= 1, k
    body = pat.sub(lambda mm: mm.group(1) + json.dumps(v), body, count=1) if n else f'\n    "{k}": {json.dumps(v)},' + body
    return head + body
for k, v in ed.items():
    if k.startswith('ms:'):
        for st in ('spinup', 'main'):
            f = c / st / 'config/config.js'; f.write_text(setk(f.read_text(), k[3:], v))
    else:
        fn, key = k.split(':', 1); setpar(c / 'parameters' / fn, key, v)
j = json.loads((c / 'case.json').read_text()); j['hpc_candidate'] = ed; (c / 'case.json').write_text(json.dumps(j, indent=1) + '\n')
print('made', dst)
