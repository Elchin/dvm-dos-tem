#!/usr/bin/env python3
"""TOOLIK_C parameter copies (pattern of the Calibration-expert's mkparams.py; that script is not used or touched).
Copies ~/tem-dev/hg_t1/sites/toolik_proxy_k2/params (= X3 fl0.03 CMT06 run copy; proxy and ch4 k2 params are identical)
to ~/tem-dev/hg_t2/params_tc/SET/, edits CMT06 rows, records every edit in params_tc/params_record.json.
Asserts the target does not exist. Never touches repo parameters/, the k2 sites or ~/cal-cmt06.
usage: mkparams_tc.py SET '{"cmt_calparbgc.txt": {"micbnup": 1.49}, "cmt_bgcsoil.txt": {"fnloss": 0.01}}'"""
import json, re, shutil, sys, hashlib, time
from pathlib import Path
SRC = Path.home() / 'tem-dev/hg_t1/sites/toolik_proxy_k2/params'; OUT = Path.home() / 'tem-dev/hg_t2/params_tc'
name, edits = sys.argv[1], json.loads(sys.argv[2]); dst = OUT / name; assert not dst.exists(), dst
OUT.mkdir(exist_ok=True); shutil.copytree(SRC, dst); rec = []
for fn, kv in edits.items():
    p = dst / fn; L = p.read_text().split('\n')
    i0 = next(i for i, l in enumerate(L) if re.match(r'^\s*//\s*CMT06\b', l))
    i1 = next(i for i in range(i0 + 1, len(L)) if re.match(r'^\s*//\s*CMT\d', L[i]) or L[i].startswith('//===='))
    for k, v in kv.items():
        hit = [i for i in range(i0, i1) if re.search(r'//\s*' + re.escape(k) + r'\s*:', L[i])]
        assert len(hit) == 1, (fn, k, hit); i = hit[0]; num, com = L[i].split('//', 1)
        old = num.split()
        new = [f'{x:.8g}' for x in v] if isinstance(v, list) else [f'{v:.10g}']
        assert len(new) == len(old), (k, old, new)
        L[i] = '  '.join(new) + '    //' + com; rec.append({'set': name, 'file': fn, 'key': k, 'old': old, 'new': new})
    p.write_text('\n'.join(L))
md5 = {f.name: hashlib.md5(f.read_bytes()).hexdigest() for f in sorted(dst.glob('*.txt'))}
R = OUT / 'params_record.json'; allr = json.loads(R.read_text()) if R.exists() else {}
assert name not in allr; allr[name] = {'time': time.strftime('%F %T %Z'), 'src': str(SRC), 'edits': rec, 'md5': md5}
R.write_text(json.dumps(allr, indent=1) + '\n'); print(json.dumps(rec))
