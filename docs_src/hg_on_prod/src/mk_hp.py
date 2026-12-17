#!/usr/bin/env python3
"""HG_ON_PROD (2026-12-11): set maker for the production re-score of T3K. Copy of hg_t2/src/t3/mk_t3.py logic with a
key-REPLACING model_settings setter (mk_t3 only prepends keys; jsoncpp keeps the LAST duplicate, so keys already in a case
config would silently win). New dirs only, under hg_t2/cs2 and hg_t2/sites2 so the existing scorers find them.
usage: mk_hp.py NAME 'JSON ms' [--sci 'JSON site-switch overlay for TVC/HPC'] [--prodtoolik | --prodrestart] [--scitk]
  [--tkpar 'JSON {"file:key": value}' CMT06 overrides on the prod-Toolik parameter COPIES]
  --scitk: also apply the --sci overlay to the k2 Toolik configs. --prodrestart: like --prodtoolik but sp starts from a COPY of the
  k2 restart-sp (thermally spun-up old chain) instead of the fresh pr10+eq50 stage A.
  default Toolik: old k2 protocol (copy of the k2 restart-sp; sp 15 + tr 75), proxy + ch4.
  --prodtoolik: Toolik from the production science config (config_science_carbon.js model_settings, toolik06 inputs,
  COPY of production parameters/): stage A pr 10 + eq 50 (Hg off), sp 15 (ms, Hg on), tr 75."""
import json, re, shutil, sys, os
from pathlib import Path
H = Path.home() / 'tem-dev'; T1 = H / 'hg_t1'; T2 = H / 'hg_t2'; P = H / 'hg_on_prod'; WT = P / 'wt'
a = sys.argv[1:]; name = a[0]; ms = json.loads(a[1]); sci = json.loads(a[a.index('--sci') + 1]) if '--sci' in a else {}
prodtk = '--prodtoolik' in a; scitk = '--scitk' in a; prodrs = '--prodrestart' in a
src_rows = (T2 / 'src/t3/mk_t3.py').read_text().split('def ins(')[0]
g = {'ms': ms, 'json': json, 're': re, 'shutil': shutil, 'sys': sys, 'Path': Path}
exec(src_rows[src_rows.index('ROWS = '):], g); ROWS = g['ROWS']
def setk(t, add):
    m = re.search(r'"model_settings"\s*:\s*\{', t); assert m; head, body = t[:m.end()], t[m.end():]
    for k, v in add.items():
        pat = re.compile(r'("' + re.escape(k) + r'"\s*:\s*)([^,\n}]+)')
        hits = pat.findall(body); assert len(hits) <= 1, (k, hits)
        if hits: body = pat.sub(lambda mm: mm.group(1) + json.dumps(v), body, count=1)
        else: body = f'\n    "{k}": {json.dumps(v)},' + body
    return head + body
def spec(p):
    s = p.read_text(); s = s if s.endswith('\n') else s + '\n'; p.write_text(s + '\n'.join(ROWS) + '\n')
src = Path(os.environ.get('SRC_CS', str(T2 / 'cs/sites_d4'))); dst = T2 / 'cs2' / name; assert not dst.exists(), dst
cs = json.loads((src / 'caseset.json').read_text()); dst.mkdir(); cases = ['TVC_Warming_nfeed', 'HPC_Warming_nfeed']
for c in cases:
    shutil.copytree(src / c, dst / c); cj = json.loads((dst / c / 'case.json').read_text())
    for k, old in cj['stage_root'].items():
        new = str(dst / c / k); cj['stage_root'][k] = new
        for f in (dst / c / k / 'config').glob('*'):
            if f.is_file() and f.suffix in ('.js', '.json', '.csv', '.txt'):
                f.write_text(f.read_text().replace(old, new).replace(str(src), str(dst)))
        cfg = dst / c / k / 'config/config.js'; t = cfg.read_text(); assert str(src) not in t
        add = dict(sci); add.update(ms); add['hg_sc_year0'] = 1850 if k == 'spinup' else 1950
        if os.environ.get('DEP_' + c[:3]): add['hg_dep_file'] = os.environ['DEP_' + c[:3]]
        cfg.write_text(setk(t, add)); spec(dst / c / k / 'config/output_spec.csv')
    cj['derived_from_caseset'] = str(src); cj['hp_sci'] = sci; (dst / c / 'case.json').write_text(json.dumps(cj, indent=1) + '\n')
cs['cases'] = cases; cs['derived_from_caseset'] = str(src); cs['hp_ms'] = ms; cs['hp_sci'] = sci
(dst / 'caseset.json').write_text(json.dumps(cs, indent=1) + '\n')
for kind in ('proxy', 'ch4'):
    s0 = T1 / 'sites' / f'toolik_{kind}_k2'
    if not prodtk and not prodrs:
        for st in ('sp', 'tr'):
            d = T2 / 'sites2' / f'{name}_{kind}_{st}'; assert not d.exists(), d
            d.mkdir(parents=True); (d / 'output').mkdir()
            shutil.copytree(s0 / 'params', d / 'params'); shutil.copy(s0 / 'spec.csv', d / 'spec.csv'); spec(d / 'spec.csv')
            t = (s0 / 'config.js').read_text().replace(str(s0) + '/', str(d) + '/')
            if st == 'sp': shutil.copytree(s0 / 'restart_in', d / 'restart_in')
            else:
                sp = T2 / 'sites2' / f'{name}_{kind}_sp'
                t = t.replace(str(d) + '/restart_in/restart-sp.nc', str(sp) + '/output/restart-sp.nc'); assert str(sp) + '/output/restart-sp.nc' in t
            assert str(s0) not in t; (d / 'config.js').write_text(setk(t, dict(sci, **ms) if scitk else ms))
    else:
        tpl = (H / 'panarctic_ready/promote_20261210/runs/SMOKE_T06_science_d72bf3c4/config.js').read_text()
        for st in (('sp', 'tr') if prodrs else ('A', 'sp', 'tr')):
            d = T2 / 'sites2' / f'{name}_{kind}_{st}'; assert not d.exists(), d
            d.mkdir(parents=True); (d / 'output').mkdir()
            if prodrs and st == 'sp': shutil.copytree(s0 / 'restart_in', d / 'restart_in')   # COPY of the k2 restart-sp (old long chain)
            shutil.copytree(WT / 'parameters', d / 'params'); shutil.copy(s0 / 'spec.csv', d / 'spec.csv'); spec(d / 'spec.csv')
            t = tpl.replace('/home/ejafarov/tem-dev/panarctic_ready/promote_20261210/src/external/', str(WT) + '/external/')
            t = re.sub(r'"parameter_dir"\s*:\s*"[^"]*"', f'"parameter_dir": "{d}/params/"', t)
            t = re.sub(r'"output_dir"\s*:\s*"[^"]*"', f'"output_dir": "{d}/output/"', t)
            t = re.sub(r'"output_spec_file"\s*:\s*"[^"]*"', f'"output_spec_file": "{d}/spec.csv"', t)
            rf = {'A': '', 'sp': (str(d) + '/restart_in/restart-sp.nc') if prodrs else (str(T2 / 'sites2' / f'{name}_{kind}_A') + '/output/restart-eq.nc'), 'tr': str(T2 / 'sites2' / f'{name}_{kind}_sp') + '/output/restart-sp.nc'}[st]
            t = re.sub(r'"restart_from"\s*:\s*"[^"]*"', f'"restart_from": "{rf}"', t)
            if kind == 'ch4':
                t, n = re.subn(r'("wetland"\s*:\s*\{\s*"enabled"\s*:\s*)false', r'\1true', t); assert n == 1
            assert 'promote_20261210' not in t
            t = setk(t, {'hg_tracer': 0} if st == 'A' else dict({'hg_tracer': 1}, **ms))   # science config has hg_tracer 0 (fix after HPB, 2026-12-11)
            (d / 'config.js').write_text(t)
if '--tkpar' in a:   # 2026-12-16 (item 1/3): CMT06 overrides on the Toolik parameter COPIES (prod Toolik only)
    assert prodtk or prodrs; tp = json.loads(a[a.index('--tkpar') + 1])
    def setpar(f, key, val):
        L = f.read_text().split('\n')
        i0 = next(i for i, l in enumerate(L) if re.match(r'\s*//\s*CMT06\b', l))
        i1 = next((i for i in range(i0 + 1, len(L)) if re.match(r'\s*//\s*CMT\d\d\b', L[i])), len(L)); hit = 0
        for i in range(i0 + 1, i1):
            m = re.match(r'(\s*)(\S+)(\s+//\s*)' + re.escape(key) + r'\s*:', L[i])
            if m: L[i] = f'{m.group(1)}{val:<12}{m.group(3)}{L[i][m.end(3):]}'; hit += 1
        assert hit == 1, (f, key, hit); f.write_text('\n'.join(L))
    for kind in ('proxy', 'ch4'):
        for st in (('sp', 'tr') if prodrs else ('A', 'sp', 'tr')):
            for k, val in tp.items():
                fn, key = k.split(':', 1); setpar(T2 / 'sites2' / f'{name}_{kind}_{st}' / 'params' / fn, key, val)
print('made', name)
