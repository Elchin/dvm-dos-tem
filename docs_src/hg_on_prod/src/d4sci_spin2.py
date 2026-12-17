#!/usr/bin/env python3
"""HG_ON_PROD 2026-12-16 follow-up item 4: CONTINUATION of a d4sci_spin.py chain (env START = restart-sc to start from,
Y0 = years already spun, TAG = new dir suffix, SEGY = years per segment, default 100). Same staging / switches.
Original doc: HG_ON_PROD item 2 (2026-12-16): re-spin the TVC / HPC D4 cases under the new thermal solver (science switch overlay,
config/sci_switch_overlay_tvchpc.json). Same protocol as hg_t2/src/d4_spin.py (chained 20-yr sc segments on the case's
1950-69 spin forcing, Hg tracer off, each segment from the previous restart-sc.nc in a NEW dir), but every staged config
gets the science switches. Starts from the D4 case's restart0.nc (legacy-solver state). Stops when |soil C drift over the
last 100 yr| < TOL and at least MINSEG segments ran, or at MAXSEG. Writes respin/CASE/drift.json.
usage: d4sci_spin.py BIN CASE [MINSEG 10] [MAXSEG 40] [TOL 0.005]"""
import json, re, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home() / 'tem-dev'; sys.path.insert(0, str(H / 'hg_t2/wt/tests/regression')); import run_case as rc
b = str(Path(sys.argv[1]).resolve()); CASE = sys.argv[2]
MINSEG = int(sys.argv[3]) if len(sys.argv) > 3 else 10; MAXSEG = int(sys.argv[4]) if len(sys.argv) > 4 else 40
TOL = float(sys.argv[5]) if len(sys.argv) > 5 else 0.005
SCI = json.loads((H / 'hg_on_prod/wt/docs_src/hg_on_prod/config/sci_switch_overlay_tvchpc.json').read_text())
SCI = SCI['model_settings']
import os; case = Path(os.environ.get("CS", str(H / "hg_t2/cs/sites_d4"))) / CASE; cmeta = json.loads((case / 'case.json').read_text())
import os; START = Path(os.environ['START']); Y0 = int(os.environ['Y0']); SEGY = int(os.environ.get('SEGY', '100'))
W = H / 'hg_on_prod/respin' / (CASE + '_' + os.environ['TAG']); W.mkdir(parents=True, exist_ok=False)
def setk(t, add):
    m = re.search(r'"model_settings"\s*:\s*\{', t); head, body = t[:m.end()], t[m.end():]
    for k, v in add.items():
        pat = re.compile(r'("' + re.escape(k) + r'"\s*:\s*)([^,\n}]+)'); n = len(pat.findall(body)); assert n <= 1, k
        body = pat.sub(lambda mm: mm.group(1) + json.dumps(v), body, count=1) if n else f'\n    "{k}": {json.dumps(v)},' + body
    return head + body
def state(p, dpath=None):
    with nc.Dataset(p) as d:
        n = int(np.ravel(d['numsl'][:])[0]); typ = np.asarray(d['TYPEsoil'][:]).reshape(-1)[:n]
        c = sum(np.asarray(d[k][:]).reshape(-1)[:n] for k in ('rawc', 'soma', 'sompr', 'somcr'))
        dz = np.asarray(d['DZsoil'][:]).reshape(-1)[:n]
        r = dict(soilc=float(c.sum()), orgc=float(c[typ < 3].sum()), minc=float(c[typ >= 3].sum()), nsl=n,
                 org_thick=float(dz[typ < 3].sum()))
    if dpath is not None:
        o = dpath / 'output'
        try:
            with nc.Dataset(o / 'ALD_yearly_sc.nc') as d: r['ald_last5'] = float(np.asarray(d['ALD'][:]).reshape(-1)[-5:].mean())
        except Exception as e: r['ald_last5'] = None
    return r
rec = [dict(seg=0, years=Y0, **state(START))]; restart = START
for k in range(1, MAXSEG + 1):
    d = W / f'seg{k:03d}'; rc.stage(case, cmeta, 'spin', 'spinup', d, restart)
    cfg = d / 'config/config.js'; cfg.write_text(setk(cfg.read_text(), dict(SCI, hg_tracer=0, hg_mehg=0)))
    r = rc.run(d, SEGY, b); ck = rc.check(d); ck['exit'] = r; assert rc.ok(ck), (k, ck)
    restart = d / 'output/restart-sc.nc'; rec.append(dict(seg=k, years=Y0 + SEGY * k, **state(restart, d)))
    nb = max(1, 100 // SEGY)
    if k >= nb: rec[-1]['drift100'] = (rec[-1]['soilc'] - rec[-1 - nb]['soilc']) / rec[-1 - nb]['soilc']
    print(k, rec[-1], flush=True)
    if k >= MINSEG and abs(rec[-1]['drift100']) < TOL: break
(W / 'drift.json').write_text(json.dumps(dict(start=str(START), y0=Y0, segy=SEGY, case=CASE, bin=b, tol=TOL, minseg=MINSEG, sci=SCI, final_restart=str(restart), segments=rec), indent=1) + '\n')
print('RESPINDONE', restart)
