#!/usr/bin/env python3
"""TOOLIK_C gates and C metrics for one set (read-only on outputs). Gate definitions follow the read-only copy of the
Calibration-expert's kit v4.6 (src/toolik_c/kitcopy: score.py gates(), extract.py drift / safety / richards, kit.json
'gates'), adapted to the Hg chain (A = pr 100 + eq 1000, B = sp 15, C = tr 75 = 1901-1975):
  veg_alive : GPP >= 33 in 1901-1910 and in 1966-1975 (kit: 2006-2015, not reached), LAI 1901-1910 >= 0.10
  water     : tr closure (~/tem-dev/tools/closure_cell_v2.py) |W resid| < 1 %P
  cn        : tr C max |annual resid| < 0.5 g C after adding DOCLOST (the Hg DOC C loss, hg_doc_c_loss, is a lateral C
              export not in RECO), tr N |mean| < 1 g N (tool)
  enthalpy  : tool Enth_res_max_abs and Enth_resday_max_abs <= 1e-6 W/m2, 0 fallback failures
  n_drift   : |N(restart-sp) - N(restart-eq)| / N(eq) per century <= 0.5 % (kit formula; sp = 15 yr here, kit 200)
  richards  : 0 days with |rich_err| > 10 mm in A (pr + eq), B and C
  safety_net: events (A + B + C) <= 1.05 x the control's (kit: 1.05 x S0_base)
  thermal   : J_T_est = J_T(shift 36) - J_T_ctl(shift 36) + 1.229 <= 1.30 (design C5 veto)
usage: tcgates.py SET [kind p|f] [CTL]   -> JSON"""
import json, sys, csv, subprocess, re
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home() / 'tem-dev/hg_t2'; S2 = H / 'sites2'; sys.path.insert(0, str(H / 'src/toolik_c')); import tcscore
PY = str(Path.home() / 'miniconda3/envs/merge_env/bin/python')
TGT = {'NPP': 144.9, 'GPP': 165.1, 'SHLWC': 3358.0, 'DEEPC': 8401.0, 'MINEC': 44252.0, 'VEGC': 276.0}
def rtot(p):
    o = {}
    with nc.Dataset(p) as f:
        f.set_auto_mask(False)
        for v in ('orgn', 'avln', 'strn', 'labn', 'deadn', 'wdebrisn', 'rawc', 'soma', 'sompr', 'somcr', 'vegc', 'deadc', 'wdebrisc'):
            if v not in f.variables: continue
            a = np.array(f[v][:], float); dims = [d.lower() for d in f[v].dimensions]
            idx = [slice(None)] * a.ndim; idx[dims.index('y')] = 0; idx[dims.index('x')] = 0; a = a[tuple(idx)]
            a = np.where(np.isfinite(a) & (np.abs(a) < 1e20) & (a > -9000), a, 0.0); o[v] = float(a.sum())
    o['N'] = sum(o.get(v, 0) for v in ('orgn', 'avln', 'strn', 'labn', 'deadn', 'wdebrisn'))
    o['C'] = sum(o.get(v, 0) for v in ('rawc', 'soma', 'sompr', 'somcr', 'vegc', 'deadc', 'wdebrisc')); return o
def rich_days(d, tol=10.0):
    p = d / 'output/water_daily.csv'
    if not p.exists(): return None
    a = np.genfromtxt(p, delimiter=',', names=True, usecols=None); return int(np.sum(np.abs(a['rich_err']) > tol))
def safety(d):
    p = d / 'output/integrator_safety_net.csv'
    return sum(1 for _ in open(p)) - 1 if p.exists() else 0
def closure(d):
    r = subprocess.run([PY, str(Path.home() / 'tem-dev/tools/closure_cell_v2.py'), str(d / 'output'), '--stage', 'tr', '--config', str(d / 'config.js')],
                       capture_output=True, text=True, timeout=900)
    for l in reversed(r.stdout.strip().splitlines()):
        try: return json.loads(l)
        except ValueError: pass
    return {'error': r.stderr[-400:]}
def c_resid_doc(o):
    g = lambda v, f: tcscore.ann(o, v, f, how='sum') if f == 'monthly' else tcscore.rd(o, v, f)
    soc = tcscore.ann(o, 'SOC', 'monthly', how='dec'); st = soc + tcscore.rd(o, 'VEGC', 'yearly')
    for v in ('DEADC', 'DWDC'):
        a = tcscore.rd(o, v, 'yearly'); st = st + (a if a is not None else 0)
    nee = g('RECO', 'monthly') - g('GPP', 'monthly'); dl = tcscore.ann(o, 'DOCLOST', 'monthly')
    rc = np.diff(st) + nee[1:]; rc2 = rc + (dl[1:] if dl is not None else 0)
    return float(np.abs(rc).max()), float(np.abs(rc2).max()), float(rc2.mean())
def one(name, kind='p', ctl=None, jt_ctl=None, ev_ctl=None):
    A, Bd, C = S2 / f'TC_{name}_A', S2 / f'TC_{name}_B{kind}', S2 / f'TC_{name}_C{kind}'; o = C / 'output'
    r = {'set': name, 'kind': kind}
    for d in (A, Bd, C):
        if d.exists(): r['exit_' + d.name[-2:].strip('_')] = (d / 'run.log').read_text().strip().splitlines()[-1] if (d / 'run.log').exists() else None
    c = tcscore.cstats(o); r['C'] = c; th = tcscore.jt(o); r['thermal'] = th
    if A.exists() and (A / 'output/restart-eq.nc').exists() and (Bd / 'output/restart-sp.nc').exists():
        eq, sp = rtot(A / 'output/restart-eq.nc'), rtot(Bd / 'output/restart-sp.nc'); r['N_eq'] = eq['N']; r['C_eq'] = eq['C']
        r['N_drift_pct_cent'] = (sp['N'] - eq['N']) / eq['N'] * 100 / 0.15
        try:
            yv = lambda v: np.array(nc.Dataset(A / f'output/{v}_yearly_eq.nc').variables[v][:], float)[:, 0, 0]
            Nt = yv('VEGNTOT') + yv('ORGN') + yv('AVLN'); s = np.polyfit(np.arange(100), Nt[-100:], 1)[0]
            r['N_drift_eq_last100_pct_cent'] = s * 100 / Nt[-100:].mean() * 100; r['GPP_eq_last100'] = float(yv('GPP')[-100:].mean())
            r['AVLN_eq_last100'] = float(yv('AVLN')[-100:].mean())
        except Exception as e: r['eq_err'] = str(e)
    r['rich_days'] = {d.name: rich_days(d) for d in (A, Bd, C) if d.exists()}
    r['safety_events'] = sum(safety(d) for d in (A, Bd, C) if d.exists())
    cl = closure(C); r['closure'] = {k: cl.get(k) for k in ('W_resid_pctP', 'C_resid_max_abs_annual', 'N_resid_mean_gm2yr', 'Enth_res_max_abs_Wm2', 'Enth_resday_max_abs_Wm2', 'Enth_fallback_failures', 'closure_fail', 'error')}
    cr, cr2, cm = c_resid_doc(o); r['C_resid_max_raw'], r['C_resid_max_docfix'], r['C_resid_mean_docfix'] = cr, cr2, cm
    jt = th['J_T']; r['J_T_est'] = None if jt_ctl is None else round(jt - jt_ctl + 1.229, 4)
    g = {'veg_alive': c['GPP_1901_10'] >= 33 and c['GPP_last10'] >= 33 and c.get('LAI_1901_10', 0) >= 0.10,
         'water': cl.get('W_resid_pctP') is not None and abs(cl['W_resid_pctP']) < 1.0,
         'cn': cr2 < 0.5 and cl.get('N_resid_mean_gm2yr') is not None and abs(cl['N_resid_mean_gm2yr']) < 1.0,
         'enthalpy': (cl.get('Enth_res_max_abs_Wm2') or 9) <= 1e-6 and (cl.get('Enth_resday_max_abs_Wm2') or 9) <= 1e-6 and cl.get('Enth_fallback_failures') == 0,
         'n_drift': 'N_drift_pct_cent' in r and abs(r['N_drift_pct_cent']) <= 0.5,
         'richards': all(v == 0 for v in r['rich_days'].values() if v is not None),
         'safety_net': ev_ctl is None or r['safety_events'] <= 1.05 * ev_ctl,
         'thermal': r['J_T_est'] is None or r['J_T_est'] <= 1.30}
    r['gates'] = g; r['pass_hard'] = all(v for k, v in g.items() if k != 'thermal'); r['pass_all'] = all(g.values())
    r['vs_target'] = {k: round(c[k] / v, 3) for k, v in TGT.items() if k in c}
    r['NPP_in_band'] = 109 <= c.get('NPP', 0) <= 181
    return r
if __name__ == '__main__':
    sets = sys.argv[1].split(','); kind = sys.argv[2] if len(sys.argv) > 2 else 'p'; ctl = sys.argv[3] if len(sys.argv) > 3 else 'ctl'
    rc = one(ctl, kind); jc, ec = rc['thermal']['J_T'], rc['safety_events']; rc = one(ctl, kind, jt_ctl=jc, ev_ctl=ec)
    out = {ctl: rc}
    for s in sets:
        if s != ctl: out[s] = one(s, kind, jt_ctl=jc, ev_ctl=ec)
    print(json.dumps(out, indent=1, default=float))
