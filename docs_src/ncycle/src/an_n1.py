#!/usr/bin/env python3
"""NCYCLE N1 analysis (read-only on outputs). Per arm NC_<A>_S (sp 200) / NC_<A>_C (tr 75):
  sp: total-N drift over the sp 200 vs the ctl eq restart (%/century) and the last-100-yr slope from yearly outputs;
  restart-vs-yearly N check (S: restart-sp vs last sp year; C: restart-tr vs last tr year; |diff| > 0.5 g N/m2 flagged);
  tr 1946-75: C stats (tcscore.cstats), J_T (tcscore.jt; J_T_est = J_T - J_T_ref + 1.229), N cycle (NETNMIN, uptake vasc PFT0-3 /
  nonvasc 4-6, SOM C:N = SOC/ORGN, AVLN-budget gap), safety-net events and skipped month fraction, kit-style gates (tcgates helpers).
usage: an_n1.py ARM[,ARM..] [REF=ref] -> JSON"""
import json, sys, csv
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home() / 'tem-dev/hg_t2'; S2 = H / 'sites2'; sys.path.insert(0, str(H / 'src/toolik_c'))
import tcscore, tcgates
TGT = tcgates.TGT
def yv(d, v, st):
    p = d / f'output/{v}_yearly_{st}.nc'
    if not p.exists(): return None
    with nc.Dataset(p) as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index('y'), dims.index('x')], [-2, -1])[..., 0, 0]; a = np.where(np.abs(a) > 1e20, np.nan, a)
    return np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a
def totN(d, st):
    return sum((yv(d, v, st) if yv(d, v, st) is not None else 0) for v in ('VEGNTOT', 'ORGN', 'AVLN', 'DEADN', 'DWDN'))
def sn(d, pre):
    p = d / 'output/integrator_safety_net.csv'
    if not p.exists(): return 0, 0.0
    R = [r for r in csv.DictReader(open(p)) if r['stage'].startswith(pre)]
    return len(R), sum(1 - float(r['t0']) for r in R)
def ncyc(d):
    W = slice(45, 75); g = lambda v: yv(d, v, 'tr')
    def pft(v, a, b):
        p = d / f'output/{v}_yearly_tr.nc'
        with nc.Dataset(p) as f:
            x = f.variables[v]; arr = np.array(x[:], float); dims = x.dimensions
        arr = np.moveaxis(arr, [dims.index('y'), dims.index('x')], [-2, -1])[..., 0, 0]; arr = np.where(np.abs(arr) > 1e20, np.nan, arr)
        return np.nansum(arr[:, a:b], 1)
    upv = pft('NUPTAKEST', 0, 4) + pft('NUPTAKELAB', 0, 4); upn = pft('NUPTAKEST', 4, 7) + pft('NUPTAKELAB', 4, 7)
    av = g('AVLN'); gap = (g('NINPUT') + g('NETNMIN') - g('NLOST') - upv - upn)[1:] - np.diff(av)
    soc = tcscore.ann(d / 'output', 'SOC', 'monthly', how='dec'); orgn = g('ORGN'); rh = tcscore.ann(d / 'output', 'RHSOM', 'monthly')
    m = lambda a: round(float(np.nanmean(a[W])), 4)
    return {'NETNMIN': m(g('NETNMIN')), 'up_vasc': m(upv), 'up_nonvasc': m(upn), 'NLOST': m(g('NLOST')), 'AVLN': m(av), 'ORGN': m(orgn),
            'SOM_CN': round(float(np.nanmean(soc[W] / orgn[W])), 2), 'RH': m(rh), 'RH_per_SOC': round(float(np.nanmean(rh[W] / soc[W])), 6),
            'AVLN_gap': round(float(np.nanmean(gap[44:74])), 4), 'net_over_gross': round(float(np.nanmean(g('NETNMIN')[W]) / np.nanmean(rh[W] * orgn[W] / soc[W])), 4)}
def one(a, jt_ref=None, ev_ref=None):
    S, C = S2 / f'NC_{a}_S', S2 / f'NC_{a}_C'; r = {'arm': a}
    for d in (S, C): r['exit_' + d.name[-1]] = (d / 'run.log').read_text().strip().splitlines()[-1] if (d / 'run.log').exists() else None
    eq = tcgates.rtot(S2 / 'TC_ctl_A/output/restart-eq.nc')
    if (S / 'output/restart-sp.nc').exists():
        sp = tcgates.rtot(S / 'output/restart-sp.nc'); r['N_drift_sp200_pct_cent'] = round((sp['N'] - eq['N']) / eq['N'] * 100 / 2.0, 3)
        Nt = totN(S, 'sp'); s = np.polyfit(np.arange(100), Nt[-100:], 1)[0]; r['N_drift_last100_pct_cent'] = round(s * 100 / Nt[-100:].mean() * 100, 3)
        r['chk_S_restart_minus_yearly'] = round(sp['N'] - Nt[-1], 3)
        nl = yv(S, 'ORGN', 'sp'); r['sp_NPP_last20'] = round(float(np.nanmean(yv(S, 'NPP', 'sp')[-20:])), 2)
        for v in ('MINEC', 'SHLWC', 'DEEPC'):
            x = yv(S, v, 'sp'); r[f'sp_{v}_end'] = None if x is None else round(float(x[-1]), 1)
        r['sp_events'], r['sp_skip'] = sn(S, 'sp')
    if (C / 'output/restart-tr.nc').exists():
        tr = tcgates.rtot(C / 'output/restart-tr.nc'); r['chk_C_restart_minus_yearly'] = round(tr['N'] - totN(C, 'tr')[-1], 3)
        o = C / 'output'; c = tcscore.cstats(o); th = tcscore.jt(o); r['C'] = c; r['J_T'] = th['J_T']
        r['J_T_est'] = None if jt_ref is None else round(th['J_T'] - jt_ref + 1.229, 4)
        r['N'] = ncyc(C); ev, sk = sn(C, 'tr'); r['tr_events'] = ev; r['tr_skip_per_yr'] = round(sk / 75, 3)
        r['rich_days'] = {d.name: tcgates.rich_days(d) for d in (S, C)}
        cl = tcgates.closure(C); r['closure'] = {k: cl.get(k) for k in ('W_resid_pctP', 'N_resid_mean_gm2yr', 'Enth_res_max_abs_Wm2', 'Enth_resday_max_abs_Wm2', 'Enth_fallback_failures', 'error')}
        cr, cr2, cm = tcgates.c_resid_doc(o); r['C_resid_max_docfix'] = round(cr2, 4)
        evt = r.get('sp_events', 0) + ev
        g = {'veg_alive': c['GPP_1901_10'] >= 33 and c['GPP_last10'] >= 33 and c.get('LAI_1901_10', 0) >= 0.10,
             'water': cl.get('W_resid_pctP') is not None and abs(cl['W_resid_pctP']) < 1.0,
             'cn': cr2 < 0.5 and cl.get('N_resid_mean_gm2yr') is not None and abs(cl['N_resid_mean_gm2yr']) < 1.0,
             'enthalpy': (cl.get('Enth_res_max_abs_Wm2') or 9) <= 1e-6 and (cl.get('Enth_resday_max_abs_Wm2') or 9) <= 1e-6 and cl.get('Enth_fallback_failures') == 0,
             'n_drift_last100': abs(r.get('N_drift_last100_pct_cent', 9)) <= 0.5,
             'richards': all(v == 0 for v in r['rich_days'].values() if v is not None),
             'safety_net': ev_ref is None or evt <= 1.05 * ev_ref,
             'thermal': r['J_T_est'] is None or r['J_T_est'] <= 1.30,
             'restart_N_check': abs(r.get('chk_S_restart_minus_yearly', 9)) <= 0.5 and abs(r['chk_C_restart_minus_yearly']) <= 0.5}
        r['events_total'] = evt; r['gates'] = g; r['pass_hard'] = all(v for k, v in g.items() if k != 'thermal')
        r['vs_target'] = {k: round(c[k] / v, 3) for k, v in TGT.items() if k in c}; r['NPP_in_band'] = 109 <= c.get('NPP', 0) <= 181
    return r
if __name__ == '__main__':
    arms = sys.argv[1].split(','); ref = sys.argv[2] if len(sys.argv) > 2 else 'ref'
    r0 = one(ref); r0 = one(ref, r0.get('J_T'), r0.get('events_total')); out = {ref: r0}
    for a in arms:
        if a != ref: out[a] = one(a, r0.get('J_T'), r0.get('events_total'))
    print(json.dumps(out, indent=1, default=float))
