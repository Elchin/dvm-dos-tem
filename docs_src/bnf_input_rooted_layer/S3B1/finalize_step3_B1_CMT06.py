#!/usr/bin/env python3
"""finalize_step3_B1_CMT06.py [TAG=S3B1_CMT06]  (WAVE 8, BNF-routing binary: copy of finalize_step3_L6_CMT06.py; CONTROL (pass test, dVeg%tgt, veg blocks A/B) = ~/tem-dev/bnf_layer/runs/GEN_f05 (bnf_rootzone_frac 0.5 on S3L6_09 params, same binary); REFERENCE (block C, vs-ref drift) = S3L6_CMT06_09 (routing off, campaign binary); S3L5_CMT06_00 also re-scored; lever columns kdcrawc_x kdcsoma_x kdcsompr_x kdcsomcr_x s2df_x d2mf_x f k (vs S3L6_09)) was: finalize_step3_L6_CMT06.py [TAG=S3L6_CMT06]  (WAVE 6: copy of finalize_step3_L5_CMT06.py; no in-wave control: reference = S3L5_CMT06_02 (reused), control 00 = S3L5_CMT06_00, both scored here as extra runs; adds kn2_x / nmcn_x columns and veg/flux block C vs reference 02) was: finalize_step3_L5_CMT06.py [TAG=S3L5_CMT06]  (WAVE 5 diagnostic: copy of finalize_step3_L4_CMT06.py + cap_m column, reference = wave 4 control S3L4_CMT06_00, data-level control comparison, veg % vs target / vs control and N/C flux diagnostics) was: finalize_step3_L4_CMT06.py [TAG=S3L4_CMT06]  (copy of finalize_step3_L3_CMT06.py: wave 4 columns s2df_x, d2mf_x, kdcsompr_x, micbnup_x, rmf_x instead of s2df/lcclnc; references = the wave 3 controls) [--no-wait] [--no-log] [--runs NAME,NAME]   (hybrid Step 3 soil scoring, CMT06)
Waits for ALL_DONE in jobs_TAG.out (unless --no-wait), then scores every FINISHED member (never opens a running member's output: a member without EXIT_CODE=0 in run.log is skipped).
Scoring, all at +-25 % (Elchin rule):
  SOIL targets (pin calibration_targets.py, CMT06 wet sedge tundra): SHLWC 3358 g C m-2, DEEPC 8401, MINEC 44252 (model = whole mineral column, MINEC output, v2 definition), ORGN 2698 g N m-2
        model value = mean of the last 10 eq years (SHLWC/DEEPC/MINEC yearly; ORGN December value of the monthly output).
        MOSSDEATHC 178 is not an output variable of these runs (not scored). AVLN 0.48 is scored in the veg block (25 %, as in step 2).
  VEG targets (29 scored + 3 report-only) and N-ratio band 1.4-1.6, full gates (closure, N drift, C rel float pass, safetynet 0, giveups 0, eq_stationary v2, DON bound), eco bounds (widened +-25 %)
        = analyze_step2_hm_tol25_dropSphDecid.analyze() (imported verbatim, last line main() stripped).
  VEG DRIFT: per block, vs that block's control (member 00 -> centre _22, member 18 -> centre _27): max |mod - mod_ctrl| as % of target, change in n veg fails, change in N-ratio.
  REPRODUCIBILITY: control values vs the S2HM2 centre run's own scoring (soil + veg), max relative difference (expect 0).
Rank: (all gates incl. DON bound first), then fewest total fails (soil + veg), then worst soil |err|.
NOTE the centres themselves have N-ratio outside 1.4-1.6 (1.9-2.6) and 2 eco fails (accepted by Elchin as sedge-N limitation), so N-ratio / eco are judged as DRIFT vs the control, not absolute.
step3_pass (per member) = gates all + 0 soil fails + veg fails <= control's + no NEW eco fails vs control + |d N-ratio| <= 0.2.
Writes step3_TAG.json / .txt and appends a section to HYBRID_LOG.md (unless --no-log). Starts no runs, edits nothing else."""
import sys, json, time, datetime, importlib.util, multiprocessing as mp
import numpy as np, netCDF4 as nc
from pathlib import Path
HY = Path.home()/'tem-dev/recal_campaign/hybrid_20261213'; sys.path.insert(0, str(HY/'tools'))
A = sys.argv[1:]; TAG = next((a for a in A if not a.startswith('--')), 'S3B1_CMT06'); NOWAIT = '--no-wait' in A; NOLOG = '--no-log' in A
assert TAG.startswith('S3B1'), 'B1 guard: this copy writes step3_<TAG>.*; use it only for S3B1 tags'
RUNS = next((a.split('=')[1] if '=' in a else A[A.index(a) + 1] for a in A if a.startswith('--runs')), None)
src = (HY/'tools/analyze_step2_hm_tol25_dropSphDecid.py').read_text().rstrip().splitlines(); assert src[-1] == 'main()'
AN = {'__name__': 'analyzer', '__file__': str(HY/'tools/analyze_step2_hm_tol25_dropSphDecid.py')}; exec(compile('\n'.join(src[:-1]), AN['__file__'], 'exec'), AN)
SOIL_TOL = 25.0; SOIL = ['SHLWC', 'DEEPC', 'MINEC', 'ORGN']
def soil_targets():
    s = importlib.util.spec_from_file_location('ct', AN['CT']); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    for k, t in m.calibration_targets.items():
        if isinstance(t, dict) and t.get('cmtnumber') == 6: return dict(SHLWC=t['CarbonShallow'], DEEPC=t['CarbonDeep'], MINEC=t['CarbonMineralSum'], ORGN=t['OrganicNitrogenSum'])
ST = soil_targets()
def ld(D, v, f):
    d = nc.Dataset(D/'output'/('%s_%s_eq.nc' % (v, f))); x = np.ma.filled(d[v][:].astype(float), np.nan); return x, d[v].dimensions
def soil_scores(D):
    out = {}
    for v in ('SHLWC', 'DEEPC', 'MINEC'):
        x, dm = ld(D, v, 'yearly'); y = AN['collapse'](x, dm, ('time',)); out[v] = float(y[-10:].mean()); out[v + '_trend_pct_century'] = float(100*(y[-1] - y[-101])/y[-101]) if len(y) > 101 and y[-101] else None
    x, dm = ld(D, 'ORGN', 'monthly'); y = AN['collapse'](x, dm, ('time',)); out['ORGN'] = float(y[11::12][-10:].mean())
    pools = {}
    try:   # layered pools of the final eq year by horizon type (needs spec_step3 outputs; absent for older runs)
        ty, _ = ld(D, 'LAYERTYPE', 'monthly'); ty = np.nanmax(ty[-12:], axis=0) if ty.ndim == 4 else None
        for p in ('SOMA', 'SOMPR', 'SOMCR'):
            z, dm = ld(D, p, 'yearly'); z = z[-1]  # layer,y,x
            pools[p] = {n: float(np.nansum(np.where(ty == t, z, 0))) for n, t in (('shallow', 1), ('deep', 2), ('mineral', 3))}
    except Exception as e: pools = {'note': 'no layered pool output (%s)' % str(e)[:60]}
    out['pools_g_m2'] = pools
    try:   # final fibric (type 1) thickness from LAYERDZ/LAYERTYPE, December of the last eq year
        tz, _ = ld(D, 'LAYERTYPE', 'monthly'); dz, _ = ld(D, 'LAYERDZ', 'monthly'); out['SHLWDZ'] = float(np.nansum(np.where(tz[-1] == 1, dz[-1], 0)))
    except Exception as e: out['SHLWDZ'] = None
    t0 = {}
    for v in ('SHLWC', 'DEEPC', 'MINEC'):
        x, dm = ld(D, v, 'yearly'); t0[v] = float(AN['collapse'](x, dm, ('time',))[0])
    x, dm = ld(D, 'ORGN', 'monthly'); t0['ORGN'] = float(AN['collapse'](x, dm, ('time',))[0])   # eq year 1 / month 1 = the starting pools (wave 2 sanity)
    rows = {}; fails = []
    for v in SOIL:
        e = 100*(out[v] - ST[v])/ST[v]; rows[v] = dict(mod=out[v], obs=ST[v], rel_err_pct=e, ok=bool(abs(e) <= SOIL_TOL))
        if abs(e) > SOIL_TOL: fails.append(v)
    return dict(rows=rows, fails=fails, n_fail=len(fails), worst_abs=max(abs(r['rel_err_pct']) for r in rows.values()), trends={v: out[v + '_trend_pct_century'] for v in ('SHLWC', 'DEEPC', 'MINEC')}, pools=pools, t0=t0, SHLWDZ=out.get('SHLWDZ'), minec_ratio=(out['MINEC']/t0['MINEC'] if t0['MINEC'] else None))

NVF = ['GPP', 'NPP', 'RHSOM', 'NETNMIN', 'NUPTAKELAB', 'NUPTAKEST', 'INNUPTAKE', 'NINPUT', 'BNF', 'NLOST', 'NLOSTBR', 'DONLEACH']
def flux_means(D):   # eq-stage mean of the last 10 years of annual totals (g C or g N m-2 yr-1); monthly or yearly outputs, all non-time dims summed
    out = {}
    for v in NVF:
        out[v] = None
        for f in ('monthly', 'yearly'):
            if (D/'output'/('%s_%s_eq.nc' % (v, f))).exists():
                try:
                    x, dm = ld(D, v, f); y = AN['collapse'](x, dm, ('time',)); out[v] = float(y.reshape(-1, 12).sum(1)[-10:].mean()) if f == 'monthly' else float(y[-10:].mean())
                except Exception as e: out[v] = None
                break
    u = [out.get('NUPTAKELAB'), out.get('NUPTAKEST')]; out['NUPTAKE_TOT'] = sum(u) if all(a is not None for a in u) else None
    out['NUPTAKE_over_NETNMIN'] = (out['NUPTAKE_TOT']/out['NETNMIN']) if out['NUPTAKE_TOT'] is not None and out.get('NETNMIN') else None
    out['NPP_over_NUPTAKE_gC_per_gN'] = (out['NPP']/out['NUPTAKE_TOT']) if out.get('NPP') is not None and out['NUPTAKE_TOT'] else None
    return out
def datacmp(D1, D2):   # every variable of every output file (except run_status.nc: runtime/build tags), NaN-aware exact comparison
    n = 0; nvar = 0; nid = 0; worst = 0.0; bad = []
    for p in sorted((D1/'output').glob('*.nc')):
        if p.name == 'run_status.nc': continue
        q = D2/'output'/p.name
        if not q.exists(): bad.append(p.name + ':missing'); continue
        a = nc.Dataset(p); b = nc.Dataset(q); n += 1
        for k in a.variables:
            if k not in b.variables: bad.append(p.name + ':' + k + ':missing'); continue
            nvar += 1
            try:
                x = a[k][:]; y = b[k][:]
                if x.dtype.kind in 'fiu':
                    xf = np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan); yf = np.ma.filled(np.ma.asarray(y).astype('float64'), np.nan)
                    same = xf.shape == yf.shape and bool(np.array_equal(xf, yf, equal_nan=True))
                    if not same:
                        d = np.nanmax(np.abs(xf - yf)) if xf.shape == yf.shape else float('inf'); worst = max(worst, float(d)); bad.append(p.name + ':' + k)
                else: same = bool(np.array_equal(np.ma.filled(x, 0), np.ma.filled(y, 0)))
            except Exception as e: same = False; bad.append(p.name + ':' + k + ':err')
            nid += int(same)
        a.close(); b.close()
    return dict(files=n, variables=nvar, identical=nid, max_abs_diff=worst, differing=bad[:20], all_identical=(nid == nvar and not bad))
GRP = [('NPP_tot', 'NPP_'), ('VEGC_Leaf', 'VEGC_', '_Leaf'), ('VEGC_Stem', 'VEGC_', '_Stem'), ('VEGC_Root', 'VEGC_', '_Root'), ('VEGC_tot', 'VEGC_'), ('VEGN_Leaf', 'VEGNSTR_', '_Leaf'), ('VEGN_Stem', 'VEGNSTR_', '_Stem'), ('VEGN_Root', 'VEGNSTR_', '_Root'), ('VEGN_tot', 'VEGNSTR_')]
PFTS = ['Decid', 'Sedges', 'Grasses', 'Forbs', 'Lichens', 'Feather', 'Sphag']
def pct(m, o): return 100*(m - o)/abs(o) if o not in (None, 0) and m is not None else float('nan')
def gvals(r):   # point values: obs and model for each group, per-PFT NPP, AVLN, eco GPP/PLANTN (target = midpoint of the ORIGINAL eco range)
    t = r['targets']; g = {}
    for gg in GRP:
        ks = [k for k in t if k.startswith(gg[1]) and (len(gg) < 3 or k.endswith(gg[2]))]; g[gg[0]] = (sum(t[k]['mod'] for k in ks), sum(t[k]['obs'] for k in ks))
    for p in PFTS:
        if 'NPP_' + p in t: g['NPP_' + p] = (t['NPP_' + p]['mod'], t['NPP_' + p]['obs'])
    g['AVLN'] = (t['AVLN']['mod'], t['AVLN']['obs'])
    for k in ('GPP', 'PLANTN'):
        bo = r['eco']['bounds_original'][k]; g[k] = (r['eco']['values'][k], 0.5*(bo[0] + bo[1]))
    return g
def veg_diag(ok, ctl):
    vd = {}
    for r in ok:
        c = ctl.get(r.get('meta', {}).get('centre')); g = gvals(r); gc = gvals(c) if c else None
        e = dict(vs_target_pct_groups={k: pct(*v) for k, v in g.items()}, vs_ctrl_pct_groups=({k: pct(g[k][0], gc[k][0]) for k in g} if gc else None),
                 vs_target_pct_keys={k: v['rel_err_pct'] for k, v in r['targets'].items()}, vs_ctrl_pct_keys=({k: pct(v['mod'], c['targets'][k]['mod']) for k, v in r['targets'].items()} if c else None),
                 eco_in_widened_bounds={k: bool(r['eco']['bounds'][k][0] <= r['eco']['values'][k] <= r['eco']['bounds'][k][1]) for k in ('GPP', 'PLANTN')}, n_ratio=r['n_ratio'], flux=r.get('flux'))
        vd[r['run']] = e
    return vd
def f0(x): return '%+6.0f' % x if x is not None and x == x else '   n/a'
def veg_blocks(ok, vd, order, refrows):
    L = []; cols = ['GPP', 'PLANTN', 'NPP_tot'] + ['NPP_' + p for p in PFTS] + ['VEGC_Leaf', 'VEGC_Stem', 'VEGC_Root', 'VEGC_tot', 'VEGN_Leaf', 'VEGN_Stem', 'VEGN_Root', 'VEGN_tot', 'AVLN']
    hd = '%-14s' % 'run' + ' '.join('%6s' % c[:6].replace('_', '') if False else '%6s' % c.replace('VEG', 'V').replace('_', '')[:6] for c in cols)
    L += ['', 'VEG DIAGNOSTIC A: signed % vs TARGET (model - target)/target. NPP/VEGC/VEGN groups = sum over PFTs of the scored 50 targets (NPP per PFT as scored; VEGC/VEGN leaf, stem, root parts); AVLN vs target;',
          'GPP, PLANTN: no point target, vs the MIDPOINT of the original eco range (GPP 200-470 -> 335, PLANTN 3-10 -> 6.5). Positive = too much.', hd]
    rows = [(n, vd[n]) for n in order if n in vd] + [('REF ' + n, v) for n, v in refrows.items()]
    for n, e in rows: L.append('%-14s' % n[-14:] + ' '.join(f0(e['vs_target_pct_groups'].get(c, float('nan'))) for c in cols))
    L += ['', 'VEG DIAGNOSTIC B: signed % vs CONTROL member 00 (same groups; direction vegetation moves when the soil lever is applied)', hd]
    for n, e in rows:
        if e['vs_ctrl_pct_groups']: L.append('%-14s' % n[-14:] + ' '.join(f0(e['vs_ctrl_pct_groups'].get(c, float('nan'))) for c in cols))
    L += ['', 'N/C FLUX DIAGNOSTIC (eq, mean of last 10 years, g m-2 yr-1; Nup = NUPTAKELAB+NUPTAKEST, INNUP = INNUPTAKE (uptake before N limitation), NETNMIN = net soil N mineralization; NPP/Nup in gC per gN)',
          '%-14s %7s %7s %7s %8s %7s %7s %7s %7s %7s %7s %7s %8s %7s %6s' % ('run', 'GPP', 'NPP', 'RHSOM', 'NETNMIN', 'Nup', 'INNUP', 'NINPUT', 'BNF', 'NLOST', 'NLOSTBR', 'DONLCH', 'Nup/Nmin', 'NPP/Nup', 'Nratio')]
    def fl(e, k):
        x = (e.get('flux') or {}).get(k); return x if x is not None else float('nan')
    for n, e in rows: L.append('%-14s %7.1f %7.1f %7.1f %8.3f %7.3f %7.3f %7.3f %7.3f %7.3f %7.3f %7.3f %8.2f %7.1f %6.2f' % ((n[-14:],) + tuple(fl(e, k) for k in ('GPP', 'NPP', 'RHSOM', 'NETNMIN', 'NUPTAKE_TOT', 'INNUPTAKE', 'NINPUT', 'BNF', 'NLOST', 'NLOSTBR', 'DONLEACH', 'NUPTAKE_over_NETNMIN', 'NPP_over_NUPTAKE_gC_per_gN')) + ((e['n_ratio'] or float('nan')),)))
    L += ['', 'N/C FLUX vs control 00 (signed %)', '%-14s %7s %7s %7s %8s %7s %7s %7s' % ('run', 'GPP', 'NPP', 'RHSOM', 'NETNMIN', 'Nup', 'INNUP', 'NINPUT')]
    cn = next((e for n, e in rows if n.endswith('_00')), None)
    if cn:
        for n, e in rows: L.append('%-14s' % n[-14:] + ' '.join('%7s' % f0(pct(fl(e, k), fl(cn, k))).strip() for k in ('GPP', 'NPP', 'RHSOM', 'NETNMIN', 'NUPTAKE_TOT', 'INNUPTAKE', 'NINPUT')))
    return L
def ref_block(vd, order):
    cols = ['GPP', 'PLANTN', 'NPP_tot'] + ['NPP_' + p for p in PFTS] + ['VEGC_Leaf', 'VEGC_Stem', 'VEGC_Root', 'VEGC_tot', 'VEGN_Leaf', 'VEGN_Stem', 'VEGN_Root', 'VEGN_tot', 'AVLN']
    hd = '%-14s' % 'run' + ' '.join('%6s' % c.replace('VEG', 'V').replace('_', '')[:6] for c in cols)
    L = ['', 'VEG DIAGNOSTIC C: signed % vs REFERENCE S3L6_CMT06_09 (routing off, N-starved; positive = more than 09)', hd]
    for n in order:
        e = vd.get(n)
        if e and e.get('vs_ref_pct_groups'): L.append('%-14s' % n[-14:] + ' '.join(f0(e['vs_ref_pct_groups'].get(c, float('nan'))) for c in cols))
    L += ['', 'N/C FLUX vs reference S3L6_CMT06_09 (signed %)', '%-14s %7s %7s %7s %8s %7s %7s %7s' % ('run', 'GPP', 'NPP', 'RHSOM', 'NETNMIN', 'Nup', 'INNUP', 'NINPUT')]
    for n in order:
        e = vd.get(n)
        if e and e.get('vs_ref_flux_pct'): L.append('%-14s' % n[-14:] + ' '.join('%7s' % f0(e['vs_ref_flux_pct'].get(k, float('nan'))).strip() for k in ('GPP', 'NPP', 'RHSOM', 'NETNMIN', 'NUPTAKE_TOT', 'INNUPTAKE', 'NINPUT')))
    return L
def full_table(vd, order):
    names = [n for n in order if n in vd]; keys = list(vd[names[0]]['vs_target_pct_keys'].keys()) if names else []
    L = ['per-target signed % vs target (T) and vs control 00 (C), all 50 scored veg targets; columns = members ' + ' '.join(n[-2:] for n in names), '%-20s' % 'target' + ' | '.join('%s %s' % ('T' + n[-2:], 'C' + n[-2:]) for n in names)]
    for k in keys: L.append('%-20s' % k + ' | '.join('%s %s' % (f0(vd[n]['vs_target_pct_keys'][k]), f0(vd[n]['vs_ctrl_pct_keys'][k]) if vd[n]['vs_ctrl_pct_keys'] else '   n/a') for n in names))
    return L
TG, ACT = AN['load_targets'](6)
def work(path):
    D = Path(path); r = AN['analyze'](D, TG, ACT)
    if r.get('status') == 'ok': r['soil'] = soil_scores(D); r['flux'] = flux_means(D)
    return r
def main():
    des = json.load(open(HY/('design_%s.json' % TAG))) if not RUNS else None
    if not NOWAIT and not RUNS:
        while 'ALL_DONE' not in (HY/('jobs_%s.out' % TAG)).read_text(): time.sleep(30)
    names = RUNS.split(',') if RUNS else [m['name'] for m in des['members']]
    dirs = [str(HY/'runs'/n) for n in names]; REF = {'S2HM2_CMT06_22': 'S3L6_CMT06_09'}; cen = {n: str(HY/'runs'/n) for n in ('S3L6_CMT06_09', 'S3L5_CMT06_00')}; cen['GEN_f05'] = str(Path.home()/'tem-dev/bnf_layer/runs/GEN_f05')
    with mp.get_context('fork').Pool(6) as pool: rows = pool.map(work, dirs + ([] if RUNS else list(cen.values())))
    cr = {Path(r['run']).name if False else r['run']: r for r in rows[len(dirs):]}; rows = rows[:len(dirs)]
    ok = [r for r in rows if r.get('status') == 'ok']; ctl = {}
    if des:
        meta = {m['name']: m for m in des['members']}
        for r in rows: r['meta'] = meta[r['run']]
        ctl = {'S2HM2_CMT06_22': (cr.get('GEN_f05') if (cr.get('GEN_f05') or {}).get('status') == 'ok' else None)}   # B1: control = GEN_f05 (routing on, unchanged soil)   # control 00 for the pass test / drift = wave 5 control (cap-off wave 4 control setup)
        for r in ok:
            c = ctl.get(r['meta']['centre'])
            if c:
                r['veg_drift'] = dict(max_pct_of_target=max(abs(r['targets'][k]['mod'] - c['targets'][k]['mod'])/abs(r['targets'][k]['obs'])*100 for k in r['targets'] if r['targets'][k]['rel_err_pct'] is not None),
                                      d_veg_fails=r['n_tier_fail'] - c['n_tier_fail'], d_nratio=(r['n_ratio'] or 0) - (c['n_ratio'] or 0))
        for r in ok:   # drift vs the wave 3 control (reference)
            ref = cr.get(REF[r['meta']['centre']])
            if ref and ref.get('status') == 'ok':
                r['veg_drift_old'] = dict(max_pct_of_target=max(abs(r['targets'][k]['mod'] - ref['targets'][k]['mod'])/abs(r['targets'][k]['obs'])*100 for k in r['targets'] if r['targets'][k]['rel_err_pct'] is not None),
                                          d_veg_fails=r['n_tier_fail'] - ref['n_tier_fail'], d_nratio=(r['n_ratio'] or 0) - (ref['n_ratio'] or 0))
        repro = {}
        for cn, c in []:
            ref = cr.get(REF[cn])
            if c and ref and ref.get('status') == 'ok':
                dv = [abs(c['targets'][k]['mod'] - ref['targets'][k]['mod'])/max(abs(ref['targets'][k]['mod']), 1e-12) for k in ref['targets']]
                ds = [abs(c['soil']['rows'][k]['mod'] - ref['soil']['rows'][k]['mod'])/abs(ref['soil']['rows'][k]['mod']) for k in SOIL]
                repro[cn] = dict(max_rel_diff_veg=max(dv), max_rel_diff_soil=max(ds))
        for r in ok:
            r['n_fail_total'] = r['n_tier_fail'] + r['soil']['n_fail']; c = ctl.get(r['meta']['centre'])
            newe = sorted(set(r['eco'].get('failed', [])) - set((c or {}).get('eco', {}).get('failed', []))); r['new_eco_fails'] = newe
            r['step3_pass'] = bool(r['gates'].get('all') and r['soil']['n_fail'] == 0 and (c is None or (r['n_tier_fail'] <= c['n_tier_fail'] and not newe and abs(r['veg_drift']['d_nratio']) <= 0.2)))
    else:
        repro = {}
        for r in ok: r['n_fail_total'] = r['n_tier_fail'] + r['soil']['n_fail']
    dcmp = {}
    vd = veg_diag(ok, ctl) if des else {}
    rf = cr.get('S3L6_CMT06_09')
    if des and rf and rf.get('status') == 'ok':
        gr = gvals(rf)
        for r in ok:
            g = gvals(r); e = vd[r['run']]; e['vs_ref_pct_groups'] = {k: pct(g[k][0], gr[k][0]) for k in g}; e['vs_ref_flux_pct'] = {k: pct((r.get('flux') or {}).get(k), (rf.get('flux') or {}).get(k)) for k in ('GPP', 'NPP', 'RHSOM', 'NETNMIN', 'NUPTAKE_TOT', 'INNUPTAKE', 'NINPUT')}
    rank = sorted(ok, key=lambda r: (not r['gates'].get('all'), r['n_fail_total'], r['soil']['worst_abs']))
    out = dict(tag=TAG, n_members=len(rows), n_ok=len(ok), soil_targets=ST, soil_tol_pct=SOIL_TOL, n_step3_pass=sum(r.get('step3_pass', False) for r in ok), repro=repro, ranking=[r['run'] for r in rank],
               rows=rows, centres_scored={k: v for k, v in cr.items()}, datacmp_control_vs_wave4_control=dcmp, veg_diag=vd)
    (HY/('step3_%s.json' % TAG)).write_text(json.dumps(out, indent=1, default=str))
    L = ['%s: %d members, %d finished ok, step3_pass %d (gates + 0 soil fails + veg no worse than control, no new eco fails, |dNratio|<=0.2)' % (TAG, len(rows), len(ok), out['n_step3_pass']),
         'soil targets (+-%.0f%%): ' % SOIL_TOL + ', '.join('%s %.0f' % (k, v) for k, v in ST.items()), (des or {}).get('controls_note', 'reproducibility (control vs wave-3 control, max rel diff)') + ': %s' % json.dumps(repro)]
    for r in ok:
        if r.get('meta', {}).get('role') == 'control': L.append('control %s starting pools (eq yr1; month1 for ORGN) vs targets: %s' % (r['run'][-2:], ', '.join('%s %.0f (%+.0f%%)' % (k, v, 100*(v/ST[k]-1)) for k, v in r['soil']['t0'].items())))
    L.append('%-3s %-6s %-5s | %7s %7s %7s %7s | soilfail vegfail dVeg%%tgt Nr gates eco | kdcrw_x kdcsa_x kdcsp_x kdcsc_x s2df_x d2mf_x f k SHLWDZ_m MINEC/M1 trendS%%/c trendD%%/c trendM%%/c noneq' % ('idx', 'centre', 'role', 'SHLWC', 'DEEPC', 'MINEC', 'ORGN'))
    for r in rank:
        m = r.get('meta', {}); s = r['soil']['rows']; g = ','.join(k for k, v in r['gates'].items() if k != 'all' and not v) or 'ok'
        tr = r['soil']['trends']; ts_, tm_, td_ = tr.get('SHLWC'), tr.get('MINEC'), tr.get('DEEPC'); ne = ','.join(n for n, t in (('SHLWC', ts_), ('MINEC', tm_)) if t is not None and abs(t) > 0.5) or '-'
        mu = ('%5.2f %5.2f %5.2f %5.3f %5.2f %5.2f %5.2f %5.2f %6.3f %5.3f %+7.1f %+7.1f %+7.1f %s' % (m.get('kdcrawc_x', float('nan')), m.get('kdcsoma_x', float('nan')), m.get('kdcsompr_x', float('nan')), m.get('kdcsomcr_x', float('nan')), m.get('s2df_x', float('nan')), m.get('d2mf_x', float('nan')), m.get('f', float('nan')), m.get('k', float('nan')), r['soil'].get('SHLWDZ') or float('nan'), r['soil'].get('minec_ratio') or float('nan'), ts_ if ts_ is not None else float('nan'), td_ if td_ is not None else float('nan'), tm_ if tm_ is not None else float('nan'), ne)) if m else ''
        if 'veg_drift_old' in r: mu += ' | vs reference S3L6_09: dVeg %.0f%% dVegFails %+d dNr %+.2f' % (r['veg_drift_old']['max_pct_of_target'], r['veg_drift_old']['d_veg_fails'], r['veg_drift_old']['d_nratio'])
        L.append('%-3s %-6s %-5s | %+6.0f%% %+6.0f%% %+6.0f%% %+6.0f%% | %d %d %s %.2f %s %s%s | %s' % (r['run'][-2:], m.get('centre', '')[-2:], m.get('role', ''), s['SHLWC']['rel_err_pct'], s['DEEPC']['rel_err_pct'], s['MINEC']['rel_err_pct'], s['ORGN']['rel_err_pct'],
                 r['soil']['n_fail'], r['n_tier_fail'], ('%.1f' % r['veg_drift']['max_pct_of_target']) if 'veg_drift' in r else '-', r['n_ratio'] or float('nan'), g, ','.join(r['eco'].get('failed', [])) or 'ok', (' NEW:' + ','.join(r['new_eco_fails'])) if r.get('new_eco_fails') else '', mu))
    for r in rows:
        if r.get('status') != 'ok': L.append('%s %s' % (r['run'], r['status']))
    if des:
        L.insert(3, 'CONTROL = GEN_f05 (~/tem-dev/bnf_layer/runs/GEN_f05: S3L6_09 params + bnf_rootzone_frac 0.5, bin_S3B1 binary; pass test, dVeg%tgt, veg blocks vs control); REFERENCE = S3L6_CMT06_09 (routing off; block C and the vs-reference drift); S3L5_CMT06_00 re-scored for continuity. Lever columns are multipliers on the S3L6_09 values (09 = s2df/d2mf x10, kdcsompr x3 of the centre); f = bnf_rootzone_frac, k = moss_avln_transfer_k (1/yr). N ratio band 1.4-1.6 is absolute (Nr column).')
        order = [m['name'] for m in des['members']]; L += veg_blocks(ok, vd, order, {k: veg_diag([v], {})[k] for k, v in cr.items() if v.get('status') == 'ok'})
        L += ref_block(vd, order)
        (HY/('step3_%s_veg_full.txt' % TAG)).write_text('\n'.join(full_table(vd, order)) + '\n')
    txt = '\n'.join(L) + '\n'; (HY/('step3_%s.txt' % TAG)).write_text(txt); print(txt)
    if des and not NOLOG:
        with open(HY/'HYBRID_LOG.md', 'a') as f:
            f.write('\n### %s result (finalize_step3_B1_CMT06.py, %s box clock (UTC))\n' % (TAG, datetime.datetime.now().strftime('%Y-%m-%d %H:%M')) + '\n'.join('- ' + l for l in L[:4]) + '\n- full table: step3_%s.txt / .json\n' % TAG)
if __name__ == '__main__': main()

