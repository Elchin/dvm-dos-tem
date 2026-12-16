#!/usr/bin/env python3
"""design_step3_B1_CMT06.py [--check] : hybrid Step 3 (soil) wave 8, S3B1_CMT06 = soil C re-tune on the BNF-routing binary.
Elchin pt491u "yes, re-do it": redo the CMT06 step-3 soil C calibration on bnf-input-rooted-layer 6979203a (binary bin_S3B1/dvmdostem = copy of
~/tem-dev/bnf_layer/bin/dvmdostem_gen, sha dfbbb2b30c92af66), bnf_rootzone_frac f in 0.3-0.5, with and without moss_avln_transfer_k ~0.1-0.2 (mode 1 out).
Why: with routing on (GEN_f03/f05/f07/f05_k02, S3L6_09 params) the vegetation recovers (GPP 400-420, NPP 275-295 vs 59) and the soil, tuned under
N starvation (s2df x10, d2mf x10, kdcsompr x3), overshoots: SHLWC +260..+311 %, DEEPC +38..+41 %, MINEC +19..+24 %, ORGN +13..+18 %.
Shallow C of GEN_f05 is ~half RAWC (~6.9 kg) and ~half SOMPR/SOMCR/SOMA (4.3/1.8/0.3 kg), so the decomposition rates are the main levers;
s2df/d2mf can come back down (they were pushed up to move C out of the fibric horizon under low litter).
All members = copy of S3L6_CMT06_09 (parameters/, config.js, run-mask.nc) + model_settings bnf_rootzone_frac / moss_avln_transfer_k + edits below.
Levers (multipliers on the S3L6_CMT06_09 values, cmt_calparbgc.txt, the same in every layer):
  kdcrawc_x  x1.5..x8  log   (09: 0.11053)
  kdcsoma_x  x1..x3    log   (09: 0.021981)
  kdcsompr_x x1..x4    log   (09: 0.0010049 = x3 of the centre)
  kdcsomcr_x x1..x2    log   (09: 3.7839e-06)
  s2df_x     x0.3..x1  log   s2dfrawc/soma/sompr/somcr (09: 0.4785/0.957/0.957/0.957 = x10 of the centre), capped at 1
  d2mf_x     x0.5..x1  log   d2mfrawc/soma/sompr/somcr (09: same values), capped at 1
  f          0.3..0.5  linear  bnf_rootzone_frac
  k          0..0.2    linear  moss_avln_transfer_k (1/yr)
Structured members: 01 core (kdcrawc x4, kdcsoma x1.5, kdcsompr x2, kdcsomcr x1.25; f 0.5, k 0), 02 core f 0.3, 03 core f 0.5 k 0.15, 04 core f 0.3 k 0.15,
  05 kdcrawc x4 alone (f 0.5), 06 kdcsompr x3 alone, 07 kdcsomcr x1.5 alone, 08 aggressive (x8, x3, x4, x2; f 0.5 k 0.15), 09 core + s2df x0.5 + d2mf x0.5,
  10 core + the N-release levers of S3L6 reverted to S3L5_02 values (micbnup 4.1195, kn2 0.0042, nmincnsoil 29.73),
  11 core + the S3V1_CMT06_05 vegetation levers (nfall x0.3 PFT0-3: its cmt_bgcvegetation.txt and nfall lines of cmt_calparbgc.txt; V1 never touched soil keys),
  12-21 ten-point LHS over the 8 ranges (seed 4101).
No in-wave control: reference = ~/tem-dev/bnf_layer/runs/GEN_f05 (f 0.5 on 09, same binary), control = S3L5_CMT06_00; also S3L6_CMT06_09 is scored.
Output spec: spec_step3B1.csv (= spec_step3L3.csv with AVLN, NETNMIN layer-resolved; layer sums = the old totals).
--check : builds into tests/step3B1_check/ and writes nothing else."""
import sys, json, re, shutil, numpy as np
from pathlib import Path
HY = Path.home()/'tem-dev/recal_campaign/hybrid_20261213'
sys.path.insert(0, str(Path.home()/'tem-dev/recal_campaign/beat_master_20261212/tools')); import mkround
CHECK = '--check' in sys.argv
TAG = 'S3B1_CMT06'; cmt = 6; BASEN = 'S3L6_CMT06_09'; base = HY/('runs/'+BASEN); SEED = 4101; V1 = HY/'runs/S3V1_CMT06_05'; L502 = HY/'runs/S3L5_CMT06_02'
KEYS = ['kdcrawc', 'kdcsoma', 'kdcsompr', 'kdcsomcr', 's2df', 'd2mf', 'f', 'k']
RNG = dict(kdcrawc=(1.5, 8.0), kdcsoma=(1.0, 3.0), kdcsompr=(1.0, 4.0), kdcsomcr=(1.0, 2.0), s2df=(0.3, 1.0), d2mf=(0.5, 1.0), f=(0.3, 0.5), k=(0.0, 0.2))
LOGK = ['kdcrawc', 'kdcsoma', 'kdcsompr', 'kdcsomcr', 's2df', 'd2mf']
S2D = ['s2dfrawc:', 's2dfsoma:', 's2dfsompr:', 's2dfsomcr:']; D2M = ['d2mfrawc:', 'd2mfsoma:', 'd2mfsompr:', 'd2mfsomcr:']
KDC = dict(kdcrawc='kdcrawc:', kdcsoma='kdcsoma:', kdcsompr='kdcsompr:', kdcsomcr='kdcsomcr:')
def val(kk, u):
    lo, hi = RNG[kk]; return float(np.exp(np.log(lo) + u*(np.log(hi) - np.log(lo)))) if kk in LOGK else float(lo + u*(hi - lo))
def lhs(n, d, rng):
    u = np.empty((n, d))
    for j in range(d): u[:, j] = (rng.permutation(n) + rng.random(n))/n
    return u
def P(**kw):
    m = dict(kdcrawc=1.0, kdcsoma=1.0, kdcsompr=1.0, kdcsomcr=1.0, s2df=1.0, d2mf=1.0, f=0.5, k=0.0); m.update(kw); return m
CORE = dict(kdcrawc=4.0, kdcsoma=1.5, kdcsompr=2.0, kdcsomcr=1.25)
plan = [('core', P(**CORE), None), ('core', P(**CORE, f=0.3), None), ('core', P(**CORE, k=0.15), None), ('core', P(**CORE, f=0.3, k=0.15), None),
        ('oat', P(kdcrawc=4.0), None), ('oat', P(kdcsompr=3.0), None), ('oat', P(kdcsomcr=1.5), None),
        ('aggr', P(kdcrawc=8.0, kdcsoma=3.0, kdcsompr=4.0, kdcsomcr=2.0, k=0.15), None), ('s2d', P(**CORE, s2df=0.5, d2mf=0.5), None),
        ('struct', P(**CORE), 'nrev'), ('struct', P(**CORE), 'veg05')]
u = lhs(10, len(KEYS), np.random.default_rng(SEED)); plan += [('lhs', {kk: val(kk, u[i, j]) for j, kk in enumerate(KEYS)}, None) for i in range(10)]
assert len(plan) == 21
ROOT = (HY/'tests/step3B1_check') if CHECK else (HY/'runs'); ROOT.mkdir(parents=True, exist_ok=True)
SPEC = HY/'spec_step3B1.csv'
if not SPEC.exists():
    L = (HY/'spec_step3L3.csv').read_text().splitlines(); out = []
    for l in L:
        f_ = l.split(',')
        if f_[0] in ('AVLN', 'NETNMIN'): f_[8] = 'l'
        out.append(','.join(f_))
    SPEC.write_text('\n'.join(out) + '\n')
pf0 = base/'parameters/cmt_calparbgc.txt'; sf0 = base/'parameters/cmt_bgcsoil.txt'; vf0 = base/'parameters/cmt_bgcvegetation.txt'; c0cfg = json.load(open(base/'config.js'))
for kk in ('bnf_input_layer_mode', 'bnf_rootzone_frac', 'moss_avln_transfer_k', 'fibric_max_thick'): assert kk not in c0cfg['model_settings'], kk
v0 = {kk: mkround.getv(pf0, cmt, key)[0] for kk, key in KDC.items()}; s0 = {kk: mkround.getv(pf0, cmt, kk)[0] for kk in S2D}; d0 = {kk: mkround.getv(pf0, cmt, kk)[0] for kk in D2M}
assert abs(v0['kdcsompr'] - 0.00100494) < 1e-7 and abs(s0['s2dfsoma:'] - 0.957) < 1e-9, (v0, s0)
nrev = dict(micbnup=mkround.getv(L502/'parameters/cmt_calparbgc.txt', cmt, 'micbnup:')[0], kn2=mkround.getv(L502/'parameters/cmt_bgcsoil.txt', cmt, 'kn2:')[0],
            nmincnsoil=mkround.getv(L502/'parameters/cmt_bgcsoil.txt', cmt, 'nmincnsoil:')[0])
assert abs(nrev['micbnup'] - 4.1195154) < 1e-6 and abs(nrev['kn2'] - 0.0042) < 1e-12 and abs(nrev['nmincnsoil'] - 29.73) < 1e-9, nrev
SOILKEYS = list(KDC.values()) + S2D + D2M
for kk in SOILKEYS: assert mkround.getv(V1/'parameters/cmt_calparbgc.txt', cmt, kk) == mkround.getv(pf0, cmt, kk), ('V1_05 soil key differs', kk)
members = []; names = []
for i, (role, m, extra) in enumerate(plan, start=1):
    name = '%s_%02d' % (TAG, i); assert not (ROOT/name).exists(), name
    D = mkround.build(name, base, cmt, {}, 'hybrid_step3_soil_wave8_B1_CMT06', root=ROOT); pf = D/'parameters/cmt_calparbgc.txt'; sf = D/'parameters/cmt_bgcsoil.txt'
    if extra == 'veg05':
        shutil.copy2(V1/'parameters/cmt_calparbgc.txt', pf); shutil.copy2(V1/'parameters/cmt_bgcvegetation.txt', D/'parameters/cmt_bgcvegetation.txt')
    new = {}
    for kk, key in KDC.items(): new[key] = v0[kk]*m[kk]
    for kk in S2D: new[kk] = min(1.0, s0[kk]*m['s2df'])
    for kk in D2M: new[kk] = min(1.0, d0[kk]*m['d2mf'])
    for key, v in new.items():
        mkround.edit(pf, cmt, key, lambda x, y=v: [y]); assert abs(mkround.getv(pf, cmt, key)[0] - v) <= 1e-6*abs(v) + 1e-15, (name, key)
    if extra == 'nrev':
        mkround.edit(pf, cmt, 'micbnup:', lambda x, y=nrev['micbnup']: [y]); mkround.edit(sf, cmt, 'kn2:', lambda x, y=nrev['kn2']: [y]); mkround.edit(sf, cmt, 'nmincnsoil:', lambda x, y=nrev['nmincnsoil']: [y])
    # every other line identical to 09 (or to V1_05 for the veg05 member)
    ref_pf = (V1/'parameters/cmt_calparbgc.txt') if extra == 'veg05' else pf0
    a = pf.read_text().splitlines(); b = ref_pf.read_text().splitlines(); assert len(a) == len(b)
    pat = r'kdc(rawc|soma|sompr|somcr):|s2df(rawc|soma|sompr|somcr):|d2mf(rawc|soma|sompr|somcr):' + (r'|micbnup:' if extra == 'nrev' else '')
    dl = [j for j in range(len(a)) if a[j] != b[j]]; assert all(re.search(pat, a[j]) for j in dl), (name, [a[j] for j in dl if not re.search(pat, a[j])])
    a = sf.read_text().splitlines(); b = sf0.read_text().splitlines(); dl = [j for j in range(len(a)) if a[j] != b[j]]
    assert all(re.search(r'kn2:|nmincnsoil:', a[j]) for j in dl) and (len(dl) == 0 or extra == 'nrev'), (name, 'bgcsoil', dl)
    for fn in sorted(q.name for q in (base/'parameters').iterdir()):
        if fn in ('cmt_calparbgc.txt', 'cmt_bgcsoil.txt'): continue
        refd = V1 if (extra == 'veg05' and fn == 'cmt_bgcvegetation.txt') else base
        assert (D/'parameters'/fn).read_bytes() == (refd/'parameters'/fn).read_bytes(), (name, fn)
    c = json.load(open(D/'config.js')); assert c['model_settings'] == c0cfg['model_settings'] and c['stage_settings'] == c0cfg['stage_settings'], name
    c['model_settings']['bnf_rootzone_frac'] = round(m['f'], 6); c['model_settings']['moss_avln_transfer_k'] = round(m['k'], 6); c['IO']['output_spec_file'] = str(SPEC)
    txt = json.dumps(c, indent=2); (D/'config.js').write_text(txt)
    others = set(re.findall(r'/(?:runs|tests/step3B1_check)/([A-Za-z0-9_]+?)/', txt)) - {name}; assert not others, others
    meta = json.load(open(D/'pilot_meta.json')); meta.update(hybrid_step=3, iteration='S3B1', multB1=m, extra=extra, base_member=BASEN, role=role, binary='bin_S3B1/dvmdostem sha dfbbb2b30c92af66'); json.dump(meta, open(D/'pilot_meta.json', 'w'))
    mm = dict(idx=i, name=name, centre='S2HM2_CMT06_22', role=role + ('+' + extra if extra else ''), **{kk + '_x': m[kk] for kk in KEYS if kk not in ('f', 'k')}, f=m['f'], k=m['k'],
              kdcrawc=new['kdcrawc:'], kdcsoma=new['kdcsoma:'], kdcsompr=new['kdcsompr:'], kdcsomcr=new['kdcsomcr:'], s2dfsoma=new['s2dfsoma:'], d2mfsoma=new['d2mfsoma:'],
              s2df_mult=10.0*m['s2df'], d2mf_mult=10.0*m['d2mf'], kdcsompr_mult=3.0*m['kdcsompr'], micbnup_mult=(nrev['micbnup']/(nrev['micbnup']/0.75) if extra == 'nrev' else 0.625), rmf_mult=1.0, cap_m=0.0,
              kn2_mult=(1.0 if extra == 'nrev' else 5.592), nmcn_mult=(1.0 if extra == 'nrev' else 1.347))
    members.append(mm); names.append(name)
print('idx role         kdcrawc_x kdcsoma_x kdcsompr_x kdcsomcr_x s2df_x d2mf_x    f     k')
for mm in members: print('%02d  %-12s %8.2f %8.2f %9.2f %9.3f %6.2f %6.2f %5.2f %5.3f' % (mm['idx'], mm['role'], mm['kdcrawc_x'], mm['kdcsoma_x'], mm['kdcsompr_x'], mm['kdcsomcr_x'], mm['s2df_x'], mm['d2mf_x'], mm['f'], mm['k']))
if CHECK: print('CHECK members built in', ROOT); sys.exit(0)
des = dict(cmt=6, step=3, iteration='S3B1', note='all members = S3L6_CMT06_09 copy + soil C edits + bnf_rootzone_frac / moss_avln_transfer_k; LHS seed %d' % SEED, centres=['S2HM2_CMT06_22'], base_member=BASEN,
           reference='~/tem-dev/bnf_layer/runs/GEN_f05', control='S3L5_CMT06_00', ranges=dict(RNG, log_uniform=LOGK), base_values=dict(v0, s2df=s0, d2mf=d0), spec=SPEC.name, members=members,
           run_args='--force-cmt 6 -p 100 -e 2000 -s 250 -t 115 -n 0', binary='bin_S3B1/dvmdostem (bnf-input-rooted-layer 6979203a, sha dfbbb2b30c92af66)',
           controls_note='no in-wave control: reference = GEN_f05 (bnf_rootzone_frac 0.5 on S3L6_09, same binary), control 00 = S3L5_CMT06_00 (campaign binary, routing off); S3L6_CMT06_09 also scored; table columns s2df_x/d2mf_x/kdcsp_x are vs the ORIGINAL centre (09 = 10/10/3)')
json.dump(des, open(HY/('design_%s.json' % TAG), 'w'), indent=1)
open(HY/('jobs_%s.txt' % TAG), 'w').write(''.join('%s %s\n' % (n, des['run_args']) for n in names)); print(TAG, 'built', len(names))
