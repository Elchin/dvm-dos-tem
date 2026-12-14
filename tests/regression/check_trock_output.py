#!/usr/bin/env python3
"""tipmip: check the rock-layer outputs (TROCK, ROCKDEPTH, ROCKDZ) of one dvmdostem run.
usage: check_trock_output.py OUTPUT_DIR [STAGE]      (STAGE default tr; exit 0 = all checks pass)
Checks, for every run-mask pixel (cells with any non-fill TROCK value):
  * TROCK_<res>_<stage>.nc has dims (time, rocklayer, y, x) with rocklayer = 5 and the expected
    number of time steps (yearly n, monthly 12n, daily 365n); no fill at run pixels;
  * values are temperatures (-60 < T < 40 degC);
  * if ROCKDZ is present: thickness 2, 4, 8, 16, 20 m (layerconst.h ROCKTHICK);
  * if ROCKDEPTH (+ROCKDZ) present: layers stack (top[k+1] = top[k] + dz[k]); with LAYERDZ
    (same resolution) the first rock layer starts at the bottom of the soil column;
  * restart-<stage>.nc TSrock equals the last TROCK value bit for bit if TROCK is daily
    (monthly/yearly TROCK are means, so only reported)."""
import sys, os, glob, numpy as np, netCDF4 as nc
ROCKTHICK = [2.0, 4.0, 8.0, 16.0, 20.0]
out = sys.argv[1]; st = sys.argv[2] if len(sys.argv) > 2 else 'tr'
fails = []
def f(name):
    m = sorted(glob.glob(os.path.join(out, f'{name}_*_{st}.nc')))
    return m[0] if m else None
tf = f('TROCK')
if tf is None: print(f'FAIL: no TROCK_*_{st}.nc in {out}'); sys.exit(1)
res = tf.split('_')[-2]
D = nc.Dataset(tf); v = D['TROCK']
if v.dimensions != ('time', 'rocklayer', 'y', 'x'): fails.append(f'TROCK dims {v.dimensions}')
if len(D.dimensions['rocklayer']) != 5: fails.append('rocklayer != 5')
if v.units != 'degree_C': fails.append(f'units {v.units}')
T = np.ma.masked_equal(np.ma.filled(v[:], -9999.0), -9999.0)
nt = T.shape[0]; per = {'yearly': 1, 'monthly': 12, 'daily': 365}[res]
if nt % per: fails.append(f'{nt} time steps not a multiple of {per}')
pix = [(y, x) for y in range(T.shape[2]) for x in range(T.shape[3]) if T[:, :, y, x].count() > 0]
if not pix: fails.append('no run pixel with TROCK values')
for (y, x) in pix:
    t = T[:, :, y, x]
    if np.ma.count_masked(t): fails.append(f'({y},{x}) {np.ma.count_masked(t)} fill values')
    if t.min() <= -60 or t.max() >= 40: fails.append(f'({y},{x}) TROCK out of range {t.min()}..{t.max()}')
geo = {}
for g in ('ROCKDZ', 'ROCKDEPTH', 'LAYERDZ'):
    p = f(g)
    if p: geo[g] = (p.split('_')[-2], np.ma.filled(nc.Dataset(p)[g][:].astype(float), np.nan))
if 'ROCKDZ' in geo:
    for (y, x) in pix:
        if not np.all(geo['ROCKDZ'][1][:, :, y, x] == np.array(ROCKTHICK)): fails.append(f'({y},{x}) ROCKDZ != {ROCKTHICK}')
if 'ROCKDEPTH' in geo and 'ROCKDZ' in geo and geo['ROCKDEPTH'][0] == geo['ROCKDZ'][0]:
    z, dz = geo['ROCKDEPTH'][1], geo['ROCKDZ'][1]
    for (y, x) in pix:
        if not np.allclose(z[:, 1:, y, x], z[:, :-1, y, x] + dz[:, :-1, y, x], rtol=0, atol=1e-9): fails.append(f'({y},{x}) ROCKDEPTH does not stack')
        if 'LAYERDZ' in geo and geo['LAYERDZ'][0] == geo['ROCKDEPTH'][0]:
            if not np.allclose(z[:, 0, y, x], np.nansum(geo['LAYERDZ'][1][:, :, y, x], 1), rtol=0, atol=1e-9):
                fails.append(f'({y},{x}) ROCKDEPTH[0] != soil column bottom (sum LAYERDZ)')
rp = os.path.join(out, f'restart-{st}.nc')
if os.path.exists(rp):
    TS = nc.Dataset(rp)['TSrock'][:]
    for (y, x) in pix:
        last = np.asarray(T[-1, :, y, x]); rs = np.asarray(TS[y, x])
        d = float(np.abs(last - rs).max())
        if res == 'daily' and not np.array_equal(last, rs): fails.append(f'({y},{x}) restart TSrock != last daily TROCK (max diff {d})')
        print(f'  ({y},{x}) restart TSrock {np.round(rs, 3)} vs last {res} TROCK {np.round(last, 3)}: max |diff| {d:.3g}')
print(f'{tf}: res={res} shape={T.shape} pixels={pix} geometry={sorted(geo)}')
print('PASS' if not fails else 'FAIL: ' + '; '.join(fails[:20]))
sys.exit(1 if fails else 0)
