
import sys, numpy as np, netCDF4 as nc
from pathlib import Path
# idcmp.py RUN_A RUN_B : NaN-aware exact comparison of every variable in every common output file (except run_status.nc)
A = Path(sys.argv[1])/'output'; Bd = Path(sys.argv[2])/'output'
fa = {p.name for p in A.glob('*.nc')} - {'run_status.nc'}; fb = {p.name for p in Bd.glob('*.nc')} - {'run_status.nc'}
common = sorted(fa & fb); nvar = nid = 0; bad = []
for f in common:
    a = nc.Dataset(A/f); b = nc.Dataset(Bd/f)
    for k in a.variables:
        if k not in b.variables: bad.append(f + ':' + k + ':missing'); continue
        x = a[k][:]; y = b[k][:]; nvar += 1
        if x.dtype.kind in 'fiu':
            xf = np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan); yf = np.ma.filled(np.ma.asarray(y).astype('float64'), np.nan)
            ok = xf.shape == yf.shape and np.array_equal(xf, yf, equal_nan=True)
        else: ok = np.array_equal(np.ma.filled(x, 0), np.ma.filled(y, 0))
        nid += int(ok)
        if not ok: bad.append(f + ':' + k)
    a.close(); b.close()
print('%s vs %s: files common %d (only A %d, only B %d), variables %d, identical %d, differing %s' % (sys.argv[1].split('/')[-1], sys.argv[2].split('/')[-1], len(common), len(fa - fb), len(fb - fa), nvar, nid, bad[:10]))
if fa ^ fb: print('  not common:', sorted(fa ^ fb)[:10])
