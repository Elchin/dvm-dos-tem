
import sys, numpy as np, netCDF4 as nc
from pathlib import Path
# layer_diag.py RUNDIR [RUNDIR...] : last eq year layer profile of AVLN (Dec and annual mean), layer type, dz; BNF/NINPUT/NETNMIN annual
for a in sys.argv[1:]:
    D = Path(a)/'output'
    def ld(v, f='monthly', st='eq'):
        p = D/('%s_%s_%s.nc' % (v, f, st))
        if not p.exists(): return None, None
        d = nc.Dataset(p); x = np.ma.filled(d[v][:].astype(float), np.nan); return x, d[v].dimensions
    av, dm = ld('AVLN'); ty, _ = ld('LAYERTYPE'); dz, _ = ld('LAYERDZ')
    print('==', a, 'AVLN dims', dm, None if av is None else av.shape)
    if av is not None and av.ndim == 4:
        am = np.nanmean(av[-12:, :, 0, 0], 0); ad = av[-1, :, 0, 0]; t = ty[-1, :, 0, 0]; z = dz[-1, :, 0, 0]
        n = int(np.sum(z > 0))
        print(' layer type   dz(m)   AVLN_dec  AVLN_mean')
        for i in range(min(n, 12)): print(' %4d %4d %7.3f %9.4f %9.4f' % (i, t[i], z[i], ad[i], am[i]))
        print(' total AVLN dec %.4f  layer0 %.4f  layers>=1 %.4f' % (np.nansum(ad[:n]), ad[0], np.nansum(ad[1:n])))
    for v in ('BNF', 'NINPUT', 'NETNMIN', 'NUPTAKEST', 'NUPTAKELAB', 'GPP'):
        x, dm = ld(v)
        if x is None: print(' ', v, 'absent'); continue
        y = np.nansum(x.reshape(x.shape[0], -1), 1)
        print('  %-10s last10yr mean annual %.4f   dims %s' % (v, y.reshape(-1, 12).sum(1)[-10:].mean(), dm))
