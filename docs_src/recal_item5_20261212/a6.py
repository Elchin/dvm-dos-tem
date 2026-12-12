
import netCDF4 as nc, numpy as np
from pathlib import Path
R=Path.home()/'tem-dev/recal_fixes_work/tests/runs5'
for s in ('CMT55','CMT06'):
    for tag in ('off','on'):
        o=R/f'I_{s}_{tag}'/'output'
        v={k:float(np.ma.filled(nc.Dataset(o/f'{k}_yearly_tr.nc')[k][:],np.nan)[-1,0,0]) for k in ('SHLWC','DEEPC','MINEC','ORGN','AVLN') if (o/f'{k}_yearly_tr.nc').exists()}
        g=float(np.ma.filled(nc.Dataset(o/'GPP_monthly_tr.nc')['GPP'][:],np.nan)[-12:,0,0].sum()) if (o/'GPP_monthly_tr.nc').exists() else None
        print(s,tag,{k:round(x,1) for k,x in v.items()},'GPP',g)
