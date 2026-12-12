
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
R=Path.home()/'tem-dev/recal_fixes_work/tests/runs'
def cmp(a,b):
    A=R/a/'output'; B=R/b/'output'
    fa={p.name for p in A.glob('*.nc')}; fb={p.name for p in B.glob('*.nc')}
    diff=[]; nvar=0
    for f in sorted(fa&fb):
        da=nc.Dataset(A/f); db=nc.Dataset(B/f)
        for v in da.variables:
            if v=='total_runtime': continue
            x=np.ma.filled(da[v][:].astype(float) if da[v].dtype.kind in 'fiu' else np.zeros(1), np.nan)
            y=np.ma.filled(db[v][:].astype(float) if v in db.variables and db[v].dtype.kind in 'fiu' else np.full(1,-1.234), np.nan)
            nvar+=1
            if x.shape!=y.shape or not np.array_equal(x,y,equal_nan=True):
                d=float(np.nanmax(np.abs(x-y))) if x.shape==y.shape else 'shape'
                diff.append((f,v,d))
    return dict(pair=f'{a} vs {b}', files_common=len(fa&fb), only_a=sorted(fa-fb), only_b=sorted(fb-fa), vars_compared=nvar, n_diff=len(diff), first_diffs=diff[:6])
for a,b in [('A_old_def','B_new_def'),('A_old_def','B2_new_def_explicit0'),('A_old_sci','B_new_sci'),('C_rev_def','C_new_tranleg'),('B_new_def','C_new_tranleg'),('B_new_def','D_new_brx')]:
    print(json.dumps(cmp(a,b)))
