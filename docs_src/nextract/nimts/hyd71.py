import sys; sys.path.insert(0,"/home/ejafarov/tem-dev/rts/tests/regression")
from identdir import compare_dirs
from pathlib import Path
import netCDF4 as nc, numpy as np
nf,d=compare_dirs(Path("regr71/B/main/output"),Path("regr71/C/main/output")); print(nf,len(d)); print(" ".join(sorted(x.split(":")[0].replace("_sc.nc","") for x in d)))
def g(k,v,fr): return np.ma.filled(nc.Dataset("regr71/%s/main/output/%s_%s_sc.nc"%(k,v,fr))[v][:],np.nan).astype(float)
for v,fr in (("ALD","yearly"),("TLAYER","monthly"),("LWCLAYER","monthly"),("QRUNOFF","monthly"),("EET","monthly"),("LAI","monthly"),("AVLN","yearly")):
    a=g("B",v,fr); b=g("C",v,fr); m=(np.abs(a)<1e20)&(np.abs(b)<1e20)
    print(v,"max|d|=%.3g mean|d|=%.3g mean|B|=%.3g"%(np.nanmax(np.abs(a-b)[m]),np.nanmean(np.abs(a-b)[m]),np.nanmean(np.abs(a)[m])))
