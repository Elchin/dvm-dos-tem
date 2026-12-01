import numpy as np, sys
from netCDF4 import Dataset
T="/home/ejafarov/tem-dev/hg_t2/"
arm=sys.argv[1]; yrs=[int(x) for x in sys.argv[2].split(",")]; vs=sys.argv[3].split(",")
for v in vs:
    d=Dataset(T+f"sites2/N2_T_GRID_{arm}/output/{v}_yearly_eq.nc"); a=np.array(d.variables[v][:],dtype=float)[...,0,0]; a[a<-1e30]=np.nan
    print(v,"(layers 0-21) by year")
    for y in yrs: print(" ",y," ".join(f"{x:7.2f}" if abs(x)<1e4 else f"{x:7.0f}" for x in a[y,:12]))
