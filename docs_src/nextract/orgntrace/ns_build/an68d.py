import numpy as np, os
from netCDF4 import Dataset
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
for k,s in [("F1","N2_T_RBLD_F1"),("F0","N2_T_RBLD_F0"),("B1","N2_T_GRID_B1"),("B2","N2_T_GRID_B2"),("B4","N2_T_GRID_B4"),("B5","N2_T_GRID_B5"),("B6","N2_T_GRID_B6"),("B7","N2_T_GRID_B7"),("B8","N2_T_GRID_B8")]:
    d=Dataset(T+s+"/output/ORGN_yearly_eq.nc"); O=np.array(d.variables["ORGN"][:],float)[...,0,0]; nl=(O>0.01).sum(1)
    ch=np.flatnonzero(np.diff(nl)!=0)+1; last=ch[-1] if len(ch) else -1
    print(f"{k:3s} eq nl at y899/y999 {nl[899]}/{nl[999]}; switches in y900-999: {int(((ch>=900)).sum())}; last switch y{last}; passes 'no switch in last 100 eq yr': {'YES' if last<900 else 'NO'}")
