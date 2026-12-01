import numpy as np, sys
from netCDF4 import Dataset
T="/home/ejafarov/tem-dev/hg_t2/"
arm=sys.argv[1]; a0=int(sys.argv[2]); a1=int(sys.argv[3]); st=int(sys.argv[4])
def g(v):
    d=Dataset(T+f"sites2/N2_T_GRID_{arm}/output/{v}_yearly_eq.nc"); a=np.array(d.variables[v][:],dtype=float)[...,0,0]; a[a<-1e30]=np.nan; return a
A=g("AVLN"); O=g("ORGN"); R=g("SOMRAWC"); N=g("NETNMIN")
print("yr  AVLNtot  top5   argmax(AVLN layer) its value | n_org_layers(ORGN>0) | first deep layer ORGN (idx4) | layers with ORGN>0")
for y in range(a0,a1,st):
    k=int(np.nanargmax(A[y])); nl=int((O[y]>0.01).sum()); 
    print(f"{y:4d} {np.nansum(A[y]):6.2f} {np.nansum(A[y,:5]):6.3f}  L{k:2d} {A[y,k]:6.3f} | {nl:2d} | {O[y,4]:7.1f} {O[y,5]:7.1f} | RAWC>0 layers {int((R[y]>0.01).sum())}")
