import netCDF4 as nc, numpy as np, os
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def Y(s,v):
    d=nc.Dataset(T+"N2_T_%s/output/%s_yearly_eq.nc"%(s,v)); a=np.ma.filled(d[v][:],np.nan).astype(float); a[a<-1e30]=np.nan; a=a.reshape(a.shape[0],-1); return np.nansum(a,axis=1)
for s in ("RBLD_F1","INITA_P1","INITM_P1"):
    print(s,{v:round(float(Y(s,v)[950:1000].mean()),4) for v in ("NINPUT","NLOST","NUPTAKEST","NUPTAKELAB","NUPTAKEORG","NETNMIN","NIMMOB")})
