import netCDF4 as nc, numpy as np, os
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def L(s,v): 
    d=nc.Dataset(T+"N2_T_%s/output/%s_yearly_eq.nc"%(s,v)); a=np.ma.filled(d[v][:],np.nan).astype(float); a[a<-1e30]=np.nan; return a
for v in ("SHLWC","VEGC","NPP","LAI","GPP"):
    row=[]
    for s in ("RBLD_F1","INITA_P1","INITM_P1"):
        a=L(s,v); a=a.reshape(a.shape[0],-1)
        row.append("%s %.3f"%(s,np.nansum(a[950:1000],axis=1).mean() if a.shape[1]<=1 else np.nansum(a[950:1000],axis=1).mean()))
    print(v,"y950-999 sum over pft/layers:",row, "shape",L("RBLD_F1",v).shape)
