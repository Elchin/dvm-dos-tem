import netCDF4 as nc, numpy as np, os, json, pandas as pd
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
out={}
r=nc.Dataset(T+"N2_T_INITA_P1/output/restart-eq.nc")
dz=np.ma.filled(r["DZsoil"][:].astype(float),np.nan).reshape(-1); n=int((dz>0).sum()); dz=dz[:n]
rf=np.ma.filled(r["rootfrac"][:].astype(float),np.nan)  # [layer? , pft,..]
print("rootfrac shape",rf.shape)
rf=rf.reshape(rf.shape[0],rf.shape[1],-1)[...,0] if rf.ndim>2 else rf
print(np.round(rf[:n],3))
vc=np.ma.filled(r["vegcov"][:].astype(float),np.nan).reshape(-1) if "vegcov" in r.variables else None
print("vegcov",vc)
out["dz"]=dz.tolist(); out["rootfrac"]=np.nan_to_num(rf[:n]).tolist()
def L(s,v):
    d=nc.Dataset(T+"N2_T_%s/output/%s_yearly_eq.nc"%(s,v)); a=np.ma.filled(d[v][:],np.nan).astype(float)[...,0,0]; a[a<-1e30]=np.nan; return a
for lab,s in (("A","INITA_P1"),("M1","INITM_P1"),("F1","RBLD_F1")):
    out["avln_"+lab]=np.nanmean(L(s,"AVLN")[950:1000],0)[:n].tolist(); out["nm_"+lab]=np.nanmean(L(s,"NETNMIN")[950:1000],0)[:n].tolist()
d=pd.read_csv(T+"N2_T_DP1_R/output/diag_layer_nstate.csv"); d=d[(d.il>0)&(d.yr>=100)&(d.yr<500)]
w=d[(d.liq>0)&(d.ts>0)]; ald=w.groupby("yr").apply(lambda g:(g.z+g.dz).max()); out["B6_ald"]=ald.describe().to_dict(); out["B6_ald_series"]=ald.tolist()
# month of max ts>0 thaw: frac of year mean thaw depth by month
mm=w.groupby(["yr","m"]).apply(lambda g:(g.z+g.dz).max()).groupby("m").mean(); out["B6_thaw_by_month"]=mm.to_dict()
json.dump(out,open("/tmp/fg73.json","w")); print(out["B6_ald"], out["B6_thaw_by_month"])
