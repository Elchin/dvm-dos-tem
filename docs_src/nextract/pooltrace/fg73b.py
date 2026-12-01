import netCDF4 as nc, numpy as np, os, json
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
r=nc.Dataset(T+"N2_T_INITA_P1/output/restart-eq.nc")
rf=np.ma.filled(r["rootfrac"][:,:7,0,0].astype(float),np.nan)
np.set_printoptions(linewidth=200,precision=3,suppress=True)
print("root-layer(0.1 m, rows 0..9) x PFT(0..6)"); print(rf)
print("cumulative to 1 m by pft:",np.nansum(rf,0))
j=json.load(open("/tmp/fg73.json")); j["rootfrac_pft"]=np.nan_to_num(rf).tolist(); j.pop("rootfrac",None); json.dump(j,open("/tmp/fg73.json","w"))
for v in ("vegcov","vegtype","cmttype"):
    if v in r.variables: print(v,np.ma.filled(r[v][:].astype(float),np.nan).reshape(-1)[:10])
