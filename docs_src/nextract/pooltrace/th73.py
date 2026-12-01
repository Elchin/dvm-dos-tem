import netCDF4 as nc, numpy as np, os
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
print(sorted(os.listdir(T+"N2_T_INITA_P1/output"))[:80])
for s in ("INITA_P1","RBLD_F1","GRID_B6","INITM_P1"):
    for st in ("eq","sp"):
        f=T+"N2_T_%s/output/restart-%s.nc"%(s,st)
        if not os.path.exists(f): continue
        r=nc.Dataset(f); g=lambda v: np.ma.filled(r[v][:].astype(float),np.nan).reshape(-1)
        dz=g("DZsoil"); ty=g("TYPEsoil"); n=int((dz>0).sum()); dz=dz[:n]; ty=ty[:n]
        print(s,st,"n",n,"moss %.3f fibric %.3f humic %.3f organic(total) %.3f"%(dz[ty==0].sum(),dz[ty==1].sum(),dz[ty==2].sum(),dz[ty<=2].sum()), "types",ty.astype(int).tolist())
