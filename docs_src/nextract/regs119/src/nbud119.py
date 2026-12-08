import netCDF4, numpy as np, sys, glob
def rd(p, v):
    d = netCDF4.Dataset(p); x = d.variables[v][:]; x = np.ma.filled(x.astype(float), np.nan); return x
def ann(p, v, monthly):
    x = rd(p, v)
    # sum over any non-time axes (PFT/layer), keep time (axis 0); monthly -> yearly sum of 12 months for flux, mean for pools
    t = x.shape[0]; x = x.reshape(t, -1); x = np.nansum(x, axis=1)
    return x
out = sys.argv[1]
def f(n): return glob.glob(f"{out}/{n}_*_sc.nc")[0]
res = {}
for v, m in [("NINPUT",0),("NLOST",0),("AVLN",0),("ORGN",0),("VEGNSTR",0),("VEGNTOT",0),("INGPP",1),("GPP",1),("INNPP",1),("NPP",1),("NETNMIN",1),("NIMMOB",1),("NUPTAKEST",1),("NUPTAKELAB",1),("NRESORB",1)]:
    try: a = ann(f(v), v, m)
    except Exception as e: res[v] = str(e)[:60]; continue
    if m: a = a[:len(a)//12*12].reshape(-1, 12).sum(1) if v not in ("AVLN",) else a
    res[v] = a
yrs = len(res["NINPUT"]); print("years", yrs)
def s(v): a = res[v]; return f"{v}: y1 {a[0]:.3f} y10 {a[min(9,len(a)-1)]:.3f} last {a[-1]:.3f} mean {np.nanmean(a):.3f}" if not isinstance(a,str) else f"{v}: {a}"
for v in res: print(s(v))
ing, g = res["INGPP"], res["GPP"]; print("INGPP/GPP mean", np.nanmean(ing/g), "INNPP/NPP", np.nanmean(res["INNPP"]/res["NPP"]))
print("NLOST/NINPUT mean", np.nanmean(res["NLOST"]/res["NINPUT"]), "NLOST/(NUPTAKE tot)", np.nanmean(res["NLOST"]/(res["NUPTAKEST"]+res["NUPTAKELAB"])))
print("net N change ORGN last-first", res["ORGN"][-1]-res["ORGN"][0])
