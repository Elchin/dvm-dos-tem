import subprocess, os, glob, numpy as np, netCDF4, json, sys
H = os.path.expanduser("~")
roots = [H+"/tem-dev/hg_t1", H+"/tem-dev/hg_t2", H+"/tem-dev/hg_t3", H+"/tem-dev/nextract", H+"/stageE_wetland", H+"/tvc_hpc_daily", H+"/tvc_hpc_mip", H+"/tem-dev/wet-work", H+"/tem-dev/moss-work", H+"/cal-cmt06", H+"/cal-gydan", H+"/tem-dev/cal-cmt06"]
files = []
for r in roots:
    if not os.path.isdir(r): continue
    p = subprocess.run(["timeout","40","find",r,"-maxdepth","8","-name","NLOST_yearly_sc.nc"],capture_output=True,text=True)
    files += p.stdout.split()
print(len(files), "NLOST files", flush=True)
seen = {}
for f in sorted(files):
    out = os.path.dirname(f); st = os.path.dirname(out); 
    try:
        d = netCDF4.Dataset(f); x = np.ma.filled(d.variables["NLOST"][:].astype(float), np.nan)
    except Exception as e: continue
    xx = x.reshape(x.shape[0], -1).sum(1)
    cfg = st + "/config/config.js"; cmt = ""; lat = ""
    for vf in glob.glob(st + "/input/vegetation.nc") + glob.glob(st + "/../input/vegetation.nc"):
        try:
            v = netCDF4.Dataset(vf); a = np.ma.filled(v.variables["veg_class"][:], -1); cmt = sorted(set(int(t) for t in np.unique(a) if t >= 0)); 
            lat = f"{float(np.ma.filled(v.variables['lat'][:]).ravel()[0]):.2f},{float(np.ma.filled(v.variables['lon'][:]).ravel()[0]):.2f}"
        except Exception as e: pass
        break
    print(f"{f.replace(H,'~')} n={len(xx)} mean={np.nanmean(xx):.3f} last={xx[-1]:.3f} max={np.nanmax(xx):.3f} cmt={cmt} latlon={lat}", flush=True)
