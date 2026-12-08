import glob, os, numpy as np, netCDF4
H = os.path.expanduser("~")
for d in sorted(glob.glob(H + "/dvmdostem-input-catalog/*/")):
    f = d + "vegetation.nc"
    if not os.path.exists(f): f2 = glob.glob(d + "*/vegetation.nc") + glob.glob(d + "**/vegetation.nc", recursive=True); f = f2[0] if f2 else None
    if not f: print(os.path.basename(d.rstrip("/"))[-60:], "no vegetation.nc"); continue
    try:
        v = netCDF4.Dataset(f); a = np.ma.filled(v.variables["veg_class"][:], -1)
        u, c = np.unique(a[a >= 0], return_counts=True)
        lat = np.ma.filled(v.variables["lat"][:]).ravel(); lon = np.ma.filled(v.variables["lon"][:]).ravel()
        print(os.path.basename(d.rstrip("/"))[24:80], f"lat {lat.min():.2f}..{lat.max():.2f} lon {lon.min():.2f}..{lon.max():.2f}", dict(zip(u.tolist(), c.tolist())))
    except Exception as e: print(os.path.basename(d.rstrip('/')), "err", str(e)[:50])
