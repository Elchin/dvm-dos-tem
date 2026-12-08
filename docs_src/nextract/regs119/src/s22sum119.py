import netCDF4, numpy as np, glob, os, sys
H = os.path.expanduser("~")
def load(d, v):
    fs = glob.glob(f"{d}/{v}_*_sc.nc") + glob.glob(f"{d}/{v}_*_tr.nc")
    if not fs: return None
    fs = sorted(fs); a = []
    for f in fs:
        x = np.ma.filled(netCDF4.Dataset(f).variables[v][:].astype(float), np.nan); a.append(x.reshape(x.shape[0], -1))
    return a
def yrsum(x, monthly):
    x = np.nansum(x, axis=1) if x.shape[1] > 1 else x[:, 0]
    return x[: len(x) // 12 * 12].reshape(-1, 12).sum(1) if monthly else x
for pat in sys.argv[1:]:
    for out in sorted(glob.glob(pat)):
        try:
            r = {}
            for v, m in [("NLOST",0),("NINPUT",0),("AVLN",0),("ORGN",0),("GPP",1),("INGPP",1),("NPP",1)]:
                a = load(out, v)
                if a is None: raise RuntimeError("missing " + v)
                r[v] = np.concatenate([yrsum(x, m) for x in a[-1:]])
            n = len(r["GPP"])
            print(out.replace(H, "~")[-95:], f"yrs={n} NLOST={np.nanmean(r['NLOST'][-10:]):.3f} NINPUT={np.nanmean(r['NINPUT'][-10:]):.3f} AVLN={np.nanmean(r['AVLN'][-10:]):.2f} ORGN={np.nanmean(r['ORGN'][-10:]):.0f} GPP={np.nanmean(r['GPP'][-10:]):.0f} INGPP/GPP={np.nanmean(r['INGPP'][-10:])/np.nanmean(r['GPP'][-10:]):.3f}")
        except Exception as e: print(out[-80:], "ERR", str(e)[:50])
