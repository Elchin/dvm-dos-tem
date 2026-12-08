# §125 item 1: per-layer C:N trajectories on the RI and REF 300-yr chains (existing output; analysis only)
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
def rd(s, v):
    a = np.ma.filled(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan
    return a[:, :, 0, 0] if a.ndim == 4 else a[:, 0, 0]
res = {}
for arm, ss in CH.items():
    C = np.concatenate([sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in ss])
    N = np.concatenate([rd(s, "ORGN") for s in ss]); T = np.concatenate([rd(s, "LAYERTYPE") for s in ss]); Z = np.concatenate([rd(s, "LAYERDZ") for s in ss])
    nl = 12; CN = C[:, :nl] / N[:, :nl]
    res[arm] = dict(C=C[:, :nl].tolist(), N=N[:, :nl].tolist(), T=T[:, :nl].tolist(), Z=Z[:, :nl].tolist())
    print(arm, "shape", C.shape)
    print(" layer type @y1/y150/y300:", [list(np.nan_to_num(T[y - 1, :nl], nan=-1).astype(int)) for y in (1, 150, 300)])
    print(" layer dz@y300:", np.round(Z[299, :nl], 3))
    for y0, y1 in ((1, 10), (51, 60), (101, 110), (151, 160), (201, 210), (241, 250), (291, 300)):
        print(" y%d-%d CN L1..L9:" % (y0, y1), np.round(np.nanmean(CN[y0 - 1:y1], 0)[:9], 1), " L4-6 type", np.round(np.nanmean(T[y0 - 1:y1, 3:6], 0), 1))
    # slopes y201-300 per layer (CN, C, N) in %/100yr
    t = np.arange(200, 300); out = []
    for i in range(nl):
        def sl(x):
            m = ~np.isnan(x[200:300]);
            return 100 * np.polyfit(t[m], x[200:300][m], 1)[0] * 100 / np.nanmean(x[200:300]) if m.sum() > 20 and np.nanmean(x[200:300]) else np.nan
        out.append((sl(CN[:, i]), sl(C[:, i]), sl(N[:, i])))
    print(" slope %/100yr y201-300 (CN, C, N) L1..L9:", [tuple(round(float(v), 1) for v in o) for o in out[:9]])
    # totals L4-6 and L1-3 (C:N of sums), y201-300 mean; C and N stock
    for nm, sl_ in (("L1-3", slice(0, 3)), ("L4-6", slice(3, 6)), ("L7-9", slice(6, 9))):
        c = np.nansum(C[:, sl_], 1); n = np.nansum(N[:, sl_], 1)
        print(" %s sum-C:N y1/100/200/300(10yr mean):" % nm, [round(float(np.mean(c[a:a + 10] / n[a:a + 10])), 1) for a in (0, 90, 190, 290)], "C", round(float(c[290:300].mean())), "N", round(float(n[290:300].mean()), 1), "C y201-300 slope %/100yr", round(float(np.polyfit(np.arange(100), c[200:300], 1)[0] * 100 / c[200:300].mean() * 100), 2), "N slope", round(float(np.polyfit(np.arange(100), n[200:300], 1)[0] * 100 / n[200:300].mean() * 100), 2))
json.dump(res, open(sys.argv[1], "w"))
