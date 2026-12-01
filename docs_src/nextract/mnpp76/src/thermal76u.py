#!/usr/bin/env python3
"""MOSSNPP (section 76): thermal sensitivity of the fixed 1 cm vs mode 2 moss (sp40 from the same F1 restart-eq): ALD, temperature at fixed depths (from the moss top), JJA / DJF / annual, years 21-40."""
import json, sys, numpy as np, netCDF4
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"
def rd(s, v, k):
    a = np.ma.filled(netCDF4.Dataset(S2 / f"N2_T_MNPP_{s}" / "output" / f"{v}_{k}_sp.nc").variables[v][:].astype(float), np.nan); return a
res = {}
for s in ("U0", "U2D", "U22"):
    ald = rd(s, "ALD", "yearly")[:, 0, 0]; mdz = rd(s, "MOSSDZ", "yearly")[:, 0, 0]
    dz = rd(s, "LAYERDZ", "yearly")[20:, :, 0, 0].mean(axis=0); top = np.concatenate([[0], np.cumsum(dz)[:-1]]); mid = top + dz / 2
    T = rd(s, "TLAYER", "monthly")[:, :, 0, 0]  # time, layer
    T = T[240:]  # years 21-40
    Tm = T.reshape(-1, 12, T.shape[1])
    depths = [0.02, 0.05, 0.10, 0.20, 0.30, 0.50]
    def at(M): return {f"{d:.2f}": float(np.interp(d, mid[np.isfinite(mid)], M[np.isfinite(mid)])) for d in depths}
    ann = Tm.mean(axis=(0, 1)); jja = Tm[:, 5:8].mean(axis=(0, 1)); djf = np.concatenate([Tm[:, 11:12], Tm[:, 0:2]], axis=1).mean(axis=(0, 1))
    res[s] = dict(ALD_y21_40_m=float(ald[20:].mean()), ALD_by5=[float(ald[i:i + 5].mean()) for i in range(0, 40, 5)], MOSSDZ_cm=float(mdz[20:].mean() * 100),
                  layer_dz_cm=[round(float(x) * 100, 2) for x in dz[:7]], T_annual=at(ann), T_JJA=at(jja), T_DJF=at(djf))
json.dump(res, open(sys.argv[1], "w"), indent=1)
b = res["U0"]
for s, r in res.items():
    print(s, f"MOSSDZ {r['MOSSDZ_cm']:.2f} cm  ALD {r['ALD_y21_40_m']:.3f} m (d vs T0 {100*(r['ALD_y21_40_m']-b['ALD_y21_40_m']):+.1f} cm)  dz(cm) {r['layer_dz_cm']}")
    for k in ("T_annual", "T_JJA", "T_DJF"):
        print("   ", k, {d: f"{v:.2f} ({v-b[k][d]:+.2f})" for d, v in r[k].items()})
