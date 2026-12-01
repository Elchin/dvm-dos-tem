#!/usr/bin/env python3
"""Section 77, 0 core-h read-only analysis of EXISTING output (sites2/N2_T_MNPP_U0, U2D, U22; wt build): why does moss C fall to ~5.6 gC under moss_dyn 2 (0.1 cm floor)?
Per year: moss C, GPP, RM, NPP (3 moss PFTs), vascular LAI and GPP, moss temperature (JJA mean of moss_daily 'tem'), moss liquid water, MOSSDZ. Also energy_daily.csv closure stats. Nothing is written except the json named in argv[1]."""
import json, sys, numpy as np, netCDF4, csv
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"
def rd(s, v, k):
    return np.ma.filled(netCDF4.Dataset(S2 / f"N2_T_MNPP_{s}" / "output" / f"{v}_{k}_sp.nc").variables[v][:].astype(float), np.nan)
out = {}
for s in ("U0", "U2D", "U22"):
    C = rd(s, "VEGC", "monthly")[:, 0, :, 0, 0] if rd(s, "VEGC", "monthly").ndim == 5 else None
    g = rd(s, "GPP", "monthly"); r = rd(s, "RM", "monthly"); n = rd(s, "NPP", "monthly"); lai = rd(s, "LAI", "yearly")
    sq = lambda a: a[:, 0, :, 0, 0] if a.ndim == 5 else a
    g, r, n = sq(g), sq(r), sq(n); C = sq(rd(s, "VEGC", "monthly"))
    ny = g.shape[0] // 12
    yr = lambda a, p, f: [float(f(a[i * 12:(i + 1) * 12, p])) for i in range(ny)]
    d = {"moss_C_Dec": {p: yr(C, p, lambda x: x[-1]) for p in (4, 5, 6)},
         "moss_GPP": {p: yr(g, p, np.sum) for p in (4, 5, 6)}, "moss_RM": {p: yr(r, p, np.sum) for p in (4, 5, 6)}, "moss_NPP": {p: yr(n, p, np.sum) for p in (4, 5, 6)},
         "vasc_GPP": [float(np.nansum(g[i * 12:(i + 1) * 12, :4])) for i in range(ny)],
         "vasc_C_Dec": [float(np.nansum(C[i * 12 + 11, :4])) for i in range(ny)],
         "LAI_vasc": [float(np.nansum(lai[i, :4, 0, 0])) if lai.ndim == 4 else float(np.nansum(lai[i, :4])) for i in range(ny)],
         "MOSSDZ_cm": [float(x) * 100 for x in rd(s, "MOSSDZ", "yearly")[:ny, 0, 0]]}
    # moss_daily: temperature and liquid water
    rows = list(csv.DictReader(open(S2 / f"N2_T_MNPP_{s}" / "output" / "moss_daily.csv")))
    day = np.array([float(x["day"]) for x in rows]); doy = np.array([float(x["doy"]) for x in rows]); tem = np.array([float(x["tem"]) for x in rows])
    liq = np.array([float(x["liq"]) for x in rows]); ice = np.array([float(x["ice"]) for x in rows]); dz = np.array([float(x["dz"]) for x in rows])
    yy = (day // 365).astype(int); jja = (doy >= 152) & (doy < 244)
    d["moss_T_JJA"] = [float(tem[(yy == i) & jja].mean()) for i in range(ny)]
    d["moss_theta_JJA"] = [float((liq[(yy == i) & jja] / (dz[(yy == i) & jja] * 1000)).mean()) for i in range(ny)]  # liq in kg m-2 -> volumetric
    d["moss_Tmax_JJA"] = [float(tem[(yy == i) & jja].max()) for i in range(ny)]
    # energy closure
    er = list(csv.DictReader(open(S2 / f"N2_T_MNPP_{s}" / "output" / "energy_daily.csv"))); res = np.array([float(x["res"]) for x in er]); rsd = np.array([float(x["resday"]) for x in er])
    d["energy"] = {"days": len(res), "max_abs_res_Jm2": float(np.nanmax(np.abs(res))), "mean_abs_res_Jm2": float(np.nanmean(np.abs(res))), "sum_res_Jm2": float(np.nansum(res)), "sum_unattr": float(np.nansum([float(x["unattr"]) for x in er])), "fallbacks": int(np.nansum([float(x["fallbacks"]) for x in er]))}
    out[s] = d
json.dump(out, open(sys.argv[1], "w"), indent=0)
def m(a, i, j): return float(np.nanmean(a[i:j]))
for s, d in out.items():
    print(s, "energy", d["energy"])
    for lab, i, j in (("y1-3", 0, 3), ("y10-12", 9, 12), ("y20-22", 19, 22), ("y38-40", 37, 40)):
        print(f"  {s} {lab}: mossC {[round(m(d['moss_C_Dec'][p],i,j),2) for p in (4,5,6)]} GPP {[round(m(d['moss_GPP'][p],i,j),2) for p in (4,5,6)]} RM {[round(m(d['moss_RM'][p],i,j),2) for p in (4,5,6)]} NPP {[round(m(d['moss_NPP'][p],i,j),2) for p in (4,5,6)]} | vascGPP {m(d['vasc_GPP'],i,j):.1f} LAIvasc {m(d['LAI_vasc'],i,j):.2f} | mossT_JJA {m(d['moss_T_JJA'],i,j):.2f} theta {m(d['moss_theta_JJA'],i,j):.3f} dz {m(d['MOSSDZ_cm'],i,j):.2f}")
