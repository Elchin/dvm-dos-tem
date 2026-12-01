#!/usr/bin/env python3
"""Section 74: thermal-drift check + WARMTR evidence. sp years 150-199 means from the sp200 re-runs with thermal output (F1, INITA = A1, ROOTTF A05, M05): ALD, TLAYER (annual, Aug, Dec), TCLAYER, SNOWTHICK, WATERTAB, layer thickness; T(0.3-0.7 m) = thickness-weighted mean of the layers whose centre is in 0.3-0.7 m below the surface (moss top)."""
import netCDF4 as nc, numpy as np, os, json
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
ARMS = {"F1": "RTF_TD_F1", "A1": "RTF_TD_A1", "A05": "RTF_TD_A05", "M05": "RTF_TD_M05"}
def rd(site, v, per):
    f = S + f"N2_T_{site}/output/{v}_{per}_sp.nc"
    if not os.path.exists(f): return None
    a = np.ma.filled(nc.Dataset(f)[v][:].astype(float), np.nan); a[a < -1e30] = np.nan; return a[..., 0, 0]
R = {}
for k, s in ARMS.items():
    ald = rd(s, "ALD", "yearly"); tl_y = None; tl_m = rd(s, "TLAYER", "monthly"); dep = rd(s, "LAYERDEPTH", "yearly"); dz = rd(s, "LAYERDZ", "yearly")
    tc = rd(s, "TCLAYER", "yearly"); sn = rd(s, "SNOWTHICK", "yearly"); wt = rd(s, "WATERTAB", "yearly")
    sq = lambda a: None if a is None else np.squeeze(a)
    ald, tl_m, dep, dz, tc, sn, wt = map(sq, (ald, tl_m, dep, dz, tc, sn, wt))
    y0, y1 = 150, 200
    d = np.nanmean(dep[y0:y1], 0); z = np.nanmean(dz[y0:y1], 0); top = d - 0.0  # LAYERDEPTH = depth of layer top from the surface (check)
    ctr = d + z / 2 if np.nanmax(d) < 20 else d
    sel = (ctr >= 0.3) & (ctr <= 0.7); w = z[sel] / np.nansum(z[sel])
    Tm = np.nanmean(tl_m[y0 * 12:y1 * 12].reshape(y1 - y0, 12, -1), 0); Ty = np.nanmean(Tm, 0)   # (12, layer); annual = mean of the 12 monthly means
    r = dict(ALD_mean=float(np.nanmean(ald[y0:y1])), ALD_sd=float(np.nanstd(ald[y0:y1])), T_0307_annual=float(np.nansum(Ty[sel] * w)), T_0307_Aug=float(np.nansum(Tm[7][sel] * w)), T_0307_Dec=float(np.nansum(Tm[11][sel] * w)), T_0307_Oct=float(np.nansum(Tm[9][sel] * w)),
             layer_ctr=ctr.tolist(), layer_dz=z.tolist(), T_annual_layers=Ty.tolist(), T_month_layers=Tm.tolist(), selected_layers=[int(i) for i in np.flatnonzero(sel)],
             TC_annual_layers=np.nanmean(tc[y0:y1], 0).tolist() if tc is not None else None, SNOWTHICK=float(np.nanmean(sn[y0:y1])) if sn is not None else None, WATERTAB=float(np.nanmean(wt[y0:y1])) if wt is not None else None,
             O_horizon_thick=float(np.nansum(z[1:6])), T_annual_5m=float(Ty[-1]))
    R[k] = r
    print(k, "ALD %.3f (sd %.3f)  T0.3-0.7: annual %.3f Aug %.3f Oct %.3f Dec %.3f  snow %.3f  watertab %.3f  O-horizon %.3f  layers %s" % (r["ALD_mean"], r["ALD_sd"], r["T_0307_annual"], r["T_0307_Aug"], r["T_0307_Oct"], r["T_0307_Dec"], r["SNOWTHICK"], r["WATERTAB"], r["O_horizon_thick"], r["selected_layers"]))
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/td74.json"), "w"), indent=1)
for k in ("A1", "A05", "M05"):
    print(k, "- F1: ALD %+.3f  T_ann %+.3f  Aug %+.3f  Oct %+.3f  Dec %+.3f  snow %+.4f  O %+.4f" % tuple(R[k][a] - R["F1"][a] for a in ("ALD_mean", "T_0307_annual", "T_0307_Aug", "T_0307_Oct", "T_0307_Dec", "SNOWTHICK", "O_horizon_thick")))
for k in ("A05", "M05"):
    ref = "A1" if k == "A05" else "M1?"
print("A05 - A1: ALD %+.4f T_ann %+.4f Aug %+.4f Dec %+.4f" % tuple(R["A05"][a] - R["A1"][a] for a in ("ALD_mean", "T_0307_annual", "T_0307_Aug", "T_0307_Dec")))
print("M05 - A1 (mode 1 vs INITA): ALD %+.4f T_ann %+.4f Aug %+.4f Dec %+.4f" % tuple(R["M05"][a] - R["A1"][a] for a in ("ALD_mean", "T_0307_annual", "T_0307_Aug", "T_0307_Dec")))
