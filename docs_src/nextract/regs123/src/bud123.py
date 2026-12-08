#!/usr/bin/env python3
"""S123 read-only column N budget of the Toolik CMT06 300-yr chains: RI = R113_S_RIc + R113_E_RIcx, REF = R111_X_REF200 + R112_X_REF300.
Stock = ORGN + AVLN (all valid layers) + VEGNTOT + DEADN + DWDN (end of year). Fluxes yearly: NINPUT, NLOST, DONLOST; nleach_split monthly over/drain/avlnlost/orgnlost summed per year."""
import json, sys, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
def y(site, v):
    a = nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a[..., 0, 0] if a.shape[-2:] == (10, 10) else a
out = {}
for arm, sites in CH.items():
    d = {k: [] for k in ("NINPUT", "NLOST", "DONLOST", "ORGN", "ORGNorg", "AVLN", "AVLNorg", "VEG", "DEAD", "over", "drain", "avlnlost", "orgnlost")}
    for s in sites:
        n = y(s, "NLOST").shape[0]; ty = y(s, "LAYERTYPE").reshape(n, -1); org = (ty >= 0) & (ty <= 2)
        for v in ("NINPUT", "NLOST", "DONLOST"): d[v].append(y(s, v).reshape(n, -1).sum(1))
        on = y(s, "ORGN").reshape(n, -1); av = y(s, "AVLN").reshape(n, -1)
        d["ORGN"].append(np.nansum(on, 1)); d["ORGNorg"].append(np.nansum(np.where(org, on, 0), 1)); d["AVLN"].append(np.nansum(av, 1)); d["AVLNorg"].append(np.nansum(np.where(org, av, 0), 1))
        d["VEG"].append(y(s, "VEGNTOT").reshape(n, -1).sum(1)); d["DEAD"].append(np.nan_to_num(y(s, "DEADN").reshape(n, -1).sum(1)) + np.nan_to_num(y(s, "DWDN").reshape(n, -1).sum(1)))
        sp = pd.read_csv(S / s / "output/nleach_split.csv"); sp = sp[sp.stage == "eq"]; g = sp.groupby("yr")[["over", "drain", "avlnlost", "orgnlost"]].sum()
        g = g.reindex(range(n), fill_value=np.nan)
        for k in ("over", "drain", "avlnlost", "orgnlost"): d[k].append(g[k].values)
    d = {k: np.concatenate(v) for k, v in d.items()}; d["STOCK"] = d["ORGN"] + d["AVLN"] + d["VEG"] + d["DEAD"]
    out[arm] = d
# start stock (yr 0 = CK restart) taken as yr1 minus yr1 net flux is not exact; report stock change between year ends 200->300 and 1->300
res = {}
for arm, d in out.items():
    r = {}
    for nm, a, b in (("y201-300", 200, 300), ("y1-300", 0, 300)):
        sl = slice(a, b); yrs = b - a
        i0 = a - 1 if a > 0 else 0; dS = d["STOCK"][b - 1] - d["STOCK"][i0]; ny = (b - 1 - i0)
        r[nm] = dict(NINPUT=float(np.nanmean(d["NINPUT"][sl])), NLOST=float(np.nanmean(d["NLOST"][sl])), DONLOST=float(np.nanmean(d["DONLOST"][sl])),
                     over=float(np.nanmean(d["over"][sl])), drain=float(np.nanmean(d["drain"][sl])), avlnlost_split=float(np.nanmean(d["avlnlost"][sl])), orgnlost_split=float(np.nanmean(d["orgnlost"][sl])),
                     dSTOCK_per_yr=float(dS / ny), stock_end=float(d["STOCK"][b - 1]), ORGN_end=float(d["ORGN"][b - 1]), ORGNorg_end=float(d["ORGNorg"][b - 1]), AVLN_end=float(d["AVLN"][b - 1]), AVLNorg_end=float(d["AVLNorg"][b - 1]), VEG_end=float(d["VEG"][b - 1]),
                     dORGN_per_yr=float((d["ORGN"][b - 1] - d["ORGN"][i0]) / ny), drift_pct_per100=float((d["ORGN"][b - 1] + d["AVLN"][b - 1] - d["ORGN"][i0] - d["AVLN"][i0]) / (d["ORGN"][i0] + d["AVLN"][i0]) / ny * 1e4))
        q = r[nm]; q["net_flux"] = q["NINPUT"] - q["NLOST"] - q["DONLOST"]; q["gain_pct_input"] = q["dSTOCK_per_yr"] / q["NINPUT"] * 100; q["resid_dS_minus_net"] = q["dSTOCK_per_yr"] - q["net_flux"]
    # scaling: per-year regressions over y51-300 of loss terms on the organic N stock / organic AVLN
    sl = slice(50, 300); sc = {}
    for k in ("DONLOST", "NLOST", "over", "drain"):
        for x in ("ORGNorg", "AVLNorg", "AVLN"):
            xx, yy = d[x][sl], d[k][sl]; ok = np.isfinite(xx) & np.isfinite(yy)
            if ok.sum() > 10 and np.std(xx[ok]) > 0: sc[f"{k}~{x}"] = dict(r=float(np.corrcoef(xx[ok], yy[ok])[0, 1]), slope=float(np.polyfit(xx[ok], yy[ok], 1)[0]))
    r["scaling_y51_300"] = sc; res[arm] = r
# added-N fate: RI got the re-init (external, not in NINPUT) at load
add = 86.326687882163299
for nm, a in (("y1", 0), ("y100", 99), ("y200", 199), ("y300", 299)):
    res.setdefault("fate", {})[nm] = dict(dSTOCK_RI_minus_REF=float(out["RI"]["STOCK"][a] - out["REF"]["STOCK"][a]), dORGN=float(out["RI"]["ORGN"][a] - out["REF"]["ORGN"][a]), dORGNorg=float(out["RI"]["ORGNorg"][a] - out["REF"]["ORGNorg"][a]), dAVLN=float(out["RI"]["AVLN"][a] - out["REF"]["AVLN"][a]), dVEG=float(out["RI"]["VEG"][a] - out["REF"]["VEG"][a]))
cum = {k: float(np.nansum(out["RI"][k] - out["REF"][k])) for k in ("NLOST", "DONLOST", "NINPUT", "over", "drain")}
res["fate"]["cum_extra_loss_300yr"] = cum; res["fate"]["added_reinit_gN"] = add
res["fate"]["retained_frac_y300"] = res["fate"]["y300"]["dSTOCK_RI_minus_REF"] / add
res["ratio_y201_300_RI_over_REF"] = {k: res["RI"]["y201-300"][k] / res["REF"]["y201-300"][k] for k in ("DONLOST", "NLOST", "over", "drain", "ORGNorg_end", "AVLNorg_end", "ORGN_end") if res["REF"]["y201-300"][k]}
json.dump(res, open(sys.argv[1], "w"), indent=1)
for arm in ("RI", "REF"):
    for nm in ("y201-300", "y1-300"):
        q = res[arm][nm]; print(arm, nm, " ".join("%s=%.4g" % (k, v) for k, v in q.items()))
    print(arm, "scaling", {k: (round(v["r"], 2), "%.3g" % v["slope"]) for k, v in res[arm]["scaling_y51_300"].items()})
print("fate", json.dumps(res["fate"]))
print("ratios RI/REF y201-300", {k: round(v, 3) for k, v in res["ratio_y201_300_RI_over_REF"].items()})
