#!/usr/bin/env python3
"""§101 item 4 (read-only): B2a arm vs the continuous gate-3 reference from the same G3T copy. Stranding flag (organic-band and active-mineral AVLN, window means,
<= 2x reference), per-layer C:N drift in the B2a layers (%/100 yr, yrs 201-300, polyfit), NPP pulse (first year after which the 10-yr running-mean NPP stays within
±10 % of the reference), X3 band (NPP target 144.9, band 109-181; PLAN_stageB_s87 T4), G3 NPP ±10 % over 1-100 and 201-300, N retained of the addition.
usage: a101w.py OUT.json ARM REF"""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; arm, ref = sys.argv[2], sys.argv[3]
def lay(s, v):
    x = np.ma.filled(nc.Dataset(S / s / "output" / f"{v}_yearly_eq.nc")[v][:, :, 0, 0].astype(float), np.nan); x[np.abs(x) > 1e20] = np.nan; return x
ys = lambda s, v: np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), float))
rec = json.load(open(S / arm / "output/b2_warm_record.json")); L = [l["il"] for l in rec["layers"] if l["dN"] > 0]
R = dict(arm=arm, ref=ref, added=rec["total_dN"], b2_layers=L)
W = slice(200, 300)
for s, k in ((arm, "arm"), (ref, "ref")):
    dz, ty, av, on = lay(s, "LAYERDZ"), lay(s, "LAYERTYPE"), lay(s, "AVLN"), lay(s, "ORGN"); C = sum(np.nan_to_num(lay(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    top = np.nancumsum(np.nan_to_num(dz), 1) - np.nan_to_num(dz)
    org = np.nansum(np.where(ty < 3, av, 0), 1); actm = np.nansum(np.where((ty == 3) & (top < 0.75), av, 0), 1)
    cn = {str(i): (C[:, i] / on[:, i]).tolist() for i in L}
    dr = {str(i): float(100 * np.polyfit(np.arange(100), C[W, i] / on[W, i], 1)[0] * 100 / np.mean(C[W, i] / on[W, i])) for i in L}
    npp = ys(s, "NPP"); gpp = ys(s, "GPP"); totN = ys(s, "ORGN") + ys(s, "AVLN") + ys(s, "VEGNTOT")
    R[k] = dict(AVLN_org_w=float(org[W].mean()), AVLN_actmin_w=float(actm[W].mean()), AVLN_org_y1_20=float(org[:20].mean()), AVLN_actmin_y1_20=float(actm[:20].mean()),
                CN_y0={i: cn[i][0] for i in cn}, CN_y300={i: cn[i][-1] for i in cn}, CN_drift_pct_per100y=dr, NPP_w=float(npp[W].mean()), NPP_1_100=float(npp[:100].mean()),
                GPP_w=float(gpp[W].mean()), totN_y300=float(totN[-1]), totN_y0=float(totN[0]), npp=npp.tolist(), org=org.tolist(), actm=actm.tolist(), cn=cn)
a, r = R["arm"], R["ref"]
R["stranding"] = dict(org_ratio=a["AVLN_org_w"] / r["AVLN_org_w"], actmin_ratio=a["AVLN_actmin_w"] / r["AVLN_actmin_w"], org_ratio_y1_20=a["AVLN_org_y1_20"] / r["AVLN_org_y1_20"],
                      actmin_ratio_y1_20=a["AVLN_actmin_y1_20"] / r["AVLN_actmin_y1_20"])
R["stranding"]["flag"] = bool(R["stranding"]["org_ratio"] > 2 or R["stranding"]["actmin_ratio"] > 2)
R["CN_drift_ok"] = {i: bool(abs(a["CN_drift_pct_per100y"][i]) <= abs(r["CN_drift_pct_per100y"][i]) + 1e-12) for i in a["CN_drift_pct_per100y"]}
ratio = np.array(a["npp"]) / np.array(r["npp"]); rm = np.convolve(np.array(a["npp"]), np.ones(10) / 10, "valid") / np.convolve(np.array(r["npp"]), np.ones(10) / 10, "valid")
out = np.where(np.abs(rm - 1) > 0.10)[0]; R["npp_pulse"] = dict(max_ratio=float(ratio.max()), max_year=int(ratio.argmax()) + 1, max_runmean10=float(rm.max()),
                                                                   settle_year=int(out[-1] + 10 + 1) if len(out) else 0, ever_outside=bool(len(out)))
R["G3_NPP"] = dict(w201_300=a["NPP_w"] / r["NPP_w"] - 1, y1_100=a["NPP_1_100"] / r["NPP_1_100"] - 1)
R["X3_band"] = dict(NPP_w=a["NPP_w"], target=144.9, band=[109, 181], inside=bool(109 <= a["NPP_w"] <= 181), ref_inside=bool(109 <= r["NPP_w"] <= 181))
R["N_retained"] = dict(d_totN_y300=a["totN_y300"] - r["totN_y300"], frac_of_added=(a["totN_y300"] - r["totN_y300"]) / rec["total_dN"], d_totN_y0=a["totN_y0"] - r["totN_y0"])
print(json.dumps({k: v for k, v in R.items() if k not in ("arm", "ref")}, indent=None)[:3000])
for k in ("arm", "ref"): print(k, {x: (round(y, 4) if isinstance(y, float) else y) for x, y in R[k].items() if x not in ("npp", "org", "actm", "cn")})
json.dump(R, open(sys.argv[1], "w"))
