#!/usr/bin/env python3
"""§91 item 1 pre-screen scorer (read-only on existing output). usage: an91.py OUT.json Y0 Y1 REF TAG...   (sites N2_T_R91_P_<TAG>; window = continuation years Y0..Y1,
1-based yearly index; bageq yr Y0-1..Y1-1). REF = the same-years control arm (P0 = off continuation of the CK restart, binR91 = binR87 = CK binary path, bit-identical).
Per arm: closure (gate85), N flows (NINPUT, NLOST, DON, DIN, gain, overland / drainage from nleach_split.csv), NPP, GPP, LAI, ALD, energy/water daily cmp vs REF,
AVLN by layer (L0 share of L0-4, organic-layer ug/g band 2-24, mineral and above-ALD AVLN), layer-3 July limiter (bind frequency, forgiveness = net_post - net_raw when
net_raw < 0), L1-5 net min (output / net_raw, report only), ORGN by layer, soil C / N drift. Gates and pick criteria: Calibration-expert rule (PROVISIONAL, steering 5:51 PM ET)."""
import sys, re, json, filecmp, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; out, Y0, Y1, REF = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; TAGS = sys.argv[5:]
L = (S / "N2_T_R89_C_K/params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    mm = re.match(r"//\s*CMT(\d+)", l)
    if mm: cur = int(mm.group(1))
    if cur == 6 and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h", 3: "h"}
def ncv(site, v):
    a = nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:]; return np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, dtype=float)
def gppy(site):
    a = np.ma.filled(nc.Dataset(S / site / "output/GPP_monthly_eq.nc")["GPP"][:], np.nan)[:, :, :, 0, 0]; a = np.nan_to_num(np.asarray(a, dtype=float)).sum(axis=(1, 2)); return a.reshape(-1, 12).sum(axis=1)
sl = slice(Y0 - 1, Y1); ny = Y1 - Y0 + 1
def one(tag):
    site = f"N2_T_R91_P_{tag}"; V = g.load([site]); d = g.gate(V, Y0, Y1); gw = g.gate(V, 1, len(V["NINPUT"]))
    npp = np.nan_to_num(np.asarray(m.ysum(site, "NPP", "eq"), dtype=float)); don = ncv(site, "DONLOST")[:, 0, 0]
    A = ncv(site, "AVLN")[:, :, 0, 0]; Z = ncv(site, "LAYERDZ")[:, :, 0, 0]; T = ncv(site, "LAYERTYPE")[:, :, 0, 0]; OR = ncv(site, "ORGN")[:, :, 0, 0]; ald = ncv(site, "ALD")[:, 0, 0]
    am = np.nanmean(A[sl], 0); zm = np.nanmean(Z[sl], 0); tt = np.round(np.nanmean(T[sl], 0)).astype(int); om = np.nanmean(OR[sl], 0); zt = np.concatenate([[0.0], np.cumsum(zm[:-1])]); aldm = float(np.nanmean(ald[sl]))
    nl = int(np.sum(np.isfinite(zm) & (zm > 0)))
    org = [i for i in range(1, nl) if tt[i] in (1, 2)]; mine = [i for i in range(nl) if tt[i] == 3]
    mass = lambda i: zm[i] * BD[tm[tt[i]]]
    abv = sum(am[i] * (1.0 if zt[i] + zm[i] <= aldm else max(0.0, (aldm - zt[i]) / zm[i])) for i in range(nl))
    sp = pd.read_csv(S / site / "output/nleach_split.csv"); sp = sp[(sp.yr >= Y0 - 1) & (sp.yr <= Y1 - 1)]
    b = pd.read_csv(S / site / "output/bageq_layer.csv"); b = b[(b.yr >= Y0 - 1) & (b.yr <= Y1 - 1)]; L5 = b[b.il < 5]; l3 = b[(b.il == 3) & (b.m == 6)]
    forg = np.where(l3.net_raw < 0, np.maximum(0.0, l3.net_post - l3.net_raw), 0.0); bind = (l3.net_raw < 0) & ((l3.net_post - l3.net_raw) > 1e-12)
    nin = float(V["NINPUT"][sl].mean()); nlost = float(V["NLOST"][sl].mean()); dn = float(don[sl].mean())
    o = {"site": site, "rec": json.load(open(S / site / "r91_record.json"))["extra"], "window": [Y0, Y1], "closure": gw["closure"], "res_mean": gw["residual_mean"], "res_max": gw["residual_max_abs"],
         "NINPUT": nin, "NLOST": nlost, "DON": dn, "DIN": nlost - dn, "gain": nin - nlost, "over": float(sp.over.sum() / ny), "drain": float(sp.drain.sum() / ny), "split_check": float((sp.over + sp.drain - sp.avlnlost).abs().max()),
         "NPP": float(npp[sl].mean()), "GPP": float(gppy(site)[sl].mean()), "LAI": float(ncv(site, "LAI")[sl, 0, 0].mean()), "ALD": aldm, "ALD_series": ald[:300].tolist(),
         "soilC_drift": d["soilC_drift"], "soilN_drift": d["soilN_drift"], "ORGN_drift": g.drift(V["ORGN"][sl]), "AVLN_drift": g.drift(V["AVLN"][sl]),
         "AVLN_layers": am[:nl].tolist(), "ORGN_layers": om[:nl].tolist(), "type": tt[:nl].tolist(), "z_top": zt[:nl].tolist(), "dz": zm[:nl].tolist(),
         "AVLN_col": float(np.nansum(am[:nl])), "L0_share_L0_4": float(am[0] / np.nansum(am[:5])), "AVLN_org": float(sum(am[i] for i in org)), "org_layers": org,
         "org_ugg": float(sum(am[i] for i in org) / sum(mass(i) for i in org) * 1e6), "org_ugg_by_layer": [float(am[i] / mass(i) * 1e6) for i in org],
         "AVLN_mineral": float(sum(am[i] for i in mine)), "AVLN_above_ald": float(abv),
         "l3_jul_bind_frac": float(bind.mean()), "l3_jul_forgive": float(forg.sum() / ny), "l3_jul_raw": float(l3.net_raw.sum() / ny), "l3_jul_post": float(l3.net_post.sum() / ny), "l3_type": int(tt[3]),
         "netmin_L1_5_output": float(L5.net_post.sum() / ny), "netmin_L1_5_raw": float(L5.net_raw.sum() / ny), "blackhole_months": int(b[b.il == 0].blackhole.sum())}
    return o
R = {t: one(t) for t in [REF] + [t for t in TAGS if t != REF]}; r0 = R[REF]
for t, o in R.items():
    same = {f: filecmp.cmp(S / f"N2_T_R91_P_{REF}/output/{f}", S / f"N2_T_R91_P_{t}/output/{f}", shallow=False) for f in ("energy_daily.csv", "water_daily.csv", "ALD_yearly_eq.nc", "LAYERDZ_yearly_eq.nc")}
    o["identical_to_ref"] = same; o["ALD_maxabs_diff_m"] = float(np.nanmax(np.abs(np.array(o["ALD_series"]) - np.array(r0["ALD_series"]))))
    gt = {"G1_closure": o["closure"] == "closed",
          "G2_DIN_le_0.02": o["DIN"] <= 0.02, "G2_DON_drop_le_10pct": o["DON"] >= 0.9 * r0["DON"],
          "G3_NPP_10pct": abs(o["NPP"] / r0["NPP"] - 1) <= 0.10, "G3_GPP_10pct": abs(o["GPP"] / r0["GPP"] - 1) <= 0.10,
          "G4_ALD_physics_unchanged": o["ALD_maxabs_diff_m"] == 0.0,
          "G5_mineral_AVLN_le_2x": o["AVLN_mineral"] <= 2 * r0["AVLN_mineral"], "G5_above_ALD_AVLN_le_2x": o["AVLN_above_ald"] <= 2 * r0["AVLN_above_ald"],
          "G5_org_band_2_24": 2.0 <= o["org_ugg"] <= 24.0}
    pk = {"A_bind_le_50pct": o["l3_jul_bind_frac"] <= 0.5, "A_forgive_halved": o["l3_jul_forgive"] <= 0.5 * r0["l3_jul_forgive"], "B_L0_share_le_50pct": o["L0_share_L0_4"] <= 0.5}
    o["gates"] = gt; o["picks"] = pk; o["all_gates"] = all(gt.values()); o["A"] = pk["A_bind_le_50pct"] and pk["A_forgive_halved"]; o["B"] = pk["B_L0_share_le_50pct"]
    o["gates_excl_DIN_abs"] = all(v for k, v in gt.items() if k != "G2_DIN_le_0.02")
    o["delta_vs_ref"] = {k: o[k] - r0[k] for k in ("NPP", "GPP", "netmin_L1_5_output", "netmin_L1_5_raw", "DIN", "DON", "gain", "over", "drain", "AVLN_col", "AVLN_org", "AVLN_mineral", "l3_jul_forgive")}
    o["ORGN_delta_layers"] = (np.array(o["ORGN_layers"]) - np.array(r0["ORGN_layers"][:len(o["ORGN_layers"])])).tolist() if len(o["ORGN_layers"]) == len(r0["ORGN_layers"]) else None
json.dump(R, open(out, "w"), indent=1, default=float)
for t, o in R.items():
    print("%-4s NPP %.2f GPP %.2f DIN %.4f (over %.4f drain %.5f) DON %.4f gain %.4f | L0sh %.2f org %.2f ug/g min %.4f abvALD %.4f | L3jul bind %.2f forg %.4f | netmin out %.4f raw %.4f | dC %.3f dN %.3f | gates %s A %s B %s | fail %s | phys same %s"
          % (t, o["NPP"], o["GPP"], o["DIN"], o["over"], o["drain"], o["DON"], o["gain"], o["L0_share_L0_4"], o["org_ugg"], o["AVLN_mineral"], o["AVLN_above_ald"], o["l3_jul_bind_frac"], o["l3_jul_forgive"],
             o["netmin_L1_5_output"], o["netmin_L1_5_raw"], o["soilC_drift"], o["soilN_drift"], o["all_gates"], o["A"], o["B"], [k for k, v in o["gates"].items() if not v], all(o["identical_to_ref"].values())))
