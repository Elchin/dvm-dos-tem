#!/usr/bin/env python3
"""Section 46 (read-only, 0 core-h): pre-Stage-B checks from EXISTING outputs only (no runs, no restarts read).
A. net N mineralisation: column NETNMIN/NIMMOB/RHSOM (last 50 yr) per run; per-layer monthly net mineralisation of
   the Toolik-prod K3P2 detail years (NSBL, yr-index 195-196): netnmin_l = dAVLN_l + rtnextract_l (column: + NLOST
   - NINPUT from NSBS), annual Aug(195)-Jul(196) = buried-bag year, by horizon / depth below the moss, JJA vs rest.
B. per-PFT uptake / demand / supply: Toolik-prod per-PFT uptake (ST, LAB, ORG); Hg sp200 per-PFT INNPP, INGPP, GPP
   (monthly -> annual), derived NPP = INNPP - (INGPP - GPP)/(1 + frg), N reduction NPP/INNPP, INNUPTAKE, VEGNSTR by
   compartment; CMT06 sedge parameters of both parameter sets. -> dataN2/an46.json + printed tables."""
import json, re
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"; D = T / "dataN2"
PFT = ["Decid", "Sedges", "Grasses", "Forbs", "Lichens", "Feather", "Sphag"]
TGT = dict(npp=[5.916, 98.933, 21.493, 5.333, 2.187, 8.0, 3.0], nup=[0.041, 1.758, 0.382, 0.089, 0.01, 0.033, 0.012],
           cl=[2, 37.1, 8.06, 2, 2, 22, 23], cw=[4, 0, 0, 0, 0, 0, 0], cr=[0.297, 161.28, 11.04, 3.2, 0, 0, 0],
           nl=[0.006, 0.740, 0.161, 0.048, 0.12, 0.66, 0.012], nw=[0.207, 0, 0, 0, 0, 0, 0], nr=[0.069, 2.776, 0.603, 0.130, 0, 0, 0])
def rd(d, v, st="sp", freq="yearly"):
    p = S2 / d / f"output/{v}_{freq}_{st}.nc"
    if not p.exists(): return None
    with nc.Dataset(p) as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index("y"), dims.index("x")], [-2, -1])[..., 0, 0]
    return np.where(np.abs(a) > 1e20, np.nan, a), dims
def m2y(a): return a.reshape(-1, 12, *a.shape[1:]).sum(1)
def params(d):
    o = {}
    for fn in ("cmt_bgcvegetation.txt", "cmt_calparbgc.txt", "cmt_bgcsoil.txt"):
        t = (S2 / d / "params" / fn).read_text().splitlines(); on = False
        for l in t:
            if "CMT06" in l: on = True; continue
            if on and re.match(r"\s*//\s*CMT\d", l): break
            if on and "//" in l and not l.strip().startswith("//"):
                num, name = l.split("//", 1); name = name.strip().split(":")[0].split()[0] if name.strip() else "?"
                vals = [float(v) for v in num.split()]; o[name] = vals if len(vals) > 1 else vals[0]
    return o
def params_dim(d):
    o = {}
    for l in (S2 / d / "params" / "cmt_dimvegetation.txt").read_text().split("CMT06", 1)[1].split("CMT07")[0].splitlines():
        if "//" in l and not l.strip().startswith("//"):
            num, name = l.split("//", 1)
            try: o[name.strip().split(":")[0].split()[0]] = [float(v) for v in num.split()]
            except Exception: pass
    return o
O = {"A": {}, "B": {}, "params": {}}
# ---------- A. column net mineralisation, last 50 years
RUNS_T = [("Toolik-prod base (mode 0)", "NX_T_D"), ("Toolik-prod mode 3", "N2_T_NS3"), ("Toolik-prod NORG R", "N2_T_NG_R"),
          ("Toolik-prod K3P2 (L1, s42)", "N2_T_NG_K3P2"), ("Toolik-prod CS2_K3P2 (L2, s45)", "N2_T_CS2_K3P2")]
RUNS_H = [("Hg NORG R (sp200)", "N2_ngR_S"), ("Hg NORG Rf (sp200)", "N2_ngRf_S"), ("Hg NORG K3 (sp200)", "N2_ngK3_S")]
for lab, d in RUNS_T + RUNS_H:
    r = {}
    for v in ("NETNMIN", "NIMMOB", "RHSOM", "NPP", "NINPUT", "NLOST", "AVLN", "ORGN"):
        x = rd(d, v)
        if x is None and v == "RHSOM": x = rd(d, v, freq="monthly"); x = (m2y(x[0]), x[1]) if x else None
        if x is not None: r[v] = float(np.nanmean(x[0][-50:]))
    r["ratio_obs_0.43"] = 0.43 / r["NETNMIN"] if r.get("NETNMIN") else None
    O["A"][lab] = dict(run=d, **r)
# ---------- A. per-layer, Toolik-prod detail years (NSBL / NSBS)
CL = "yr m il type0 type dz0 dz z orgn0 avln0 orgn1 avln1 ltrfln rtlf trl0 dorgn0 davln0 rtx rtxo rawc soma sompr somcr".split()
CS = "yr m nsl0 nsl1 S0 Yc2y Y0 Y1 Sy2c S1 ltr ain oin alost olost rtx rtxo ev".split()
for lab, f, run in (("CS2_K3P2 (L2)", "CS2_K3P2", "N2_T_CS2_K3P2"), ("VL2_K3P2 (L1 = s42 K3P2)", "VL2_K3P2", "N2_T_VL2_K3P2")):
    L = np.loadtxt(D / f"nsbl_{f}.txt", usecols=range(1, 24)); S = np.loadtxt(D / f"nsbs_{f}.txt", usecols=range(1, 19))
    S = S[(S[:, 0] >= 195) & (S[:, 0] <= 196)]
    rows = []
    for yr in (195, 196):
        for m in range(12):
            X = L[(L[:, 0] == yr) & (L[:, 1] == m)]; s = S[(S[:, 0] == yr) & (S[:, 1] == m)][0]
            nl = (X[:, 11] - X[:, 9]) + X[:, 17]          # dAVLN + mineral root extraction, per layer
            col = nl.sum() + s[CS.index("alost")] - s[CS.index("ain")]
            nl[X[:, 4] == 0] = 0.0                        # moss layer: ORGN 0 -> no net mineralisation (its dAVLN = input - drain)
            rows.append(dict(yr=int(yr), m=m, col=float(col), layers=nl.tolist(), type=X[:, 4].astype(int).tolist(), dz=X[:, 6].tolist(), z=X[:, 7].tolist(),
                             ain=float(s[CS.index("ain")]), alost=float(s[CS.index("alost")])))
    net = rd(run, "NETNMIN")[0]
    cal196 = sum(r["col"] for r in rows if r["yr"] == 196); cal195 = sum(r["col"] for r in rows if r["yr"] == 195)   # NSBL yr k = output time index k
    bag = [r for r in rows if (r["yr"] == 195 and r["m"] >= 7) or (r["yr"] == 196 and r["m"] <= 6)]   # Aug 195 - Jul 196
    nlay = max(len(r["layers"]) for r in bag); acc = np.zeros(nlay)
    for r in bag: acc[:len(r["layers"])] += r["layers"]
    r0 = bag[-1]; typ = np.array(r0["type"]); dz = np.array(r0["dz"]); z = np.array(r0["z"])
    zmoss = dz[typ == 0].sum(); zb = z - zmoss                                 # depth of layer top below the moss
    hor = {k: float(acc[:len(typ)][typ == t].sum()) for k, t in (("moss", 0), ("shallow organic", 1), ("deep organic", 2), ("mineral", 3))}
    def topcm(c):
        tot = 0.0
        for i in range(len(typ)):
            if typ[i] == 0: continue
            top, bot = zb[i], zb[i] + dz[i]; f = min(max((c / 100 - top) / dz[i], 0), 1); tot += f * acc[i]
        return float(tot)
    seas = {"JJA": float(sum(r["col"] for r in bag if r["m"] in (5, 6, 7))), "Sep-May": float(sum(r["col"] for r in bag if r["m"] not in (5, 6, 7)))}
    org = (typ == 1) | (typ == 2)
    O["A"][lab + " per layer"] = dict(run=run, NETNMIN_out_t195=float(net[195]), NETNMIN_out_t196=(float(net[196]) if len(net) > 196 else None),
        recon_t195=float(cal195), recon_t196=float(cal196), bag_year_column=float(sum(r["col"] for r in bag)), bag_year_layers_sum=float(acc.sum()),
        bag_year_input_drain_residual=float(sum(r["col"] for r in bag) - acc.sum()), horizons=hor,
        organic_total=float(acc[:len(typ)][org].sum()), organic_thickness_cm=float(dz[org].sum() * 100), moss_cm=float(zmoss * 100),
        top5=topcm(5), top10=topcm(10), top15=topcm(15), top20=topcm(20), top30=topcm(30), season=seas,
        monthly_col=[r["col"] for r in bag], layer_annual=acc.tolist(), layer_type=typ.tolist(), layer_dz=dz.tolist(), layer_ztop_below_moss=zb.tolist())
# ---------- B. per-PFT uptake
for lab, d in RUNS_T:
    r = {}
    for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "LAI"):
        x = rd(d, v)
        if x is not None and "pft" in x[1]: r[v] = np.nanmean(x[0][-50:], 0)[:7].tolist()
    if "NUPTAKEST" in r:
        r["uptake_total"] = [r["NUPTAKEST"][i] + r.get("NUPTAKELAB", [0] * 7)[i] for i in range(7)]   # NUPTAKEORG is part of ST+LAB
    O["B"][lab] = dict(run=d, **r)
for lab, d in RUNS_H:
    P = params(d); frg = P["frg"]; r = {}
    for v in ("INNPP", "INGPP", "GPP"):
        x = rd(d, v, freq="monthly"); r[v] = np.nanmean(m2y(x[0])[-50:], 0)[:7].tolist()
    for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "INNUPTAKE", "LAI"):
        x = rd(d, v)
        if x is not None: r[v] = np.nanmean(x[0][-50:], 0)[:7].tolist()
    x = rd(d, "VEGNSTR")[0]; vn = np.nanmean(x[-50:], 0)            # (pftpart, pft)
    r["VEGNSTR_leaf"], r["VEGNSTR_stem"], r["VEGNSTR_root"] = [vn[k, :7].tolist() for k in range(3)]
    npp = [r["INNPP"][i] - (r["INGPP"][i] - r["GPP"][i]) / (1 + (frg[i] if isinstance(frg, list) else frg)) for i in range(7)]; r["NPP_derived"] = npp
    r["Nred"] = [npp[i] / r["INNPP"][i] if r["INNPP"][i] > 0 else None for i in range(7)]
    cpl, cpw, cpr = P["cpartl"], P["cpartw"], P["cpartr"]; cbl, cbw, cbr = P["cnevenbl"], P["cnevenbw"], P["cnevenbr"]
    inv = [sum(cp[i] / cb[i] for cp, cb in ((cpl, cbl), (cpw, cbw), (cpr, cbr)) if cp[i] > 0 and cb[i] > 0) for i in range(7)]
    r["c2n_npp_eff"] = [1 / v if v > 0 else None for v in inv]
    r["Nreq_innpp"] = [r["INNPP"][i] * inv[i] for i in range(7)]; r["Nreq_npp"] = [npp[i] * inv[i] for i in range(7)]
    r["Nreq_target_npp"] = [TGT["npp"][i] * inv[i] for i in range(7)]
    r["uptake_total"] = [r["NUPTAKEST"][i] + r["NUPTAKELAB"][i] for i in range(7)]   # NUPTAKEORG is part of ST+LAB
    sla = params_dim(d)["sla"]; r["leafC_from_LAI"] = [r["LAI"][i] / sla[i] if sla[i] > 0 else None for i in range(7)]
    r["leafCN_est"] = [r["leafC_from_LAI"][i] / r["VEGNSTR_leaf"][i] if r["VEGNSTR_leaf"][i] > 0 and r["leafC_from_LAI"][i] else None for i in range(7)]
    x = rd(d, "GPP", freq="monthly")[0][-600:, 1]; y = rd(d, "INGPP", freq="monthly")[0][-600:, 1]; z = rd(d, "INNPP", freq="monthly")[0][-600:, 1]
    lim = (y - x) > 1e-6 * np.maximum(y, 1e-9); r["sedge_frac_INNPP_in_Nlimited_months"] = float(z[lim].sum() / z.sum())
    r["sedge_Nlimited_months_per_yr"] = float(lim.sum() / 50)
    O["B"][lab] = dict(run=d, **r)
for d in ("N2_T_CS2_K3P2", "N2_ngK3_S"):
    P = params(d); O["params"][d] = {k: (P[k][:7] if isinstance(P[k], list) else P[k]) for k in
        ("cpartl", "cpartw", "cpartr", "cnevenbl", "cnevenbw", "cnevenbr", "cnevena", "initvegcl", "initvegcr", "initvegnl", "initvegnr", "nmax", "knuptake", "labncon",
         "cfall(0)", "cfall(2)", "nfall(0)", "nfall(2)", "frg", "micbnup", "kn2", "nmincnsoil", "fnloss", "kdcsoma", "kdcsompr") if k in P}
P = params("N2_T_CS2_K3P2"); sens = {}
for r_ in (0.4, 0.6, 0.8, 1.0):
    for co2 in (280.0, 300.0):
        adj = 1 + 0.000519 * co2; cl = (P["cnevenbl"][1] + P["cnevena"][1] * r_) * adj; cr = (P["cnevenbr"][1] + P["cnevena"][1] * r_) * adj
        sens[f"EET/PET={r_} CO2={co2:.0f}"] = dict(leaf=cl, root=cr, npp_eff=1 / (P["cpartl"][1] / cl + P["cpartr"][1] / cr),
                                                  uptake_for_target_NPP=TGT["npp"][1] * (P["cpartl"][1] / cl + P["cpartr"][1] / cr))
O["c2neven_sedge_sensitivity"] = sens
O["targets"] = TGT
(D / "an46.json").write_text(json.dumps(O) + "\n")
def f(x, n=3): return "-" if x is None else (f"{x:.{n}f}" if isinstance(x, float) else str(x))
print("== A. column (last 50 yr)")
for k, v in O["A"].items():
    if "per layer" in k: continue
    print(f"{k:34s} NETNMIN {f(v.get('NETNMIN'))} NIMMOB {f(v.get('NIMMOB'))} RHSOM {f(v.get('RHSOM'),1)} NPP {f(v.get('NPP'),1)} AVLN {f(v.get('AVLN'))} 0.43/NETNMIN {f(v.get('ratio_obs_0.43'),1)}")
for k, v in O["A"].items():
    if "per layer" not in k: continue
    print("==", k); print({kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items() if kk not in ("monthly_col", "layer_annual", "layer_type", "layer_dz", "layer_ztop_below_moss")})
    print(" monthly Aug..Jul", [round(x, 4) for x in v["monthly_col"]])
    print(" layers", [(i, t, round(dz * 100, 1), round(zb * 100, 1), round(a, 4)) for i, (t, dz, zb, a) in enumerate(zip(v["layer_type"], v["layer_dz"], v["layer_ztop_below_moss"], v["layer_annual"]))])
print("== B.")
for k, v in O["B"].items():
    print(k, {kk: ([round(x, 3) if x is not None else None for x in vv] if isinstance(vv, list) else vv) for kk, vv in v.items()})
print("== c2neven sedge"); [print(k, {kk: round(vv, 2) for kk, vv in v.items()}) for k, v in O["c2neven_sedge_sensitivity"].items()]
print("== params"); [print(k, v) for k, v in O["params"].items()]
