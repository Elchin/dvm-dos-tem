#!/usr/bin/env python3
"""§89 item 1 (read-only, existing output): per-layer N budget, layer-3 July, moss-layer share, time trend.
usage: diag89.py OUT.json LABEL:SITE:Y0:Y1 ...   (Y0..Y1 = bageq stage years; yearly window = Y0+1..Y1+1)  and, for the trend, every site gets 100-yr mean series.
Leaching by layer = booked DIN leaching (NLOST - DONLOST) split by AVLN weights over the drainage zone (n_leach_fix 1; drain depth approximated by the mean ALD); the overland part is not separated.
Implied extraction from AVLN = input (layer 0 only) + net_post - leaching; the residual of layer 0 (never rooted) is a check on the approximation."""
import sys, re, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; out = sys.argv[1]
L = (S / "N2_T_R86_M_A/params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    mm = re.match(r"//\s*CMT(\d+)", l)
    if mm: cur = int(mm.group(1))
    if cur == 6 and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h", 3: "h"}
def ncv(site, v, stage="eq"):
    a = nc.Dataset(S / site / f"output/{v}_yearly_{stage}.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else a.astype(float); return a
R = {}
for spec in sys.argv[2:]:
    lab, site, y0, y1 = spec.split(":"); y0, y1 = int(y0), int(y1); a, b = y0 + 1, y1 + 1; ny = y1 - y0 + 1; sl = slice(a - 1, b)
    A = ncv(site, "AVLN")[:, :, 0, 0]; Z = ncv(site, "LAYERDZ")[:, :, 0, 0]; T = ncv(site, "LAYERTYPE")[:, :, 0, 0]; OR = ncv(site, "ORGN")[:, :, 0, 0]
    NL = ncv(site, "NLOST")[:, 0, 0]; NI = ncv(site, "NINPUT")[:, 0, 0]; ALD = ncv(site, "ALD")[:, 0, 0] if (S / site / "output/ALD_yearly_eq.nc").exists() else np.full(len(NL), 0.7)
    DON = ncv(site, "DONLOST")[:, 0, 0] if (S / site / "output/DONLOST_yearly_eq.nc").exists() else np.zeros(len(NL))
    nl = A.shape[0]; npp = np.nan_to_num(np.asarray(m.ysum(site, "NPP", "eq"), dtype=float)); veg = ncv(site, "VEGNTOT")[:, 0, 0]
    a_m = np.nanmean(A[sl], axis=0); z_m = np.nanmean(Z[sl], axis=0); t_m = np.round(np.nanmean(T[sl], axis=0)).astype(int); nn = 12
    din = float(np.mean(NL[sl] - DON[sl])); ni = float(np.mean(NI[sl])); ald = float(np.nanmean(ALD[sl]))
    zt = np.concatenate([[0.0], np.cumsum(z_m[:-1])]); w = np.zeros(nn)
    for i in range(nn):
        if zt[i] + z_m[i] <= ald: f = 1.0
        elif zt[i] < ald: f = (ald - zt[i]) / z_m[i]
        else: f = 0.0
        w[i] = max(0.0, a_m[i]) * f
    leach = din * w / w.sum()
    d = pd.read_csv(S / site / "output/bageq_layer.csv"); d = d[(d.yr >= y0) & (d.yr <= y1)]
    g = d.groupby("il")[["gross_eff", "immob_eff", "net_raw", "net_post"]].sum() / ny
    lay = []
    for i in range(nn):
        nr = float(g.net_raw.get(i, 0.0)); npost = float(g.net_post.get(i, 0.0)); inp = ni if i == 0 else 0.0
        mass = z_m[i] * BD[tm[t_m[i]]]
        lay.append({"il": i, "type": int(t_m[i]), "z_top": float(zt[i]), "dz": float(z_m[i]), "AVLN": float(a_m[i]), "ugN_g": float(a_m[i] / mass * 1e6), "input": inp, "gross_eff": float(g.gross_eff.get(i, 0.0)), "immob_eff": float(g.immob_eff.get(i, 0.0)),
                    "net_raw": nr, "net_post": npost, "leach_est": float(leach[i]), "implied_extraction": inp + npost - float(leach[i]), "ORGN": float(np.nanmean(OR[sl][:, i])), "drain_w": float(w[i])})
    dd = d[d.il.isin([1, 2, 3, 4])]; jm = {}
    for il in (1, 2, 3, 4):
        x = d[d.il == il]; jm[il] = {mo: dict([(k, float(x[x.m == mo][k].sum() / ny)) for k in ("gross_eff", "immob_eff", "net_raw", "net_post")] + [("n_raw_neg", int((x[x.m == mo].net_raw < 0).sum())), ("n", int(len(x[x.m == mo])))]) for mo in range(1, 13)}
    org = [i for i in range(nn) if t_m[i] in (1, 2)]; orgm = sum(z_m[i] * BD[tm[t_m[i]]] for i in org)
    ser = {}; step = 100
    for k in range(0, nl, step):
        s2 = slice(k, min(k + step, nl)); ser[f"y{k+1}-{min(k+step, nl)}"] = {"AVLN_moss": float(np.nanmean(A[s2][:, 0])), "AVLN_L1_7": float(np.nanmean(np.nansum(A[s2][:, 1:8], axis=1))), "AVLN_col": float(np.nanmean(np.nansum(A[s2], axis=1))), "AVLN_org_L1_3": float(np.nanmean(np.nansum(A[s2][:, 1:4], axis=1))),
                "NPP": float(npp[s2].mean()), "VEGNTOT": float(veg[s2].mean()), "ORGN": float(np.nanmean(np.nansum(OR[s2], axis=1))), "NLOST": float(NL[s2].mean()), "NINPUT": float(NI[s2].mean()), "DON": float(DON[s2].mean())}
    R[lab] = {"site": site, "bageq_years": [y0, y1], "window": [a, b], "DIN_leach": din, "NINPUT": ni, "ALD_used": ald, "layers": lay, "july": jm, "series100": ser,
              "organic_L1_3": {"AVLN": float(sum(a_m[i] for i in org)), "ugN_g": float(sum(a_m[i] for i in org) / orgm * 1e6), "ugN_g_by_layer": [float(a_m[i] / (z_m[i] * BD[tm[t_m[i]]]) * 1e6) for i in org], "soil_mass": float(orgm)}}
    L0 = lay[0]; print(lab, "L0 AVLN %.3f (%.0f%% of col %.3f) input %.3f leach_est %.3f resid(L0) %.3f | org L1-3 %.3f gN = %.2f ug/g | net_post L1-4 %s" % (L0["AVLN"], 100 * L0["AVLN"] / sum(l["AVLN"] for l in lay), sum(l["AVLN"] for l in lay), L0["input"], L0["leach_est"], L0["implied_extraction"], R[lab]["organic_L1_3"]["AVLN"], R[lab]["organic_L1_3"]["ugN_g"], [round(l["net_post"], 4) for l in lay[1:5]]))
json.dump(R, open(out, "w"), indent=1, default=float)
