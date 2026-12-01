#!/usr/bin/env python3
"""§88 item 2 (B1) scorer (read-only). usage: anB88.py screen OUT.json   (K + S01..S25: 60-yr continuations, window yr 41-60, bageq yr 40-59)
                                              anB88.py fresh  OUT.json TAG...  (confirm runs pr100+eq2000: window = last 100 eq yr, bageq yr 1900-1999)
Per site: gate85 gate + closure, N flows (NINPUT, NLOST, DON, DIN = NLOST-DON, gain), AVLN/ORGN/VEGNTOT/NPP/GPP/LAI/ALD, L1-5 net min (output, net_raw) and the layer-3 July limiter, implied DOC = 40 x DON and its drift effect.
PROVISIONAL gates and ranking key are fixed in b1_prereg88.json (written before the screen was run)."""
import sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; mode = sys.argv[1]; out = sys.argv[2]
def rd1(site, v):
    a = np.ma.filled(nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:], np.nan); return np.asarray(a[:, 0, 0], dtype=float)
def gppy(site):
    a = np.ma.filled(nc.Dataset(S / site / "output/GPP_monthly_eq.nc")["GPP"][:], np.nan)[:, :, :, 0, 0]; a = np.nan_to_num(np.asarray(a, dtype=float)).sum(axis=(1, 2)); return a.reshape(-1, 12).sum(axis=1)
def one(site, a, b, y0, y1):
    V = g.load([site]); V["NPP"] = np.nan_to_num(np.asarray(m.ysum(site, "NPP", "eq"), dtype=float)); V["DONLOST"] = rd1(site, "DONLOST"); V["GPP"] = gppy(site); V["LAI"] = rd1(site, "LAI"); V["ALD"] = rd1(site, "ALD")
    n = len(V["NINPUT"]); sl = slice(a - 1, b); d = g.gate(V, a, b); gc = g.gate(V, 1, n) if mode == "screen" else d
    C = V["MINEC"] + V["SHLWC"] + V["DEEPC"]; don = float(V["DONLOST"][sl].mean()); nl = float(V["NLOST"][sl].mean()); ni = float(V["NINPUT"][sl].mean())
    o = {"n_years": n, "window": [a, b], "NINPUT": ni, "NLOST": nl, "DON": don, "DIN": nl - don, "gain": ni - nl, "gain_over_input": (ni - nl) / ni, "AVLN": float(V["AVLN"][sl].mean()), "ORGN": float(V["ORGN"][sl].mean()), "VEGNTOT": float(V["VEGNTOT"][sl].mean()),
         "NPP": float(V["NPP"][sl].mean()), "GPP": float(V["GPP"][sl].mean()), "LAI": float(V["LAI"][sl].mean()), "ALD": float(V["ALD"][sl].mean()), "soilC": float(C[sl].mean()), "soilC_drift": d["soilC_drift"], "soilN_drift": d["soilN_drift"], "ORGN_drift": g.drift(V["ORGN"][sl]),
         "AVLN_drift": g.drift(V["AVLN"][sl]), "L1": d["L1"], "res_mean": gc["residual_mean"], "res_max": gc["residual_max_abs"], "closure": gc["closure"], "turnover": d["turnover"]}
    o["AVLN_eq_est"] = o["AVLN"] * (ni - don) / o["DIN"] if o["DIN"] > 1e-6 else None   # first-order estimate: DIN leaching proportional to AVLN, eq when gain -> 0
    o["DOC_40"] = 40 * don; o["DOC_40_drift_pts"] = 40 * don * 100 * 100 / o["soilC"]
    o["series5"] = {v: [round(float(x), 5) for x in V[v][::5]] for v in ("NLOST", "DONLOST", "AVLN", "NPP", "GPP", "ORGN")}
    d2 = pd.read_csv(S / site / "output/bageq_layer.csv"); d2 = d2[(d2.yr >= y0) & (d2.yr <= y1)]; ny = y1 - y0 + 1; L5 = d2[d2.il < 5]; l3 = d2[(d2.il == 3) & (d2.m == 6)]
    o["netmin"] = {"years": [y0, y1], "L1_5_output": float(L5.net_post.sum() / ny), "L1_5_net_raw": float(L5.net_raw.sum() / ny), "blackhole_months": int(d2[d2.il == 0].blackhole.sum()),
                   "l3_jul_raw": float(l3.net_raw.sum() / ny), "l3_jul_post": float(l3.net_post.sum() / ny), "l3_jul_n_raw_neg": int((l3.net_raw < 0).sum()), "l3_jul_n": int(len(l3)), "n_raw_neg_L1_5": int((L5.net_raw < 0).sum())}
    return o
R = {}
if mode == "screen":
    tags = ["K"] + [s["tag"] for s in json.load(open(Path.home() / "tem-dev/hg_t2/b1_lhs88.json"))["samples"]]
    import os; tags = os.environ["TAGS"].split() if os.environ.get("TAGS") else tags
    for t in tags: R[t] = one(f"N2_T_R88_B_{t}", 41, 60, 40, 59); R[t]["rec"] = json.load(open(S / f"N2_T_R88_B_{t}/r88_record.json"))
else:
    for t in sys.argv[3:]:
        site = f"N2_T_R88_B_{t}"; n = len(rd1(site, "NINPUT")); R[t] = one(site, n - 99, n, n - 100, n - 1); R[t]["rec"] = json.load(open(S / site / "r88_record.json"))
        # 100-yr windows for the drift / gain trace
        V = g.load([site]); R[t]["windows"] = {f"y{a}-{a+99}": g.gate(V, a, a + 99) for a in range(1, n - 98, 100)}
json.dump(R, open(out, "w"), indent=1, default=float); print("ok", list(R))
