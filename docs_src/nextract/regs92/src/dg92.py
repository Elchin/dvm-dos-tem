#!/usr/bin/env python3
"""§92 item 1 (read-only analysis of the 75-yr diagnostic run D1 = T1 r=0.3 + T2, and D0 = off 2-yr, both with diag_layer_nstate and monthly LAI; plus the
§91 300-yr arms). Integrator safety-net events: month, layer, variable, layer state at the event (diag_layer_nstate, bageq), pool membership, the drain
coefficients on the layer AVLN (root extraction limiter <= A/tau, pooled draw, percolation), and the June-yr1 LAI question (first divergence of LAI / VEGC /
NPP / NUPTAKE vs physics). usage: dg92.py OUT.json"""
import sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; out = sys.argv[1]; R = {}
D1 = S / "N2_T_R92_D_D1/output"; D0 = S / "N2_T_R92_D_D0/output"
g = pd.read_csv(D1 / "integrator_giveup_diag.csv"); sn = pd.read_csv(D1 / "integrator_safety_net.csv")
g3 = pd.read_csv(S / "N2_T_R91_P_R03T2/output/integrator_giveup_diag.csv"); g3 = g3[g3.year_index < 75]
R["n_events_75yr"] = int(len(g)); R["same_as_300yr_run_first75"] = bool(len(g3) == len(g) and np.allclose(g3[["month", "layer", "t0"]].values, g[["month", "layer", "t0"]].values))
R["by_month_layer"] = {f"m{int(k[0])}_L{int(k[1])}_{k[2]}_{k[3]}": int(v) for k, v in g.groupby(["month", "layer", "pool", "reason"]).size().items()}
R["by_month"] = {int(k): int(v) for k, v in g.groupby("month").size().items()}
R["years_with_event"] = int(g.year_index.nunique()); R["first_event_year"] = int(g.year_index.min())
R["N_delivered_mean"] = float(sn.N_delivered_gm2.mean()); R["N_delivered_per_yr"] = float(sn.N_delivered_gm2.sum() / 75); R["C_delivered_per_yr"] = float(sn.C_delivered_gm2.sum() / 75)
dl = pd.read_csv(D1 / "diag_layer_nstate.csv"); bq = pd.read_csv(D1 / "bageq_layer.csv")
rows = []
for _, e in g.iterrows():
    y, m, L = int(e.year_index), int(e.month), int(e.layer)
    st = dl[(dl.yr == y) & (dl.m == m)].set_index("il"); prev = dl[(dl.yr == y) & (dl.m == m - 1)].set_index("il") if m > 0 else None
    b = bq[(bq.yr == y) & (bq.m == m)].set_index("il")
    types = st.type.to_dict(); thaw = {i: (st.ts[i] > 0) or (st.thawshare[i] > 0) for i in st.index}
    pool = []; i = 1
    while i in types and types[i] == 0: i += 1
    while i in types and types[i] in (1, 2) and thaw[i]: pool.append(i); i += 1
    a0 = float(e.avln_monthstart); rt = float(e.rtnextract)
    rows.append({"yr": y, "m": m, "layer": L, "type": int(types.get(L, -1)), "in_pool": L in pool, "pool": pool, "ts": float(st.ts.get(L, np.nan)), "thawshare": float(st.thawshare.get(L, np.nan)),
                 "ts_below": float(st.ts.get(L + 1, np.nan)), "avln_monthstart": a0, "avln_at_giveup": float(e.avln), "t0": float(e.t0), "rtnextract": rt, "rt_over_A": rt / a0 if a0 > 0 else None,
                 "netnmin_layer": float(e.netnmin), "totnetnmin": float(e.totnetnmin), "net_raw_month": float(b.net_raw.get(L, np.nan)), "net_post_month": float(b.net_post.get(L, np.nan)),
                 "pool_A_monthstart": float(sum(prev.avln[j] for j in pool)) if prev is not None and pool else None, "prev_layer": int(e.prev_layer), "test_at_dtmin": int(e.test_at_dtmin)})
E = pd.DataFrame(rows); R["events"] = rows
R["summary"] = {f"m{m}_L{L}": {"n": int(len(x)), "type": int(x.type.iloc[0]), "in_pool_frac": float(x.in_pool.mean()), "t0_mean": float(x.t0.mean()), "rt_over_A_median": float(x.rt_over_A.median()),
                               "netnmin_layer_pos_frac": float((x.netnmin_layer > 0).mean()), "ts_mean": float(x.ts.mean()), "ts_below_mean": float(x.ts_below.mean()), "A0_median": float(x.avln_monthstart.median())}
                for (m, L), x in E.groupby(["m", "layer"])}
# LAI question: first divergence D1 vs D0 (2 yr) and vs the §91 off arm P0 for the physics files
def mon(site, v):
    a = np.asarray(nc.Dataset(S / site / f"output/{v}_monthly_eq.nc")[v][:], dtype=float); return np.nan_to_num(a.reshape(a.shape[0], -1))
def yr(site, v):
    a = np.asarray(nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:], dtype=float); return np.nan_to_num(a.reshape(a.shape[0], -1))
lai1, lai0 = mon("N2_T_R92_D_D1", "LAI")[:24], mon("N2_T_R92_D_D0", "LAI")[:24]; vc1, vc0 = mon("N2_T_R92_D_D1", "VEGC")[:24], mon("N2_T_R92_D_D0", "VEGC")[:24]
np1, np0 = mon("N2_T_R92_D_D1", "NPP")[:24], mon("N2_T_R92_D_D0", "NPP")[:24]
fd = lambda a, b: int(np.where(np.any(a != b, axis=1))[0][0]) if np.any(a != b) else None
R["first_diff_month"] = {"LAI": fd(lai1, lai0), "VEGC": fd(vc1, vc0), "NPP": fd(np1, np0)}
R["LAI_months_0_11"] = {"D1": lai1[:12, 0].tolist(), "D0": lai0[:12, 0].tolist()}
R["VEGC_sum_months_4_8"] = {"D1": vc1[4:9].sum(1).tolist(), "D0": vc0[4:9].sum(1).tolist()}
for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"):
    R[v + "_yr1_D1_D0"] = [float(yr("N2_T_R92_D_D1", v)[0].sum()), float(yr("N2_T_R92_D_D0", v)[0].sum())]
def firstline(a, b):
    with open(a) as fa, open(b) as fb:
        fa.readline(); fb.readline()
        for i, (x, y) in enumerate(zip(fa, fb)):
            if x != y: return i, x.split(",")[:3], y.split(",")[:3]
    return None
R["water_first_diff_D1_vs_D0"] = firstline(D1 / "water_daily.csv", D0 / "water_daily.csv"); R["energy_first_diff_D1_vs_D0"] = firstline(D1 / "energy_daily.csv", D0 / "energy_daily.csv")
# arms of §91 (300 yr): safety-net counts per arm, for the attribution
R["safety_net_events_300yr"] = {t: (sum(1 for _ in open(S / f"N2_T_R91_P_{t}/output/integrator_safety_net.csv")) - 1) if (S / f"N2_T_R91_P_{t}/output/integrator_safety_net.csv").exists() else 0 for t in ("P0", "R01", "R03", "R10", "T2", "R03T2")}
json.dump(R, open(out, "w"), indent=1, default=str)
print(json.dumps({k: R[k] for k in ("n_events_75yr", "same_as_300yr_run_first75", "by_month_layer", "years_with_event", "N_delivered_per_yr", "summary", "first_diff_month", "water_first_diff_D1_vs_D0", "energy_first_diff_D1_vs_D0", "safety_net_events_300yr")}, indent=0, default=str))
print("LAI D1", [round(x, 4) for x in R["LAI_months_0_11"]["D1"]]); print("LAI D0", [round(x, 4) for x in R["LAI_months_0_11"]["D0"]])
for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG"): print(v, R[v + "_yr1_D1_D0"])
print(E.head(6).to_string())
