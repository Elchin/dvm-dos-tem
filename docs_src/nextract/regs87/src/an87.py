#!/usr/bin/env python3
"""§87 item 1 (A0) scorer (read-only): 300-yr eq continuations N2_T_R87_A_<L|H> (mode 1, BNF 0.6 as written, n_don_leach 1, n_don_sol per arm) from a copy of the §86 F1 eq restart.
Per 100-yr window (1-100, 101-200, 201-300): gate85 gate + closure (NLOST includes DONLOST when n_don_leach is on), DON export (DONLOST), AVLN leaching = NLOST - DONLOST, gain/NINPUT, ORGN and soil C drift, AVLN, NPP, VEGNTOT.
Net min (locked rule, mode 1 -> model output, net_raw beside): bageq stage years 200-299 of the continuation (= the last 100 yr), L1-5 = il < 5.
Reference (no DON): the §86 mode-1 run N2_T_R86_M_A, eq y901-1000 (the same state 1000 yr earlier; no no-DON continuation was run: cost), from dataN86_m.json.
usage: an87.py OUT.json"""
import sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; W = {"y1-100": (1, 100), "y101-200": (101, 200), "y201-300": (201, 300)}
def rd(site, v):
    a = np.ma.filled(nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:], np.nan); return np.asarray(a[:, 0, 0], dtype=float)
R = {}
for k, sol in (("L", 0.020), ("H", 0.048)):
    site = f"N2_T_R87_A_{k}"; V = g.load([site]); n = len(V["NINPUT"]); assert n == 300, n
    V["NPP"] = np.nan_to_num(np.asarray(m.ysum(site, "NPP", "eq"), dtype=float)); V["DONLOST"] = rd(site, "DONLOST")
    o = {"n_don_sol": sol}
    for w, (a, b) in W.items():
        d = g.gate(V, a, b); sl = slice(a - 1, b)
        d.update(NPP=float(V["NPP"][sl].mean()), AVLN=float(V["AVLN"][sl].mean()), ORGN=float(V["ORGN"][sl].mean()), VEGNTOT=float(V["VEGNTOT"][sl].mean()), ORGN_drift=g.drift(V["ORGN"][sl]), DON=float(V["DONLOST"][sl].mean()), AVLN_leach=float((V["NLOST"][sl] - V["DONLOST"][sl]).mean()))
        d["N_gate_pass"] = bool(abs(d["soilN_drift"]) <= 0.5); d["C_gate_pass"] = bool(abs(d["soilC_drift"]) <= 0.5); o[w] = d
    o["series"] = {v: [round(float(x), 5) for x in V[v][::5]] for v in ("NLOST", "DONLOST", "ORGN", "AVLN", "NPP", "VEGNTOT")}
    d = pd.read_csv(S / site / "output/bageq_layer.csv"); d = d[(d.yr >= 200) & (d.yr <= 299)]; L5 = d[d.il < 5]; ny = 100
    o["netmin"] = {"years": [200, 299], "L1_5_output": float(L5.net_post.sum() / ny), "L1_5_net_raw": float(L5.net_raw.sum() / ny), "all_output": float(d.net_post.sum() / ny), "all_net_raw": float(d.net_raw.sum() / ny), "blackhole_months": int(d[d.il == 0].blackhole.sum())}
    R[k] = o
ref = json.load(open(Path.home() / "tem-dev/hg_t2/dataN86_m.json")); R["ref_mode1_noDON_y901-1000"] = {"gate": ref["mode1_BNF0.6"]["y901-1000"], "netmin": ref["netmin"]["mode1_BNF0.6_M_y900-999"]["L1_5"]}
json.dump(R, open(sys.argv[1], "w"), indent=1)
r = R["ref_mode1_noDON_y901-1000"]["gate"]; print("ref M y901-1000: NLOST %.4f gain/in %.3f ORGNd %.3f soilC %.3f soilN %.3f AVLN %.3f NPP %.1f netmin out %.4f raw %.4f" % (r["NLOST"], r["gain_over_input"], r["ORGN_drift"], r["soilC_drift"], r["soilN_drift"], r["AVLN"], r["NPP"], R["ref_mode1_noDON_y901-1000"]["netmin"]["net_post"], R["ref_mode1_noDON_y901-1000"]["netmin"]["net_raw"]))
for k in "LH":
    o = R[k]; print("arm", k, "sol", o["n_don_sol"])
    for w in W:
        v = o[w]; print(" ", w, "in %.3f NLOST %.4f DON %.4f AVLNleach %.4f gain/in %.3f ORGNd %.3f soilC %.3f soilN %.3f | AVLN %.3f NPP %.1f VEGN %.3f | res %.1e/%.1e L1 %s N-gate %s C-gate %s %s" % (v["NINPUT"], v["NLOST"], v["DON"], v["AVLN_leach"], v["gain_over_input"], v["ORGN_drift"], v["soilC_drift"], v["soilN_drift"], v["AVLN"], v["NPP"], v["VEGNTOT"], v["residual_mean"], v["residual_max_abs"], v["L1"], v["N_gate_pass"], v["C_gate_pass"], v["closure"]))
    print("  netmin", o["netmin"])
