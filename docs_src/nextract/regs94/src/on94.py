#!/usr/bin/env python3
"""§94 item 2: n_sink_budget ON vs OFF (T1 r=0.3 + T2, 75 yr): event files, N closure (gate85 over yr 1-75), pool / flux means, per-layer min AVLN. read-only."""
import sys, json, os, numpy as np, csv
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; R = {}
for lab, s in (("OFF", "N2_T_R94_B_OFFT"), ("ON", "N2_T_R94_B_ON"), ("D1", "N2_T_R92_D_D1"), ("CK", None)):
    if s is None: continue
    o = S / s / "output"; ev = o / "integrator_safety_net.csv"
    ne = (sum(1 for _ in open(ev)) - 1) if ev.exists() else 0; gd = o / "integrator_giveup_diag.csv"; ng = (sum(1 for _ in open(gd)) - 1) if gd.exists() else 0
    V = g.load([s]); G = g.gate(V, 1, len(V["NINPUT"]))
    r = dict(safety_net_events=ne, giveup_events=ng, gate=G)
    for v in ("NPP",): r[v] = float(np.nansum(np.asarray(m.ysum(s, v, "eq"), dtype=float)) / len(V["NINPUT"]))
    for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "AVLN", "ORGN", "VEGNTOT", "NLOST"): r[v] = float(np.mean(np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), dtype=float))))
    if (o / "diag_layer_nstate.csv").exists():
        rows = list(csv.DictReader(open(o / "diag_layer_nstate.csv"))); r["diag_cols"] = list(rows[0].keys())[:20] if rows else []
    R[lab] = r
print(json.dumps(R, indent=1, default=float))
json.dump(R, open(sys.argv[1], "w"), indent=1, default=float) if len(sys.argv) > 1 else None
