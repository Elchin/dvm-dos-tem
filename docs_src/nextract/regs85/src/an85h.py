#!/usr/bin/env python3
"""§85 item 3 data (read-only, existing output): where does the sp stage run from the eq restart (union binR81, §83 site N2_T_R83_X_SP) first leave X3's in-process sp (cal-cmt06/j4/runs/R0_X3_fl03/run/stage1, last 73000 daily rows)? Per CSV: first row with any non-diagnostic difference and the columns; first row bsnow/rsnow; water W_snow / snw_sublim for days 0-80 of both; the restart-sp.nc variables classed identical / differing (from data83/an83x.json). usage: an85h.py OUT.json"""
import sys, json
from pathlib import Path
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage1"; D = Path.home() / "tem-dev/hg_t2/sites2/N2_T_R83_X_SP/output"; R = {}
for f in ("energy_daily.csv", "water_daily.csv", "moss_daily.csv"):
    mine = open(D / f).read().splitlines(); x3 = open(X / f).read().splitlines(); n = len(mine) - 1; xs = x3[-n:]; h = mine[0].split(","); sk = {"day"} | ({"bsnow", "rsnow"} if f.startswith("energy") else set())
    o = dict(rows=n, row0_diff={}, first_nondiag_row=None, first_nondiag_cols=[])
    a0 = mine[1].split(","); b0 = xs[0].split(",")
    o["row0_diff"] = {h[j]: [a0[j], b0[j]] for j in range(len(h)) if a0[j] != b0[j]}
    for i in range(n):
        a = mine[i + 1].split(","); b = xs[i].split(","); dc = [(h[j], a[j], b[j]) for j in range(len(h)) if a[j] != b[j] and h[j] not in sk]
        if dc: o["first_nondiag_row"] = i; o["first_nondiag_cols"] = dc[:10]; break
    if f == "water_daily.csv":
        ix = {c: h.index(c) for c in ("doy", "snow", "eet", "snw_sublim", "W_snow", "veg_snow")}
        o["days0_80"] = [[i] + [float(mine[i + 1].split(",")[ix[c]]) for c in ("snow", "snw_sublim", "W_snow")] + [float(xs[i].split(",")[ix[c]]) for c in ("snow", "snw_sublim", "W_snow")] for i in range(81)]
    R[f] = o
json.dump(R, open(sys.argv[1], "w"), indent=1); print({f: (R[f]["first_nondiag_row"], [c[0] for c in R[f]["first_nondiag_cols"]], list(R[f]["row0_diff"])) for f in R})
