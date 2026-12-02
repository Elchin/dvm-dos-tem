#!/usr/bin/env python3
"""§98 item 3 (read-only): rh_frozen_nrelease closure. S = ORGN + AVLN + VEGNTOT (yearly outputs), held pool H from the FRZN year-end lines of run.log
(FRZN yr H in out). Per-year residual = dS - (NINPUT - NLOST) without and with dH (the held pool is outside the output pools). Also NPP / ALD / gain vs the
gate-1 control G1 over the same years. usage: g98b.py OUT.json SITE REF YEARS"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; s, ref, Y = sys.argv[2], sys.argv[3], int(sys.argv[4])
def ys(site, v): return np.asarray(m.ysum(site, v, "eq"), float)[:Y]
def stock(site): return ys(site, "ORGN") + ys(site, "AVLN") + ys(site, "VEGNTOT")
H = np.array([float(l.split()[2]) for l in open(S / s / "run.log") if l.startswith("FRZN ")])[:Y]
fin = np.array([float(l.split()[3]) for l in open(S / s / "run.log") if l.startswith("FRZN ")])[:Y]
fout = np.array([float(l.split()[4]) for l in open(S / s / "run.log") if l.startswith("FRZN ")])[:Y]
R = {}
for site in (s, ref):
    st = stock(site); fl = ys(site, "NINPUT") - ys(site, "NLOST"); res = np.diff(st) - fl[1:]
    r = dict(res_mean=float(res.mean()), res_max_abs=float(np.abs(res).max()), gain=float(fl.mean()), NPP=float(np.nan_to_num(ys(site, "NPP")).mean()),
             ALD=float(np.nanmean(np.asarray(m.rd(site, "ALD", "yearly", "eq"), float).reshape(-1)[:Y])))
    if site == s:
        resH = res + np.diff(H); r.update(resH_mean=float(resH.mean()), resH_max_abs=float(np.abs(resH).max()), hold_end_mean_last20=float(H[-20:].mean()),
                                          hold_in_mean=float(fin[1:].mean()), hold_out_mean=float(fout[1:].mean()), hold_years=int(len(H)),
                                          closed_with_hold=bool(abs(resH.mean()) <= 1e-4 and np.abs(resH).max() <= 1e-3))
    R[site] = r
for k, v in R.items(): print(k, json.dumps(v))
json.dump(R, open(sys.argv[1], "w"), indent=1)
