#!/usr/bin/env python3
"""§78 fix-up of an78b: VEGC exists only as a monthly file (a stock), so the yearly stock is the December value, not a 12-month sum. Recomputes the C closure (per-year d(MINEC+SHLWC+DEEPC+VEGC+DEADC+DWDC) - (NPP - RHSOM - RHDWD)) and the VEGC gate means. usage: an78c.py OUT.json A B"""
import sys, json, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__file__)); import an78b as m
def vegc(site, st):
    a = m.rd(site, "VEGC", "monthly", st); a = a.reshape(a.shape[0], -1); a = np.nansum(a, axis=1); return a.reshape(-1, 12)[:, 11]
R = {}
for s in sys.argv[2:]:
    R[s] = {}
    for st in ("eq", "sp"):
        S = sum(m.ysum(s, v, st) for v in ("MINEC", "SHLWC", "DEEPC", "DEADC", "DWDC")) + vegc(s, st)
        f = m.ysum(s, "NPP", st) - m.ysum(s, "RHSOM", st) - m.ysum(s, "RHDWD", st)
        r = ((S[1:] - S[:-1]) - f[1:])[:-1]
        R[s][st] = dict(C_max_abs=float(np.abs(r).max()), C_mean=float(r.mean()), C_last100_max_abs=float(np.abs(r[-100:]).max()), C_resid_first10=[float(x) for x in r[:10]], VEGC_mean_900_999=float(vegc(s, st)[900:999].mean()) if st == "eq" else float(vegc(s, st)[180:199].mean()))
json.dump(R, open(sys.argv[1], "w"), indent=1); print(json.dumps(R, indent=1))
