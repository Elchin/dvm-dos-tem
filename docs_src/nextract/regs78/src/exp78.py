#!/usr/bin/env python3
"""§78: export yearly series of the two R4 arms (eq and sp) to one json for the figures. usage: exp78.py OUT.json"""
import sys, json, numpy as np, an78b as m
R = {}
for nm in ("FA", "FB"):
    s = "N2_T_R78_" + nm; R[nm] = {}
    for st in ("eq", "sp"):
        d = {}
        for v in ("ORGN", "AVLN", "NETNMIN", "NPP", "GPP", "NLOST", "NUPTAKEORG", "LAI"): d[v] = [float(x) for x in m.ysum(s, v, st)]
        d["ALD"] = [float(x) for x in m.rd(s, "ALD", "yearly", st).reshape(-1)]
        lt = m.rd(s, "LAYERDZ", "yearly", st); d["nlayers"] = [int(np.sum(np.isfinite(r) & (r > 0))) for r in lt]
        T = m.rd(s, "TLAYER", "monthly", st); dz = np.nanmean(m.rd(s, "LAYERDZ", "yearly", st)[:20], axis=0); top = np.concatenate([[0], np.cumsum(np.nan_to_num(dz))[:-1]]); mid = top + np.nan_to_num(dz) / 2; ok = np.nan_to_num(dz) > 0
        TT = T.reshape(-1, 12, T.shape[1]); d["T5_JJA"] = [float(np.interp(0.05, mid[ok], TT[i, 5:8].mean(0)[ok])) for i in range(len(TT))]
        R[nm][st] = d
json.dump(R, open(sys.argv[1], "w")); print("ok")
