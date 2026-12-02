#!/usr/bin/env python3
"""§100 figure data (read-only): series for fig199/fig200. usage: fx100.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"
ys = lambda s, v: np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), float))
ald = lambda s: np.asarray(m.rd(s, "ALD", "yearly", "eq"), float).reshape(-1)
R = {}
for s in ("N2_T_R100_I_G3I", "N2_T_R98_G_G3T"): R[s] = dict(ALD=ald(s).tolist(), NPP=ys(s, "NPP").tolist())
v = "N2_T_R100_V_V2C"; F = [l.split() for l in open(S / v / "run.log") if l.startswith("FRZN ")]; I = [l.split() for l in open(S / v / "run.log") if l.startswith("FRZI ")]
st = ys(v, "ORGN") + ys(v, "AVLN") + ys(v, "VEGNTOT"); fl = ys(v, "NINPUT") - ys(v, "NLOST"); H = np.array([float(x[2]) for x in F]); res = np.diff(st) - fl[1:]
R[v] = dict(H=H.tolist(), hin=[float(x[3]) for x in F], hout=[float(x[4]) for x in F], imm_hold=[float(x[2]) for x in I], imm_avln=[float(x[3]) for x in I], imm_short=[float(x[4]) for x in I],
            res=res.tolist(), resH=(res + np.diff(H)).tolist(), ALD=ald(v).tolist(), NPP=ys(v, "NPP").tolist())
for b, l in (("N2_T_R100_B_B0", "N2_T_R98_G_G3T"), ("N2_T_R100_B_B2", v)):
    R[b] = dict(ref=l, dALD=(ald(b) - ald(l)[50:100]).tolist(), dAVLN=(ys(b, "AVLN") - ys(l, "AVLN")[50:100]).tolist(), dNPP=(ys(b, "NPP") - ys(l, "NPP")[50:100]).tolist())
json.dump(R, open(sys.argv[1], "w"))
print({k: len(v.get("ALD", v.get("dALD", []))) for k, v in R.items()})
