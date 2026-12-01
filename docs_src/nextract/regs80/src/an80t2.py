#!/usr/bin/env python3
"""§80 TOL follow-up (information only; the gate verdicts of an80t.py are not changed): which pools drift in the last 100 eq yr, and the detrended minority-vs-majority-count stock offset (hysteresis indicator free of the drift). usage: an80t2.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
SITES = {"F1_A": "N2_T_R78_FA", "F1_B": "N2_T_R78_FB", "INITA_A": "N2_T_R79_IA", "INITA_B": "N2_T_R79_IB", "B6_A": "N2_T_R79_BA", "B6_B": "N2_T_R79_BB"}
R = {}
for k, s in SITES.items():
    dz = m.rd(s, "LAYERDZ", "yearly", "eq"); cnt = np.sum(np.isfinite(dz) & (dz > 0), axis=1); a = slice(len(cnt) - 100, len(cnt)); t = np.arange(100); c = cnt[a]; maj = int(np.bincount(c).argmax()); mino = c != maj
    P = {v: m.ysum(s, v, "eq")[a] for v in ("MINEC", "SHLWC", "DEEPC", "ORGN", "AVLN")}; P["soilC"] = P["MINEC"] + P["SHLWC"] + P["DEEPC"]; P["soilN"] = P["ORGN"] + P["AVLN"]
    out = {}
    for v, x in P.items():
        sl, ic = np.polyfit(t, x, 1); res = x - (sl * t + ic); d = dict(mean=float(x.mean()), drift_pct_per_100yr=float(100 * abs(sl * 100) / x.mean()), detrended_sd_pct=float(100 * res.std() / x.mean()))
        if mino.any(): d["detrended_minority_minus_majority_pct"] = float(100 * (res[mino].mean() - res[~mino].mean()) / x.mean()); d["minority_years"] = int(mino.sum())
        out[v] = d
    R[k] = out
    print(k, " | ".join("%s drift %.3f%%/100yr, detr.sd %.3f%%%s" % (v, d["drift_pct_per_100yr"], d["detrended_sd_pct"], (", min-maj %.3f%%" % d["detrended_minority_minus_majority_pct"]) if "detrended_minority_minus_majority_pct" in d else "") for v, d in out.items() if v in ("MINEC", "SHLWC", "DEEPC", "soilC", "soilN")))
json.dump(R, open(sys.argv[1], "w"), indent=1)
