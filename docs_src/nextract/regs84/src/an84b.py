#!/usr/bin/env python3
"""§84 item 3 scorer (read-only): mechanical check of bnf_avln_cap = 2. Chain 0 (F1SPIN baseline, bnf_avln_cap absent) = N2_T_R78_FA (1000) + N2_T_R81_S_FA (500) + N2_T_R82_F_FA (310); chain 1 = same first two + N2_T_R84_B_CAP2 (310, cap 2, same start restart). Windows of the 310-yr extension (eq years 1501-1810): N input (BNF; deposition is 0 in F1), N lost, gain, ORGN/AVLN/VEGNTOT, drifts (OLS slope x 100 / mean, % per 100 yr), L2 gate on the last 100 yr (L1 layer-count test as an82f). Per-year N closure of chain 1 extension. usage: an84b.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
C0 = ["N2_T_R78_FA", "N2_T_R81_S_FA", "N2_T_R82_F_FA"]; C1 = ["N2_T_R78_FA", "N2_T_R81_S_FA", "N2_T_R84_B_CAP2"]
def drift(x): t = np.arange(len(x)); return float(100 * np.polyfit(t, x, 1)[0] * 100 / np.mean(x))
def load(CH):
    f = lambda v: np.concatenate([np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), dtype=float)) for s in CH])
    V = {k: f(k) for k in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT", "DEADN", "DWDN", "MINEC", "SHLWC", "DEEPC")}
    dz = np.concatenate([m.rd(s, "LAYERDZ", "yearly", "eq") for s in CH]); V["cnt"] = np.sum(np.isfinite(dz) & (dz > 0), axis=1); return V
mode = lambda x: int(np.bincount(x).argmax())
def win(V, a, b):
    sl = slice(a, b); C = V["MINEC"] + V["SHLWC"] + V["DEEPC"]; N = V["ORGN"] + V["AVLN"]; c = V["cnt"][sl]; L1 = mode(c[:20]) == mode(c[-20:]); dC, dN = drift(C[sl]), drift(N[sl])
    return dict(years=[a + 1, b], NINPUT=float(V["NINPUT"][sl].mean()), NLOST=float(V["NLOST"][sl].mean()), gain=float((V["NINPUT"] - V["NLOST"])[sl].mean()), ORGN=float(V["ORGN"][sl].mean()), AVLN=float(V["AVLN"][sl].mean()), VEGNTOT=float(V["VEGNTOT"][sl].mean()),
                soilC=dC, soilN=dN, ORGN_drift=drift(V["ORGN"][sl]), MINEC=drift(V["MINEC"][sl]), L1=bool(L1), L2_C=bool(abs(dC) <= 0.5), L2_N=bool(abs(dN) <= 0.5), gate="pass" if (L1 and abs(dC) <= 0.5 and abs(dN) <= 0.5) else "FAIL")
R = {}
for k, CH in (("baseline_F1SPIN", C0), ("cap2", C1)):
    V = load(CH); n = len(V["NINPUT"]); assert n == 1810, n
    R[k] = {f"y{a+1}-{min(a+100,1810)}": win(V, a, min(a + 100, 1810)) for a in (1500, 1600, 1700)}; R[k]["y1711-1810"] = win(V, 1710, 1810); R[k]["y1801-1810"] = win(V, 1800, 1810)
    S = V["ORGN"] + V["AVLN"] + V["VEGNTOT"]; flux = V["NINPUT"] - V["NLOST"]; res = (S[1:] - S[:-1]) - flux[1:]; e = slice(1500, 1809)
    R[k]["closure_ext"] = dict(max_abs_residual=float(np.abs(res[e]).max()), mean_residual=float(res[e].mean()))
    R[k]["NINPUT_by_year_first10"] = [round(float(x), 4) for x in V["NINPUT"][1500:1510]]; R[k]["AVLN_by_year_first10"] = [round(float(x), 4) for x in V["AVLN"][1500:1510]]
    R[k]["series"] = {v: [round(float(x), 5) for x in V[v][1500:1810:10]] for v in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT")}
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in ("baseline_F1SPIN", "cap2"):
    print(k)
    for w, v in R[k].items():
        if isinstance(v, dict) and "gain" in v: print(" ", w, "in %.4f lost %.4f gain %.4f ORGN %.1f (drift %.3f) AVLN %.3f VEGN %.3f | soilC %.3f soilN %.3f MINEC %.3f L1 %s gate %s" % (v["NINPUT"], v["NLOST"], v["gain"], v["ORGN"], v["ORGN_drift"], v["AVLN"], v["VEGNTOT"], v["soilC"], v["soilN"], v["MINEC"], v["L1"], v["gate"]))
    print("  closure", R[k]["closure_ext"], "NINPUT first10", R[k]["NINPUT_by_year_first10"])
