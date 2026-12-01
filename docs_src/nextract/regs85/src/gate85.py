#!/usr/bin/env python3
"""§85 item 4: gate reporting WITH N-budget closure, for every eq/sp/tr arm from now on (read-only on existing output).
Per window (default last 100 yr of the chain): the drift gate of an82f/an84b (L1 layer-count test; L2: |soil C drift| <= 0.5 and |soil N drift| <= 0.5 % per 100 yr, drift = OLS slope x 100 / mean) PLUS
  gain          = mean(NINPUT - NLOST)               g N m-2 yr-1      (net N the soil + vegetation keep)
  gain/NINPUT   = fraction of the input that is NOT lost  (0 = every input leaves, i.e. a closed turnover; 0.22 in the F1 baseline)
  residual      = dS - (NINPUT - NLOST) per year, S = ORGN + AVLN + VEGNTOT (mean, max |.|; numerical closure of the bookkeeping)
  accum         = dS/dt from the pools (mean of dS per yr) next to gain: they must agree within the residual
  CLOSURE       = "closed" if |mean residual| <= 1e-4 and max |residual| <= 1e-3 g N m-2 yr-1 (PROPOSED thresholds, bookkeeping closure only), and the turnover "converged" only if gain/NINPUT <= 0.05 (PROPOSED: N output within 5 % of input)
The drift gate says whether the pools still move; the closure block says whether the budget is closed and how far the system is from an input = output steady state (a pool drift below 0.5 %/100 yr can still hide gain/NINPUT = 0.2-0.3).
usage: gate85.py LABEL=SITE1+SITE2+... [LABEL=...] [--win A B] [--json OUT]   (eq stage; sites are directory names under sites2/, chained in order; years are 1-based inclusive A..B, default last 100)"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
def drift(x): t = np.arange(len(x)); return float(100 * np.polyfit(t, x, 1)[0] * 100 / np.mean(x))
mode = lambda x: int(np.bincount(x).argmax())
def load(CH, stage="eq"):
    f = lambda v: np.concatenate([np.nan_to_num(np.asarray(m.ysum(s, v, stage), dtype=float)) for s in CH])
    V = {k: f(k) for k in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT", "MINEC", "SHLWC", "DEEPC")}
    dz = np.concatenate([m.rd(s, "LAYERDZ", "yearly", stage) for s in CH]); V["cnt"] = np.sum(np.isfinite(dz) & (dz > 0), axis=1); return V
def gate(V, a, b):
    sl = slice(a - 1, b); C = V["MINEC"] + V["SHLWC"] + V["DEEPC"]; N = V["ORGN"] + V["AVLN"]; c = V["cnt"][sl]; L1 = mode(c[:20]) == mode(c[-20:]); dC, dN = drift(C[sl]), drift(N[sl])
    inp, lost = V["NINPUT"], V["NLOST"]; gain = float((inp - lost)[sl].mean()); S = V["ORGN"] + V["AVLN"] + V["VEGNTOT"]; dS = S[1:] - S[:-1]; res = dS - (inp - lost)[1:]; r = res[max(a - 2, 0):b - 1]; ds = dS[max(a - 2, 0):b - 1]
    closed = abs(r.mean()) <= 1e-4 and np.abs(r).max() <= 1e-3; gi = gain / float(inp[sl].mean())
    return dict(years=[a, b], NINPUT=float(inp[sl].mean()), NLOST=float(lost[sl].mean()), gain=gain, gain_over_input=gi, accum_dSdt=float(ds.mean()), residual_mean=float(r.mean()), residual_max_abs=float(np.abs(r).max()),
                soilC_drift=dC, soilN_drift=dN, L1=bool(L1), L2_C=bool(abs(dC) <= 0.5), L2_N=bool(abs(dN) <= 0.5), drift_gate="pass" if (L1 and abs(dC) <= 0.5 and abs(dN) <= 0.5) else "FAIL",
                closure="closed" if closed else "NOT closed", turnover="converged" if gi <= 0.05 else "not converged (gain/input %.2f)" % gi)
if __name__ == "__main__":
    args = sys.argv[1:]; win = None; out = None
    if "--win" in args: i = args.index("--win"); win = (int(args[i + 1]), int(args[i + 2])); del args[i:i + 3]
    if "--json" in args: i = args.index("--json"); out = args[i + 1]; del args[i:i + 2]
    R = {}
    for t in args:
        lab, sites = t.split("="); V = load(sites.split("+")); n = len(V["NINPUT"]); a, b = win if win else (n - 99, n); R[lab] = gate(V, a, b); g = R[lab]
        print("%-18s yr %d-%d | in %.4f lost %.4f gain %.4f gain/in %.3f accum %.4f res mean %.1e max %.1e | soilC %.3f soilN %.3f L1 %s | drift gate %s | closure %s | turnover %s" % (lab, a, b, g["NINPUT"], g["NLOST"], g["gain"], g["gain_over_input"], g["accum_dSdt"], g["residual_mean"], g["residual_max_abs"], g["soilC_drift"], g["soilN_drift"], g["L1"], g["drift_gate"], g["closure"], g["turnover"]))
    if out: json.dump(R, open(out, "w"), indent=1)
