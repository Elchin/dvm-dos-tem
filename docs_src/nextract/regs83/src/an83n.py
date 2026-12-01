#!/usr/bin/env python3
"""§83 item 1 (existing output only): N budget of the F1 A eq chain (original eq 1000 yr N2_T_R78_FA + §81 ext 500 yr N2_T_R81_S_FA + §82 ext 310 yr N2_T_R82_F_FA = eq yr 1-1810).
Per-year closure: dS_t = S_t - S_{t-1} against NINPUT_t - NLOST_t for several stock sets S (ORGN+AVLN, +VEGNTOT, +DEADN, +DWDN); residual in ulp32 of the stock. Inputs/losses/gain by 100-yr block, exponential fit of the gain (NINPUT-NLOST), time to gain < 0.1 of its yr-1401 value.
usage: an83n.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
CH = ["N2_T_R78_FA", "N2_T_R81_S_FA", "N2_T_R82_F_FA"]
def full(v): return np.concatenate([np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), dtype=float)) for s in CH])
V = {k: full(k) for k in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT", "DEADN", "DWDN")}
n = len(V["NINPUT"]); ulp = lambda x: np.spacing(np.float32(abs(x)))
flux = V["NINPUT"] - V["NLOST"]; R = dict(n_years=n)
sets = {"ORGN+AVLN": ["ORGN", "AVLN"], "ORGN+AVLN+VEGNTOT": ["ORGN", "AVLN", "VEGNTOT"], "ORGN+AVLN+VEGNTOT+DEADN": ["ORGN", "AVLN", "VEGNTOT", "DEADN"], "ORGN+AVLN+VEGNTOT+DEADN+DWDN": ["ORGN", "AVLN", "VEGNTOT", "DEADN", "DWDN"]}
R["closure"] = {}
for nm, ks in sets.items():
    S = sum(V[k] for k in ks); dS = S[1:] - S[:-1]; res = dS - flux[1:]
    tol = np.array([4 * ulp(s) for s in S[1:]], dtype=float)
    R["closure"][nm] = dict(mean_dS=float(dS.mean()), mean_flux=float(flux[1:].mean()), mean_residual=float(res.mean()), max_abs_residual=float(np.abs(res).max()), median_abs_residual=float(np.median(np.abs(res))), frac_years_within_4ulp32=float((np.abs(res) <= tol).mean()),
                            last100_mean_dS=float(dS[-100:].mean()), last100_flux=float(flux[-100:].mean()), last100_residual=float(res[-100:].mean()), signal_over_ulp=float(abs(dS[-100:].mean()) / ulp(S[-1])))
b = []
for a in range(0, n, 100):
    sl = slice(a, min(a + 100, n)); b.append(dict(years=[a + 1, min(a + 100, n)], NINPUT=float(V["NINPUT"][sl].mean()), NLOST=float(V["NLOST"][sl].mean()), gain=float(flux[sl].mean()), ORGN=float(V["ORGN"][sl].mean()), AVLN=float(V["AVLN"][sl].mean()), VEGNTOT=float(V["VEGNTOT"][sl].mean())))
R["blocks"] = b
t = np.arange(n); g = np.array([x["gain"] for x in b]); tb = np.array([(x["years"][0] + x["years"][1]) / 2 for x in b])
sel = (tb >= 500); p = np.polyfit(tb[sel], np.log(np.clip(g[sel], 1e-9, None)), 1); tau = -1 / p[0]
R["gain_fit"] = dict(tau_yr=float(tau), gain_at_yr1000=float(np.exp(np.polyval(p, 1000))), gain_at_yr1800=float(np.exp(np.polyval(p, 1800))), yr_gain_below_0p01=float((np.log(0.01) - p[1]) / p[0]), yr_gain_below_0p05=float((np.log(0.05) - p[1]) / p[0]))
Nstock = V["ORGN"] + V["AVLN"] + V["VEGNTOT"] + V["DEADN"] + V["DWDN"]; R["stock_last100_mean"] = float(Nstock[-100:].mean()); R["orgn_over_input_yr"] = float(V["ORGN"][-1] / V["NINPUT"][-100:].mean())
R["NLOST_over_NINPUT_last100"] = float(V["NLOST"][-100:].mean() / V["NINPUT"][-100:].mean()); R["NINPUT_unique_values_last100"] = sorted(set(np.round(V["NINPUT"][-100:], 5).tolist()))[:5]
R["NINPUT_cv_all"] = float(V["NINPUT"].std() / V["NINPUT"].mean()); R["NLOST_trend_per_100yr_last500"] = float(100 * np.polyfit(t[-500:], V["NLOST"][-500:], 1)[0])
# N safety net events (integrator_safety_net.csv of the eq chain sites)
sn = {}
for s in CH:
    f = Path.home() / f"tem-dev/hg_t2/sites2/{s}/output/integrator_safety_net.csv"
    if f.exists():
        L = f.read_text().splitlines()[1:]; sn[s] = dict(events=len(L), N_delivered_total=float(sum(float(x.split(",")[-1]) for x in L)) if L else 0.0)
    else: sn[s] = "no file"
R["safety_net"] = sn
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k, v in R["closure"].items(): print(k, "mean dS %.5f flux %.5f resid %.2e max|res| %.2e within4ulp %.2f | last100 dS %.5f flux %.5f res %.2e (signal/ulp %.0f)" % (v["mean_dS"], v["mean_flux"], v["mean_residual"], v["max_abs_residual"], v["frac_years_within_4ulp32"], v["last100_mean_dS"], v["last100_flux"], v["last100_residual"], v["signal_over_ulp"]))
for x in b: print(x["years"], "in %.4f lost %.4f gain %.4f ORGN %.2f AVLN %.3f VEGN %.2f" % (x["NINPUT"], x["NLOST"], x["gain"], x["ORGN"], x["AVLN"], x["VEGNTOT"]))
print(R["gain_fit"], R["NLOST_over_NINPUT_last100"], R["NINPUT_unique_values_last100"], R["NINPUT_cv_all"], R["NLOST_trend_per_100yr_last500"], sn)
