# §124 sizing arithmetic only (no model, no model code). Inputs: regr123/bud123.json (existing output summary) + §85/§88/§89 numbers quoted in sec124.md
import json, math, sys
from pathlib import Path
B = json.load(open(Path.home() / "tem-dev/hg_t2/regr123/bud123.json")); R = B["RI"]["y201-300"]; F = B["fate"]
I, over, drain, don, N = R["NINPUT"], R["over"], R["drain"], R["DONLOST"], R["NLOST"]; gain = R["dSTOCK_per_yr"]; Eorg, Eall = R["ORGNorg_end"], R["ORGN_end"]
OBS = 0.048; out = {"RI_y201_300": dict(I=I, over=over, drain=drain, don=don, nlost=N, gain=gain, gain_pct=100 * gain / I, ORGNorg=Eorg, ORGN=Eall)}
need = gain - 0.05 * I; out["extra_loss_for_5pct"] = need
out["k_on_5pct"] = dict(organic_only=need / Eorg, all_orgn=need / Eall)
def tot(**kw): s = over + drain + don + kw.get("new", 0); return dict(total_export=s, ratio_obs=s / OBS, **kw)
out["export_5pct"] = tot(new=need)
# two-box excess: organic layers (X_o) -> deeper ORGN (X_d), kd from RI-REF organic excess decay (fate), loss k*X_o only from organic
xo = {1: F["y1"]["dORGNorg"], 100: F["y100"]["dORGNorg"], 200: F["y200"]["dORGNorg"], 300: F["y300"]["dORGNorg"]}
kd = {f"{a}-{b}": math.log(xo[a] / xo[b]) / (b - a) for a, b in ((1, 100), (100, 200), (200, 300))}; out["kd_per_yr"] = kd; kdm = sum(kd.values()) / 3; out["kd_mean"] = kdm
def total_frac(k, t, kd=kdm):
    s = kd + k; return math.exp(-s * t) * (1 - kd / s) + kd / s
def solve(target, t):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if total_frac(m, t) > target: lo = m
        else: hi = m
    return 0.5 * (lo + hi)
for tag, t in (("e_fold_300yr", 300), ("e_fold_200yr", 200), ("e_fold_500yr", 500)):
    k = solve(math.exp(-1), t); out[tag] = dict(k_org=k, new_term_at_ORGNorg_y300=k * Eorg, floor_kd_over_s=kdm / (kdm + k), **tot(new=k * Eorg))
out["frac_lost_by_300_at_k5pct"] = 1 - total_frac(need / Eorg, 300)
out["floor_lost_frac_long_run_at_k5pct"] = (need / Eorg) / (need / Eorg + kdm)
for tau in (200, 300, 500): out[f"all_orgn_tau{tau}"] = dict(k_all=1 / tau, new_term=Eall / tau, ratio_input=Eall / tau / I, ratio_obs=Eall / tau / OBS)
out["current_all_orgn_tau_yr"] = Eall / N; out["excess_efold_now_yr"] = 1 / ((F["cum_extra_loss_300yr"]["NLOST"] / 300) / (0.5 * (F["y1"]["dORGN"] + F["y300"]["dORGN"])))
# input side: line through the two existing eq arms with the same fnloss 0.01 (S85: F1SPIN I 0.6 NLOST 0.4691; rebuild I 0.15 NLOST 0.0999)
b = (0.4691 - 0.0999) / (0.6 - 0.15); a = 0.4691 - b * 0.6; out["loss_vs_input_line"] = dict(a=a, b=b, share_floor_pct=100 * (1 - b))
out["gain_share_pct_at_input"] = {str(i): 100 * (i - (a + b * i)) / i for i in (0.10, 0.15, 0.30, 0.60)}
out["input_for_5pct_if_loss_fixed"] = dict(I=N / 0.95, cut_pct=100 * (1 - N / 0.95 / I))
out["input_for_5pct_if_gain_fixed"] = {str(g): g / 0.05 for g in (0.05, 0.061, 0.072, 0.10)}
out["loss_needed_95pct"] = {str(i): 0.95 * i for i in (0.15, 0.6)}
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
