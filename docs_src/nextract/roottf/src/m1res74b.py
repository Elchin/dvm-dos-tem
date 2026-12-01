#!/usr/bin/env python3
"""Section 74 M1RES (0 core-h, read-only): is the double-precision N residual of the eq / sp budgets consistent with ONE float32 rounding per soil N pool and month (Integrator state y[] is float; n_safetynet_conserve 2 rounds the double accumulator to float at the end of every month)?
Expected rms of the sum of n independent roundings: sqrt(n_months * sum_l ulp(x_l)^2 / 12), ulp(x) = 2^(floor(log2 x) - 23); x_l = layer ORGN / AVLN (mean of the two bracketing restarts). Compare with the observed residuals of m1res74.json (z = resid / rms)."""
import netCDF4 as nc, numpy as np, os, json
T = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
ARMS = {"F1": ("RBLD_F1", "RBLD_S1"), "INITA": ("INITA_P1", "INITA_P1S"), "INITM": ("INITM_P1", "INITM_P1S"), "INIT_P1": ("INIT_P1", "INIT_P1S"), "B6": ("GRID_B6", "GRID_B6S")}
M = json.load(open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/m1res74.json")))
def lay(f, v):
    a = np.ma.filled(nc.Dataset(f)[v][:].astype(float), 0.0)[0, 0]; a[(a < 0) | (a > 1e30)] = 0.0; return a
def ulp(x):
    x = np.asarray(x, float); out = np.zeros_like(x); m = x > 0; out[m] = 2.0 ** (np.floor(np.log2(x[m])) - 23); return out
out = {}; zs = []
for k, (eq, sp) in ARMS.items():
    pr, e, s = (T + f"N2_T_{eq}/output/restart-pr.nc", T + f"N2_T_{eq}/output/restart-eq.nc", T + f"N2_T_{sp}/output/restart-sp.nc")
    r = {}
    for st, (a, b, nm) in (("eq", (pr, e, 12000)), ("sp", (e, s, 2400))):
        x = {v: 0.5 * (lay(a, v) + lay(b, v)) for v in ("orgn", "avln")}
        var = nm * float(np.sum(ulp(x["orgn"]) ** 2 + ulp(x["avln"]) ** 2) / 12.0); rms = var ** 0.5
        obs = M[k][f"{st}_budget"]["resid"]; r[st] = dict(rms_expected=rms, observed=obs, z=obs / rms, orgn_max=float(x["orgn"].max()), ulp_max=float(ulp(x["orgn"]).max()))
        zs.append(obs / rms)
    out[k] = r; print(k, {st: {a: (round(b, 6) if abs(b) > 1e-3 else float("%.2e" % b)) for a, b in v.items()} for st, v in r.items()})
zs = np.array(zs); print("z-scores (10):", np.round(zs, 2), "rms z %.2f, max |z| %.2f" % (np.sqrt((zs ** 2).mean()), np.abs(zs).max()))
json.dump(dict(per_arm=out, z=zs.tolist()), open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/m1res74b.json"), "w"), indent=1)
