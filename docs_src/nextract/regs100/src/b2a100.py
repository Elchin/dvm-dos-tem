#!/usr/bin/env python3
"""§100 item 3 (read-only, plan support): B2a increments (section 94/95 band: top mineral layer .. max ALD(last 100 yr) + 0.5 m) on the END STATE of a run
(restart-eq.nc), at mineral C:N targets 18.9 / 21 / 22.5 / 24.6, applied as in PLAN_B2_warmstart_s95 (dN_i = max(0, C_i/target - ORGN_i), ORGN only).
Split: active (layer top < max ALD) vs permafrost (top >= max ALD); rooted L4-L6-type share (top < 0.5 m). usage: b2a100.py OUT.json SITE [SITE...]"""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; R = {}
for s in sys.argv[2:]:
    O = S / s / "output"; rd = lambda f, v: np.asarray(nc.Dataset(O / f)[v][:], dtype=float)
    DZ, TY, ALD = rd("LAYERDZ_yearly_eq.nc", "LAYERDZ")[-1, :, 0, 0], rd("LAYERTYPE_yearly_eq.nc", "LAYERTYPE")[-1, :, 0, 0], rd("ALD_yearly_eq.nc", "ALD")[:, 0, 0]
    r = nc.Dataset(O / "restart-eq.nc"); C = sum(np.asarray(r[v][0, 0, :], float) for v in ("rawc", "soma", "sompr", "somcr")); N = np.asarray(r["orgn"][0, 0, :], float); AV = np.asarray(r["avln"][0, 0, :], float)
    dz = np.where(np.isfinite(DZ) & (DZ > 0) & (DZ < 1e30), DZ, 0.0); top = np.cumsum(dz) - dz; nl = int(np.sum(dz > 0))
    mx = float(np.nanmax(ALD[-100:])); lim = mx + 0.5
    M = [i for i in range(nl) if int(TY[i]) == 3]; A = [i for i in M if top[i] < lim]
    lay = [dict(il=i, top=float(top[i]), dz=float(dz[i]), C=float(C[i]), ORGN=float(N[i]), AVLN=float(AV[i]), CN=float(C[i] / N[i]), active=bool(top[i] < mx)) for i in A]
    inc = {}
    for cn in (18.9, 21.0, 22.5, 24.6):
        d = {l["il"]: max(0.0, l["C"] / cn - l["ORGN"]) for l in lay}
        inc[str(cn)] = dict(B2a=sum(d.values()), active=sum(v for i, v in d.items() if top[i] < mx), permafrost=sum(v for i, v in d.items() if top[i] >= mx),
                            rooted_top05=sum(v for i, v in d.items() if top[i] < 0.5), per_layer={str(i): v for i, v in d.items()})
    R[s] = dict(maxALD_last100=mx, meanALD_last100=float(np.nanmean(ALD[-100:])), band_limit_m=lim, B2a_C=sum(l["C"] for l in lay), B2a_ORGN=sum(l["ORGN"] for l in lay),
                B2a_AVLN=sum(l["AVLN"] for l in lay), increments=inc, layers=lay)
    print(s, "maxALD %.3f band<%.3f" % (mx, lim), " ".join("%s:%.0f(act %.0f, pf %.0f, top0.5 %.0f)" % (k, v["B2a"], v["active"], v["permafrost"], v["rooted_top05"]) for k, v in inc.items()))
    for l in lay: print("  L%d top %.3f C %.0f N %.2f CN %.1f AVLN %.4f %s" % (l["il"], l["top"], l["C"], l["ORGN"], l["CN"], l["AVLN"], "act" if l["active"] else "pf"))
json.dump(R, open(sys.argv[1], "w"), indent=1)
