#!/usr/bin/env python3
"""§91 item 3, two output-only checks (read-only, existing 2000-yr eq output of CK = N2_T_R89_C_K and the B1 confirms N2_T_R88_B_CS11 / CS12 / CS21):
(1) where the ORGN gain lands: ORGN summed by layer type each year (moss 0, organic fibric+humic 1-2, mineral 3), change y1-100 -> y1901-2000 and the
    last-window slope; (2) bulk soil C:N trend: (SHLWC+DEEPC+MINEC)/ORGN, organic (SHLWC+DEEPC)/ORGN_org, mineral MINEC/ORGN_min per 100-yr window,
    against the CMT06 litter C:N (lcclnc 41.3) and the SOM C:N used for mineralisation (nmincnsoil 29.73), params/cmt_bgcsoil.txt (copies).
usage: ck91.py OUT.json LABEL:SITE ..."""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; out = sys.argv[1]
def ncv(site, v):
    a = nc.Dataset(S / site / f"output/{v}_yearly_eq.nc")[v][:]; return np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, dtype=float)
R = {"refs": {"litter_CN_lcclnc": 41.3, "SOM_CN_nmincnsoil": 29.73}}
for spec in sys.argv[2:]:
    lab, site = spec.split(":"); OR = ncv(site, "ORGN")[:, :, 0, 0]; T = ncv(site, "LAYERTYPE")[:, :, 0, 0]; Z = ncv(site, "LAYERDZ")[:, :, 0, 0]
    ok = np.isfinite(Z) & (Z > 0); OR = np.where(ok, OR, 0.0); T = np.where(ok, T, -1)
    g = {k: np.sum(np.where(np.isin(T, v), OR, 0.0), axis=1) for k, v in (("moss", [0]), ("organic", [1, 2]), ("mineral", [3]))}
    sh, dp, mi = (ncv(site, v)[:, 0, 0] for v in ("SHLWC", "DEEPC", "MINEC")); tot = g["moss"] + g["organic"] + g["mineral"]
    n = len(tot); W = [(a, min(a + 100, n)) for a in range(0, n, 100)]
    w = lambda x, a, b: float(np.mean(x[a:b]))
    win = {f"y{a+1}-{b}": {"ORGN_moss": w(g["moss"], a, b), "ORGN_org": w(g["organic"], a, b), "ORGN_min": w(g["mineral"], a, b), "CN_bulk": w((sh + dp + mi) / tot, a, b),
                           "CN_org": w((sh + dp) / np.maximum(g["organic"] + g["moss"], 1e-9), a, b), "CN_min": w(mi / np.maximum(g["mineral"], 1e-9), a, b),
                           "n_org_layers": w(np.sum(np.isin(T, [1, 2]), axis=1), a, b), "n_min_layers": w(np.sum(T == 3, axis=1), a, b)} for a, b in W}
    f, l = win[f"y1-100"], win[f"y{W[-1][0]+1}-{W[-1][1]}"]; dmoss, dorg, dmin = (l[k] - f[k] for k in ("ORGN_moss", "ORGN_org", "ORGN_min")); dt = dmoss + dorg + dmin
    slope = {k: float(np.polyfit(np.arange(100), g[k][-100:], 1)[0]) for k in g}
    R[lab] = {"site": site, "windows": win, "gain_first_to_last": {"moss": dmoss, "organic": dorg, "mineral": dmin, "total": dt, "share_organic": dorg / dt if dt else None, "share_mineral": dmin / dt if dt else None},
              "slope_last100_gN_per_yr": slope, "CN_bulk_first_last": [f["CN_bulk"], l["CN_bulk"]], "CN_org_first_last": [f["CN_org"], l["CN_org"]], "CN_min_first_last": [f["CN_min"], l["CN_min"]]}
    print(lab, "dORGN moss %.2f org %.2f min %.2f (org share %.2f) | slope last100 org %.4f min %.4f | C:N bulk %.1f->%.1f org %.1f->%.1f min %.1f->%.1f"
          % (dmoss, dorg, dmin, dorg / dt, slope["organic"], slope["mineral"], f["CN_bulk"], l["CN_bulk"], f["CN_org"], l["CN_org"], f["CN_min"], l["CN_min"]))
json.dump(R, open(out, "w"), indent=1, default=float)
