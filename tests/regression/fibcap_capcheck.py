#!/usr/bin/env python3
"""fibcap_capcheck.py OUTPUT_DIR CAP [--stage eq] [--ctol 0.5] [--ntol 0.1]

Cap-on check for model_settings.fibric_max_thick on a FINISHED single- or multi-cell run:
  * thickness: the fibric horizon (LAYERTYPE 1, sum of LAYERDZ; December of every year) never
    exceeds CAP (relative slack 1e-6; the cap is applied once a year, before the thickness update);
  * C closure per year: d(SOC + VEGC + DEADC + DWDC) - (GPP - RECO [- DOCLEACH]) within --ctol gC/m2/yr;
  * N closure per year: d(VEGNTOT + ORGN + AVLN + DEADN + DWDN) - (NINPUT - NLOST [- NLOSTBR - DONLEACH])
    within --ntol gN/m2/yr (optional terms used when their monthly output exists).
Needs monthly LAYERTYPE, LAYERDZ, SOC, VEGC, DEADC, DWDC, GPP, RECO, VEGNTOT, ORGN, AVLN, DEADN,
DWDN, NINPUT, NLOST. The first 10 years are skipped for the closure (spin-in). Exit 0 = PASS.
"""
import argparse, os, sys
import numpy as np, netCDF4 as nc

ap = argparse.ArgumentParser()
ap.add_argument("outdir"); ap.add_argument("cap", type=float)
ap.add_argument("--stage", default="eq"); ap.add_argument("--ctol", type=float, default=0.5); ap.add_argument("--ntol", type=float, default=0.1)
o = ap.parse_args()

def rd(v, opt=False):
    f = os.path.join(o.outdir, "%s_monthly_%s.nc" % (v, o.stage))
    if not os.path.exists(f):
        if opt: return None
        sys.exit("missing " + f)
    with nc.Dataset(f) as x:
        a = np.ma.filled(x.variables[v][:].astype("f8"), np.nan)
    if v not in ("LAYERTYPE", "LAYERDZ"):
        while a.ndim > 3: a = np.nansum(a, axis=1)
    return a

lt, dz = rd("LAYERTYPE")[11::12], rd("LAYERDZ")[11::12]
fib = np.where(lt == 1, dz, 0.0).sum(axis=1)                 # (year, y, x)
cells = np.argwhere(np.isfinite(rd("SOC")[0]) & (rd("SOC")[0] > 0))
ok = True
def ysum(a): return a.reshape(-1, 12, *a.shape[1:]).sum(axis=1)
S = (rd("SOC") + rd("VEGC") + rd("DEADC") + rd("DWDC"))[11::12]
F = rd("GPP") - rd("RECO"); dl = rd("DOCLEACH", True); F = F - dl if dl is not None else F
cres = np.diff(S, axis=0) - ysum(F)[1:]
SN = (rd("VEGNTOT") + rd("ORGN") + rd("AVLN") + rd("DEADN") + rd("DWDN"))[11::12]
FN = rd("NINPUT") - rd("NLOST")
for t in ("NLOSTBR", "DONLEACH"):
    a = rd(t, True); FN = FN - a if a is not None else FN
nres = np.diff(SN, axis=0) - ysum(FN)[1:]
for (y, x) in cells:
    mx = float(np.nanmax(fib[:, y, x])); cm = float(np.nanmax(np.abs(cres[10:, y, x]))); nm = float(np.nanmax(np.abs(nres[10:, y, x])))
    good = mx <= o.cap * (1 + 1e-6) and cm < o.ctol and nm < o.ntol
    ok &= good
    print("cell (%d,%d): max fibric dz %.4f m (cap %.3f), max |C res| %.3e gC/m2/yr, max |N res| %.3e gN/m2/yr  %s"
          % (y, x, mx, o.cap, cm, nm, "PASS" if good else "FAIL"))
print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
