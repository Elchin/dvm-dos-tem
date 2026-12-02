#!/usr/bin/env python3
"""§94 item 4 (0-run read): where CK's soil N sits and where its ORGN gain went; size of a B2a (top mineral layer .. max ALD + 0.5 m) vs full-column (B2b) mineral
N increment at mineral C:N targets 21 (Koyama 2014 headline), 18.9 / 22.5 (Koyama measured bounds), 24.6 (whole-soil arm). Read-only on N2_T_R89_C_K output."""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/sites2/N2_T_R89_C_K/output"
rd = lambda f, v: np.asarray(nc.Dataset(O / f)[v][:], dtype=float)
ON, DZ, TY, ALD = rd("ORGN_yearly_eq.nc", "ORGN")[:, :, 0, 0], rd("LAYERDZ_yearly_eq.nc", "LAYERDZ")[:, :, 0, 0], rd("LAYERTYPE_yearly_eq.nc", "LAYERTYPE")[:, :, 0, 0], rd("ALD_yearly_eq.nc", "ALD")[:, 0, 0]
r = nc.Dataset(O / "restart-eq.nc"); C = sum(np.asarray(r[v][0, 0, :], dtype=float) for v in ("rawc", "soma", "sompr", "somcr")); NR = np.asarray(r["orgn"][0, 0, :], dtype=float); AV = np.asarray(r["avln"][0, 0, :], dtype=float)
ny = ON.shape[0]; maxald = float(np.nanmax(ALD[-100:])); meanald = float(np.nanmean(ALD[-100:])); lim = maxald + 0.5
def geo(y):
    dz = np.where(np.isfinite(DZ[y]) & (DZ[y] > 0) & (DZ[y] < 1e30), DZ[y], 0.0); top = np.cumsum(dz) - dz; return dz, top, TY[y]
dz, top, ty = geo(ny - 1); nl = int(np.sum(dz > 0))
# moss layer(s) are counted in the column depth used by ALD? report both the full-column top and the top relative to the first non-moss layer
L = []
for i in range(nl):
    L.append(dict(il=i, type=int(ty[i]), top=float(top[i]), dz=float(dz[i]), C=float(C[i]), ORGN=float(NR[i]), AVLN=float(AV[i]), CN=float(C[i] / NR[i]) if NR[i] > 0 else None,
                  ORGN_y1=float(ON[0, i]), ORGN_end=float(ON[-1, i])))
min_ = [l for l in L if l["type"] == 3]; z0 = min_[0]["top"]
A = [l for l in min_ if l["top"] < lim]; Bb = [l for l in min_ if l["top"] >= lim]
inc = {}
for cn in (18.9, 21.0, 22.5, 24.6):
    f = lambda S: sum(l["C"] / cn - l["ORGN"] for l in S)
    inc[str(cn)] = dict(B2a=f(A), B2b_rest=f(Bb), full=f(min_), B2a_pos=sum(max(l["C"] / cn - l["ORGN"], 0) for l in A))
# where the ORGN gain went (2000-yr CK): by type and by depth band at the end-year geometry (mineral layers below the organic stack keep their geometry)
gain_by = {}
d1, t1, ty1 = geo(0)
for lab, sel in (("organic(type<3)", lambda l: l["type"] < 3), ("B2a mineral", lambda l: l["type"] == 3 and l["top"] < lim), ("deep mineral", lambda l: l["type"] == 3 and l["top"] >= lim)):
    gain_by[lab] = dict(end=sum(l["ORGN_end"] for l in L if sel(l)), y1_samelayers=sum(l["ORGN_y1"] for l in L if sel(l)))
gain_by["total"] = dict(end=float(np.nansum(np.where(ON[-1] < 1e30, ON[-1], 0))), y1=float(np.nansum(np.where(ON[0] < 1e30, ON[0], 0))))
# the last-1000-yr gain per layer (geometry check: same layer count and types at both ends)
y0 = ny - 1000; same = bool(np.array_equal(TY[y0][:nl], TY[-1][:nl]) and np.allclose(geo(y0)[0][:nl], dz[:nl]))
g1000 = {lab: float(sum(ON[-1, l["il"]] - ON[y0, l["il"]] for l in L if s(l))) for lab, s in (("organic", lambda l: l["type"] < 3), ("B2a", lambda l: l["type"] == 3 and l["top"] < lim), ("deep", lambda l: l["type"] == 3 and l["top"] >= lim))}
R = dict(years=ny, maxALD_last100=maxald, meanALD_last100=meanald, B2a_limit_m=lim, top_mineral_m=z0, n_layers=nl, n_B2a=len(A), n_B2b_rest=len(Bb),
         mineral_C=sum(l["C"] for l in min_), mineral_ORGN=sum(l["ORGN"] for l in min_), B2a_C=sum(l["C"] for l in A), B2a_ORGN=sum(l["ORGN"] for l in A),
         organic_C=sum(l["C"] for l in L if l["type"] < 3), organic_ORGN=sum(l["ORGN"] for l in L if l["type"] < 3), increments=inc, orgn_by_band=gain_by,
         last1000_geometry_same=same, orgn_gain_last1000=g1000, layers=L)
print(json.dumps({k: v for k, v in R.items() if k != "layers"}, indent=1))
for l in L: print("%2d t%d top %.3f dz %.3f C %9.1f N %8.2f CN %6.1f AVLN %.4f  dN(1000y) %.3f" % (l["il"], l["type"], l["top"], l["dz"], l["C"], l["ORGN"], l["CN"] or -1, l["AVLN"], ON[-1, l["il"]] - ON[y0, l["il"]]))
if len(sys.argv) > 1: json.dump(R, open(sys.argv[1], "w"), indent=1)
