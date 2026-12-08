# §129a: verify the user's recomputation of R79_IA L4 C:N (first mineral layer, yearly eq output: ORGN, SOMRAWC+SOMA+SOMCR+SOMPR); scale onto starts 19-22 by the ratio method and by the absolute-N (flux) method. Read-only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
o = Path.home() / "tem-dev/hg_t2/sites2/N2_T_R79_IA/output"
def g(v):
    d = nc.Dataset(o / f"{v}_yearly_eq.nc"); a = np.array(np.ma.filled(d[v][:].astype(float), np.nan), float); return a[:, :, 0, 0]
N, T = g("ORGN"), np.nan_to_num(g("LAYERTYPE"), nan=-1); C = g("SOMRAWC") + g("SOMA") + g("SOMCR") + g("SOMPR")
for a in (N, C): a[(a < -9000) | (np.abs(a) > 1e20)] = np.nan
ny = N.shape[0]; first = np.array([[i for i in range(N.shape[1]) if T[t, i] == 3][:3] for t in range(ny)])
def L(k, t): i = first[t, k]; return float(C[t, i]), float(N[t, i])
res = {"years": {}}
for y in (1, 50, 100, 150, 200, 250, 300, 400, 500, 700, 1000):
    r = {}
    for k, nm in enumerate(("L4", "L5", "L6")):
        c, n = L(k, y - 1); r[nm] = dict(C=round(c, 0), N=round(n, 2), CN=round(c / n, 2))
    res["years"][y] = r
print("user's check (L4 C:N): ", {y: res["years"][y]["L4"]["CN"] for y in res["years"]}); print("L5:", {y: res["years"][y]["L5"]["CN"] for y in res["years"]}); print("L6:", {y: res["years"][y]["L6"]["CN"] for y in res["years"]})
# restart-eq cross-check at end
cn = np.array([L(0, t)[0] / L(0, t)[1] for t in range(ny)]); Cs = np.array([L(0, t)[0] for t in range(ny)]); Ns = np.array([L(0, t)[1] for t in range(ny)])
yrs = np.arange(1, ny + 1)
def first_cross(arr, thr):
    idx = np.where(arr > thr)[0]; return int(yrs[idx[0]]) if len(idx) else None
res["scaling"] = {}
for s in (18, 19, 20, 21, 22):
    ratio = s * cn / cn[0]
    # flux method: same absolute N loss path, same fractional C path, applied to start N = C0/s
    c0 = Cs[0]; n_s = c0 / s; N_path = n_s - (Ns[0] - Ns); C_path = Cs  # absolute N loss as in R79_IA
    flux = C_path / N_path
    add = s + (cn - cn[0])
    res["scaling"][s] = dict(add_y300=round(float(add[299]), 2), add_exit23=first_cross(add, 23.0), add_y500=round(float(add[499]), 2), ratio_y300=round(float(ratio[299]), 2), flux_y300=round(float(flux[299]), 2), ratio_exit23=first_cross(ratio, 23.0), flux_exit23=first_cross(flux, 23.0),
                             ratio_y500=round(float(ratio[499]), 2), flux_y500=round(float(flux[499]), 2))
    print("start", s, res["scaling"][s])
# also L4 loss: N path
res["L4_N"] = {y: round(float(Ns[y - 1]), 1) for y in (1, 100, 200, 300, 500, 1000)}; res["L4_C"] = {y: round(float(Cs[y - 1]), 0) for y in (1, 100, 200, 300, 500, 1000)}
print("L4 N", res["L4_N"], "L4 C", res["L4_C"])
json.dump(res, open(sys.argv[1], "w"), indent=1)
