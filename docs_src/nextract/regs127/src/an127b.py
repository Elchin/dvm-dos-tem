# §127: when and where the CK record build moved N out of its first three mineral layers (yearly ORGN/LAYERTYPE/LAYERDZ/DONLOST/ALD of N2_T_R89_C_K; analysis only)
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2/N2_T_R89_C_K/output"
def rd(v):
    a = np.array(np.ma.filled(nc.Dataset(S / f"{v}_yearly_eq.nc")[v][:].astype(float), np.nan)); a[(a < -9000) | (np.abs(a) > 1e20)] = np.nan
    return a[:, :, 0, 0] if a.ndim == 4 else a[:, 0, 0]
N, T, Z = rd("ORGN"), rd("LAYERTYPE"), rd("LAYERDZ"); don = rd("DONLOST"); ald = rd("ALD"); nl = rd("NLOST"); ni = rd("NINPUT"); ny = N.shape[0]
print("eq years", ny, "| DONLOST mean", round(float(np.nanmean(don)), 4), "cum", round(float(np.nansum(don)), 1), "| NINPUT-NLOST cum", round(float(np.nansum(ni - nl)), 1), "| ALD mean", round(float(np.nanmean(ald)), 3))
res = []; prev = None
for y in list(range(0, 10)) + list(range(10, ny, max(1, ny // 40))) + [ny - 1]:
    t = np.nan_to_num(T[y], nan=-1); mi = [i for i in range(22) if t[i] == 3]; og = [i for i in range(22) if 0 < t[i] <= 2]; top = np.concatenate([[0], np.nancumsum(np.nan_to_num(Z[y]))[:-1]])
    r = dict(y=y + 1, nlay=int(np.sum(t >= 0)), n_org_layers=len(og), first_min=mi[0] if mi else None, top_first_min=float(top[mi[0]]) if mi else None, N_first3=float(np.nansum(N[y, mi[:3]])), N_first3_layers=[round(float(N[y, i]), 1) for i in mi[:3]], N_min_rest=float(np.nansum(N[y, mi[3:]])), N_org=float(np.nansum(N[y, og])), ald=float(ald[y]))
    res.append(r)
for r in res: print("y%5d nlay %2d org %d firstmin idx %s top %.3f | N first3 %6.1f %s | N rest min %7.1f | N org %6.1f | ALD %.2f" % (r["y"], r["nlay"], r["n_org_layers"], r["first_min"], r["top_first_min"], r["N_first3"], r["N_first3_layers"], r["N_min_rest"], r["N_org"], r["ald"]))
json.dump(res, open(sys.argv[1], "w"), indent=1)
