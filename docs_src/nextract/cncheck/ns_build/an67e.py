import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(arm, v):
    d = Dataset(T + f"sites2/N2_T_GRID_{arm}/output/{v}_yearly_eq.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
res = {}
for arm, (ya, yb) in {"B5": ((231, 266), (276, 316)), "B6": ((546, 581), (596, 636)), "B7": ((680, 713), (726, 766)), "B8": ((820, 860), (975, 999))}.items():
    O = g(arm, "ORGN"); R = g(arm, "SOMRAWC"); A = g(arm, "SOMA"); P = g(arm, "SOMPR"); C = g(arm, "SOMCR"); NM = g(arm, "NETNMIN"); AV = g(arm, "AVLN")
    L = O * (R + A) / np.maximum(R + A + P + C, 1e-9)
    def m(x, w): return np.nanmean(x[w[0]:w[1]], axis=0)
    b, a = (ya, yb)
    Lb, La = m(L, b), m(L, a)
    print(f"== {arm}: before y{b[0]}-{b[1]}, after y{a[0]}-{a[1]}")
    print("  LON by layer 0-9 before:", " ".join(f"{x:6.2f}" for x in Lb[:10]), " sum all", round(float(np.nansum(Lb)), 2), " sum L1-8", round(float(np.nansum(Lb[1:9])), 2))
    print("  LON by layer 0-9 after :", " ".join(f"{x:6.2f}" for x in La[:10]), " sum all", round(float(np.nansum(La)), 2), " sum L1-8", round(float(np.nansum(La[1:9])), 2))
    print("  AVLN layers 0-10 before:", " ".join(f"{x:6.3f}" for x in m(AV, b)[:11]), "| after:", " ".join(f"{x:6.3f}" for x in m(AV, a)[:11]))
    print("  NETNMIN layers 0-10 before:", " ".join(f"{x:6.3f}" for x in m(NM, b)[:11]), "| after:", " ".join(f"{x:6.3f}" for x in m(NM, a)[:11]))
    res[arm] = dict(LON_before=Lb.tolist(), LON_after=La.tolist(), sumLON_before=float(np.nansum(Lb)), sumLON_after=float(np.nansum(La)))
json.dump(res, open(T + "dataN2/an67e.json", "w"))
