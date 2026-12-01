import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(site, v):
    d = Dataset(T + f"sites2/{site}/output/{v}_yearly_eq.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
out = {}
for k, site, w in [("F1", "N2_T_RBLD_F1", (950, 1000)), ("B1", "N2_T_GRID_B1", (950, 1000)), ("B5", "N2_T_GRID_B5", (950, 1000)), ("B6_pre", "N2_T_GRID_B6", (545, 581)), ("B6_post", "N2_T_GRID_B6", (950, 1000)), ("B8", "N2_T_GRID_B8", (950, 1000))]:
    try:
        O = g(site, "ORGN"); C = sum(g(site, v) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    except Exception as e:
        print(k, "ERR", e); continue
    Om = np.nanmean(O[w[0]:w[1]], 0); Cm = np.nanmean(C[w[0]:w[1]], 0); cn = Cm / np.maximum(Om, 1e-9)
    n = int((Om > 0.01).sum()); tot = Cm.sum() / Om.sum()
    # organic-layer groups: layers 1-4 (shallow, indexes 1..3 fibric, 4 first deep) and all organic layers
    print(f"{k:8s} nORGNlayers {n}  C:N by layer 1-9: " + " ".join(f"{x:5.1f}" for x in cn[1:10]) + f" | layers1-4 C:N {Cm[1:5].sum()/Om[1:5].sum():5.1f} | layers1-3 {Cm[1:4].sum()/Om[1:4].sum():5.1f} | all {tot:5.1f} | ORGN {Om.sum():.0f} C {Cm.sum():.0f}")
    out[k] = dict(cn_layers=cn.tolist(), cn_1_4=float(Cm[1:5].sum() / Om[1:5].sum()), cn_all=float(tot), ORGN=float(Om.sum()), C=float(Cm.sum()))
json.dump(out, open(T + "dataN2/an67g.json", "w"))
