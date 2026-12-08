#!/usr/bin/env python3
"""S114: root biomass / root NPP / live root C:N (model) at yr 300 and y201-300 for REF300 chain, RI, C45, C46 (grid cell 0,0; PFT1 sedge, PFT2 grass; comp 2 = root)."""
import numpy as np, netCDF4 as nc, json
D = "/home/ejafarov/tem-dev/hg_t2/sites2/"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), 0.0, a)
arms = {"REF300": ("N2_T_R112_X_REF300", 0, 100), "RI": ("N2_T_R113_E_RIcx", 50, 150), "C45": ("N2_T_R113_E_C45x", 50, 150), "C46": ("N2_T_R114_E_C46x", 50, 150)}
o = {}
for k, (s, a, b) in arms.items():
    r = nc.Dataset(D + s + "/output/restart-eq.nc"); vc = m(r["vegc"][0, 0]); sn = m(r["strn"][0, 0]); c2n = m(r["vegC2N"][0, 0])
    npp = m(nc.Dataset(D + s + "/output/NPP_monthly_eq.nc")["NPP"][:])   # (time, comp, pft, y, x) or similar
    sh = npp.shape; o[k] = dict(npp_shape=list(sh), root_C_sedge=float(vc[2, 1]), root_C_grass=float(vc[2, 2]), root_C_all=float(vc[2].sum()), leaf_C_sedge=float(vc[0, 1]), root_N_sedge=float(sn[2, 1]), liveroot_CN_sedge=float(vc[2, 1] / sn[2, 1]), liveroot_CN_grass=float(vc[2, 2] / sn[2, 2]), c2n_param_sedge_root=float(c2n[2, 1]))
    x = npp[a * 12:b * 12]; x = x.reshape(x.shape[0], *sh[1:3], -1)[..., 0] if x.ndim > 3 else x
    o[k]["root_NPP_sedge_grass_gm2yr"] = float(x[:, 2, 1:3].sum(1).sum() / (b - a)) if x.shape[1] == 3 else None
    o[k]["NPP_total_gm2yr"] = float(x.sum() / (b - a))
json.dump(o, open("/home/ejafarov/tem-dev/nextract/wt/docs_src/nextract/regs114/root114.json", "w"), indent=1)
for k, v in o.items(): print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()})
