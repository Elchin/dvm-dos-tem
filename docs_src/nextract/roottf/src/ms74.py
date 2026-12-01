#!/usr/bin/env python3
"""Section 74 MOSSSCOPE (0 core-h, read-only): live-moss C of the nonvascular PFTs (CMT06: 4 lichens, 5 feather moss, 6 Sphagnum) in existing eq / sp restarts and the thickness mode 2 of moss_dyn would give (d = C / (bulkden*cfrac*1000), default 25 kg/m3, 0.45 -> 112.5 gC/m2 per cm), clamp [0.001, 0.06 (lowland dmax)]."""
import netCDF4 as nc, numpy as np, os, json
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
R = {}
for k, site, f in (("F1_eq", "RBLD_F1", "restart-eq.nc"), ("INITA_eq", "INITA_P1", "restart-eq.nc"), ("INITM_eq", "INITM_P1", "restart-eq.nc"), ("A05_eq", "RTF_A05", "restart-eq.nc"),
                   ("F1_sp", "RBLD_S1", "restart-sp.nc"), ("INITA_sp", "INITA_P1S", "restart-sp.nc"), ("B6_sp", "GRID_B6S", "restart-sp.nc")):
    p = S + f"N2_T_{site}/output/{f}"
    if not os.path.exists(p): continue
    d = nc.Dataset(p); vc = np.ma.filled(d["vegc"][:].astype(float), np.nan)[0, 0]; cov = np.ma.filled(d["vegcov"][:].astype(float), np.nan)[0, 0]
    vc[(vc < -1e30)] = np.nan; c = np.nansum(vc, axis=0); dz = np.ma.filled(d["DZsoil"][:].astype(float), np.nan)[0, 0]
    cm = float(np.nansum(c[4:7])); thick = float(min(max(cm / (25 * 0.45 * 1000), 0.001), 0.06))
    R[k] = dict(vegc_parts_by_pft=c[:7].tolist(), vegcov=cov[:7].tolist(), C_moss=cm, mode2_thick_m=thick, dz_moss_layer=float(dz[0]),
                C_moss_parts={str(ip): np.nansum(vc[:, ip]).item() for ip in (4, 5, 6)})
    print(k, "moss C by PFT (4,5,6)", np.round(c[4:7], 1), "total %.1f gC/m2 -> mode-2 thickness %.4f m" % (cm, thick), "vegcov", np.round(cov[4:7], 3), "layer0 dz", dz[0])
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/ms74.json"), "w"), indent=1)
