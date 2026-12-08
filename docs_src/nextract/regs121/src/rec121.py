#!/usr/bin/env python3
"""S121 read-only per-record detail: deep_carbon (config key or default 0), organic C:N bulk + L1-L3 (TYPEsoil 1/2) per active cell, AVLN column, CMT and lat/lon from the inputs."""
import json, re, sys, glob, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home()
def jl(p): return json.loads(re.sub(r"(?m)^\s*//.*$", "", Path(p).read_text()))
def res(p, base):
    p = str(p).replace("/workspace/bnf/", str(H / "box_archive/bnf") + "/")
    q = Path(p); 
    if not q.is_absolute(): q = Path(base) / q
    return q
def one(label, cfg, rst, base=None):
    o = dict(label=label, config=str(cfg).replace(str(H) + "/", "~/"), restart=str(rst).replace(str(H) + "/", "~/"))
    try:
        j = jl(cfg); ms = j["model_settings"]; io = j["IO"]; o["deep_carbon"] = ms.get("deep_carbon", "absent (default 0)")
        b = base or Path(cfg).parent.parent
        vf = res(io["veg_class_file"], b); 
        if not vf.exists(): vf = res(io["veg_class_file"], Path(cfg).parent)
        v = nc.Dataset(vf); veg = np.asarray(v["veg_class"][:]); o["veg_grid"] = veg.shape
        try: lat = np.asarray(v["lat"][:]); lon = np.asarray(v["lon"][:])
        except Exception: lat = lon = None
        try:
            mf = res(io["runmask_file"], b); mf = mf if mf.exists() else res(io["runmask_file"], Path(cfg).parent); mask = np.asarray(nc.Dataset(mf)["run"][:])
        except Exception: mask = np.ones_like(veg)
    except Exception as e: o["cfg_err"] = str(e)[:80]; veg = mask = lat = None
    try:
        d = nc.Dataset(rst); T = np.asarray(d["TYPEsoil"][:]); C = sum(np.asarray(d[k][:], float) for k in ("rawc", "soma", "sompr", "somcr")); N = np.asarray(d["orgn"][:], float); A = np.asarray(d["avln"][:], float)
        cells = []
        for y in range(T.shape[0]):
            for x in range(T.shape[1]):
                if mask is not None and mask.shape == T.shape[:2] and mask[y, x] != 1: continue
                t = T[y, x]; oo = np.where((t == 1) | (t == 2))[0]
                if len(oo) == 0 or not N[y, x, oo].sum() > 0: continue
                cl = dict(yx=(y, x), n_org=int(len(oo)), bulk=round(float(C[y, x, oo].sum() / N[y, x, oo].sum()), 1),
                          L1_3=[round(float(C[y, x, i] / N[y, x, i]), 1) if N[y, x, i] > 0 else None for i in oo[:3]],
                          orgC=round(float(C[y, x, oo].sum()), 0), avln_col=round(float(np.nansum(np.where(np.abs(A[y, x]) < 1e20, A[y, x], 0))), 3))
                if veg is not None and veg.shape == T.shape[:2]: cl["cmt"] = int(veg[y, x])
                if lat is not None and np.ndim(lat) == 2: cl["latlon"] = (round(float(lat[y, x]), 2), round(float(lon[y, x]), 2))
                elif lat is not None and np.ndim(lat) == 1 and len(lat) > y: cl["latlon"] = (round(float(lat[y]), 2), round(float(lon[x]), 2))
                cells.append(cl)
        o["cells"] = cells
    except Exception as e: o["rst_err"] = str(e)[:80]
    return o
S2 = H / "tem-dev/hg_t2/sites2"; CB = H / "tem-dev/fixab_check/cs_base"; GT = H / "tem-gt-alt-sites"
R = [("Toolik CMT06 CK (X3 lineage, RI test base)", S2 / "N2_T_R89_C_K/config.js", S2 / "N2_T_R89_C_K/output/restart-eq.nc", S2 / "N2_T_R89_C_K"),
     ("Toolik CMT05 T5_K (§116)", S2 / "N2_T_R116_T5_K/config.js", S2 / "N2_T_R116_T5_K/output/restart-eq.nc", S2 / "N2_T_R116_T5_K"),
     ("HPC S21H Warming_nfeed (restart0 = spinP2 B/L08)", CB / "HPC_Warming_nfeed/spinup/config/config.js", CB / "HPC_Warming_nfeed/restart0.nc", CB / "HPC_Warming_nfeed/spinup"),
     ("HPC S21H NoWarming_nonfeed", CB / "HPC_NoWarming_nonfeed/spinup/config/config.js", CB / "HPC_NoWarming_nonfeed/restart0.nc", CB / "HPC_NoWarming_nonfeed/spinup"),
     ("TVC S22 Warming_nfeed (restart0 = spinP2 end)", CB / "TVC_Warming_nfeed/spinup/config/config.js", CB / "TVC_Warming_nfeed/restart0.nc", CB / "TVC_Warming_nfeed/spinup"),
     ("TVC S22 NoWarming_nonfeed", CB / "TVC_NoWarming_nonfeed/spinup/config/config.js", CB / "TVC_NoWarming_nonfeed/restart0.nc", CB / "TVC_NoWarming_nonfeed/spinup"),
     ("TVC MIP set (tvc_hpc_mip)", H / "tvc_hpc_mip/dvm-dos-tem/TVC_Warming_nfeed/config/config.js", H / "tvc_hpc_mip/dvm-dos-tem/TVC_Warming_nfeed/output/restart-eq.nc", H / "tvc_hpc_mip/dvm-dos-tem/TVC_Warming_nfeed"),
     ("Betty Pingo W2 e1000 (stageE)", H / "stageE_wetland/runs/W2_runonoff_e1000_a/config.js", H / "stageE_wetland/runs/W2_runonoff_e1000_a/output/restart-eq.nc", H / "stageE_wetland/runs/W2_runonoff_e1000_a"),
     ("Betty Pingo W4x (stageE, later)", H / "stageE_wetland/runs/W4x_ps0_if0/config.js", H / "stageE_wetland/runs/W4x_ps0_if0/output/restart-eq.nc", H / "stageE_wetland/runs/W4x_ps0_if0"),
     ("Gydan CMT70 rmf1 B1 rmf0.05 k1", H / "cal-gydan/rmf1/runs/B1_e2000_rmf0.05_k1/config.js", H / "cal-gydan/rmf1/runs/B1_e2000_rmf0.05_k1/output/restart-eq.nc", H / "cal-gydan/rmf1/runs/B1_e2000_rmf0.05_k1"),
     ("GT-ALT C3 North Head NWT (cru1)", GT / "c3_cru1/full_eq_sp_tr/config/config.js", GT / "c3_cru1/full_eq_sp_tr/output/restart-eq.nc", GT / "c3_cru1/full_eq_sp_tr"),
     ("GT-ALT C3 North Head NWT (era5p)", GT / "c3_era5p/full_eq_sp_tr/config/config.js", GT / "c3_era5p/full_eq_sp_tr/output/restart-eq.nc", GT / "c3_era5p/full_eq_sp_tr"),
     ("GT-ALT R42 Tuymada Yakutsk", GT / "r42_default/full_eq_sp_tr/config/config.js", GT / "r42_default/full_eq_sp_tr/output/restart-eq.nc", GT / "r42_default/full_eq_sp_tr"),
     ("GT-ALT R42 sand", GT / "r42_sand/full_eq_sp_tr/config/config.js", GT / "r42_sand/full_eq_sp_tr/output/restart-eq.nc", GT / "r42_sand/full_eq_sp_tr"),
     ("GT-ALT U8 Franklin Bluffs", GT / "u8_franklin_bluffs/headline_full/config/config.js", GT / "u8_franklin_bluffs/headline_full/output/restart-eq.nc", GT / "u8_franklin_bluffs/headline_full"),
     ("US-BZB calibrated_site (zenodo)", H / "tem-dev/usbzb/archive/zenodo_archive/workflows/ch4_manuscript_files/calibrated_site/config/config.js", None, H / "tem-dev/usbzb/archive/zenodo_archive/workflows/ch4_manuscript_files/calibrated_site"),
     ("US-BZB runs/P", H / "tem-dev/usbzb/runs/P/config/config.js", H / "tem-dev/usbzb/runs/P/output/restart-eq.nc", H / "tem-dev/usbzb/runs/P")]
out = []
for lab, c, r, b in R:
    if r is None:
        g = sorted(glob.glob(str(b / "output*/restart-*.nc"))); r = g[0] if g else "none"
    o = one(lab, c, r, b); out.append(o)
    print(json.dumps({k: o.get(k) for k in ("label", "deep_carbon", "cfg_err", "rst_err")}), json.dumps(o.get("cells", [])[:4])[:600])
gy = []
for rr in sorted(glob.glob(str(H / "cal-gydan/rmf1/runs/*/output/restart-eq.nc"))):
    try:
        d = nc.Dataset(rr); t = np.asarray(d["TYPEsoil"][0, 0]); C = sum(np.asarray(d[k][0, 0], float) for k in ("rawc", "soma", "sompr", "somcr")); N = np.asarray(d["orgn"][0, 0], float); oo = np.where((t == 1) | (t == 2))[0]
        gy.append(float(C[oo].sum() / N[oo].sum()))
    except Exception: pass
print("Gydan rmf1 restarts n", len(gy), "bulk min/med/max", [round(x, 1) for x in (min(gy), float(np.median(gy)), max(gy))] if gy else None)
json.dump(dict(records=out, gydan_rmf1_bulk=gy), open(sys.argv[1], "w"), indent=1, default=str)
