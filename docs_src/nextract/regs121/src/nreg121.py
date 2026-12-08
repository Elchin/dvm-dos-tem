#!/usr/bin/env python3
"""S121 read-only: N regime of the deep_carbon-on candidates: stage nfeed flags, restart AVLN column (valid layers), last-10-yr GPP/NPP/AVLN/NLOST from existing outputs (eq or tr)."""
import json, re, glob, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); GT = H / "tem-gt-alt-sites"; S2 = H / "tem-dev/hg_t2/sites2"; CB = H / "tem-dev/fixab_check/cs_base"
R = {"Toolik CMT06 CK": S2 / "N2_T_R89_C_K", "GT C3 cru1": GT / "c3_cru1/full_eq_sp_tr", "GT C3 era5p": GT / "c3_era5p/full_eq_sp_tr", "GT R42": GT / "r42_default/full_eq_sp_tr",
     "GT R42 sand": GT / "r42_sand/full_eq_sp_tr", "GT U8 Franklin": GT / "u8_franklin_bluffs/headline_full", "BP W2": H / "stageE_wetland/runs/W2_runonoff_e1000_a",
     "Gydan B1": H / "cal-gydan/rmf1/runs/B1_e2000_rmf0.05_k1", "TVC S22 W_nfeed": H / "tem-dev/fixab_check/out/base/TVC_Warming_nfeed/spin000", "HPC S21H W_nfeed": H / "tem-dev/fixab_check/out/base/HPC_Warming_nfeed/spin000"}
def m(a): a = np.ma.filled(np.asarray(a, float) if not np.ma.isMaskedArray(a) else a.astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan; return a
out = {}
for k, d in R.items():
    o = {}; c = d / "config.js" if (d / "config.js").exists() else d / "config/config.js"
    try:
        j = json.loads(re.sub(r"(?m)^\s*//.*$", "", c.read_text())); st = j.get("stage_settings", {}); o["nfeed_eq_tr"] = (st.get("eq", {}).get("nfeed"), st.get("tr", {}).get("nfeed"), st.get("sc", {}).get("nfeed"))
        o["dc"] = j["model_settings"].get("deep_carbon", "absent"); od = j["IO"]["output_dir"]
    except Exception as e: o["cfg"] = str(e)[:60]
    od = d / "output"
    for rn in ("restart-eq.nc", "restart-sc.nc", "restart-tr.nc"):
        if (od / rn).exists():
            r = nc.Dataset(od / rn); A = m(r["avln"][:]); T = np.asarray(r["TYPEsoil"][:]); A[T < 0] = np.nan
            o["avln_col_" + rn] = round(float(np.nansum(A.reshape(-1, A.shape[-1])[0])), 4); break
    for v in ("GPP", "NPP", "AVLN", "NLOST", "NINPUT"):
        f = sorted(glob.glob(str(od / ("%s_yearly_*.nc" % v)))) + sorted(glob.glob(str(od / ("%s_monthly_*.nc" % v))))
        f = [x for x in f if x.endswith(("_eq.nc", "_tr.nc", "_sc.nc"))]
        if not f: continue
        f = sorted(f, key=lambda x: ("_tr" not in x, "_sc" not in x))[0]
        try:
            a = m(nc.Dataset(f)[v][:]); mon = "_monthly_" in f; n0 = a.shape[0]
            a = a.reshape(n0, -1) if a.ndim > 1 else a.reshape(n0, 1)
            if v in ("GPP", "NPP") and a.shape[1] > 1:
                pass
            s = np.nansum(a, 1)
            if mon: s = s[: (len(s) // 12) * 12].reshape(-1, 12); s = s.sum(1) if v in ("GPP", "NPP", "NLOST", "NINPUT") else s[:, 11]
            o[v] = (round(float(np.nanmean(s[-10:])), 4), Path(f).name)
        except Exception as e: o[v] = "ERR " + str(e)[:40]
    out[k] = o; print(k, json.dumps(o))
json.dump(out, open(str(H / "tem-dev/hg_t2/regr121/nreg121.json"), "w"), indent=1)
