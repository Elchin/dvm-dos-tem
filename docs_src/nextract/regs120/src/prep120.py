#!/usr/bin/env python3
"""§120 site N2_T_R120_<PH>_<TAG>: HPC S21H (Havikpak, CMT01) sc-stage continuation (the S21H spin protocol: sc launches on the 20-yr 1950-69 daily block tiled).
Built from COPIES of the archived S21H case cs_base/HPC_Warming_nfeed (spinup config = S21H record model_settings, S21H parameters, input) ; restart = COPY of
restart0.nc (= spinP2 B/L08 final.nc, md5 e4258f24...) or, with RSITE, of sites2/<RSITE>/output/restart-sc.nc (+ sidecars, renamed to restart-eq.nc.*).
Forcing: first FY0.. FY0+N years of the endless tile of the 20-yr block (daily), CO2 tile alike. Refuses to overwrite.
usage: prep120.py PH TAG '{extra model_settings}' NYEARS [FY0]    env RSITE"""
import sys, re, json, shutil, hashlib, os
import numpy as np, netCDF4 as nc
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; ph, tag, extra, N = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), int(sys.argv[4]); FY0 = int(sys.argv[5]) if len(sys.argv) > 5 else 0
case = Path.home() / "tem-dev/fixab_check/cs_base/HPC_Warming_nfeed"; dst = T / f"N2_T_R120_{ph}_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
cm = json.loads((case / "case.json").read_text()); root = cm["stage_root"]["spinup"]
dst.mkdir(); shutil.copytree(case / "parameters", dst / "parameters"); shutil.copytree(case / "parameters", dst / "params");
(dst / "params").exists();  shutil.copytree(case / "spinup/input", dst / "input")
# forcing: tile of the first 20 yr (7300 days) of the S21H spin input
src = nc.Dataset(case / "spinup/input/projected-climate.nc"); nd = 20 * 365; idx = (np.arange(N * 365) + FY0 * 365) % nd
fc = dst / "input/projected-climate.nc"; fc.unlink()
with nc.Dataset(fc, "w") as d:
    for k, v in src.dimensions.items(): d.createDimension(k, None if k == "time" else len(v))
    t0 = float(src["time"][0])
    for k, v in src.variables.items():
        o = d.createVariable(k, v.dtype, v.dimensions); o.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != "_FillValue"})
        if "time" not in v.dimensions: o[:] = v[:]
        elif k == "time": o[:] = t0 + np.arange(N * 365, dtype=float)
        else: o[:] = np.asarray(v[:nd])[idx]
c = nc.Dataset(case / "spinup/input/projected-co2.nc"); y = np.asarray(c["year"][:]); co2 = np.asarray(c["co2"][:]); i0 = int(np.where(y == 1950)[0][0]); blk = co2[i0:i0 + 20]
fo = dst / "input/projected-co2.nc"; fo.unlink()
with nc.Dataset(fo, "w") as d:
    d.createDimension("year", N); a = d.createVariable("co2", c["co2"].dtype, ("year",)); b = d.createVariable("year", c["year"].dtype, ("year",))
    a[:] = blk[(np.arange(N) + FY0) % 20]; b[:] = 1950 + np.arange(N)
# restart
RS = os.environ.get("RSITE", ""); (dst / "restart_in").mkdir(); rin = dst / "restart_in/restart-eq.nc"
if RS:
    od = T / RS / "output"; rs = od / "restart-sc.nc"; assert rs.exists(), rs
    shutil.copy2(rs, rin)
    for sd in od.glob("restart-eq.nc.*"): shutil.copy2(sd, dst / "restart_in" / sd.name)
    for sd in od.glob("restart-sc.nc.*"): shutil.copy2(sd, dst / "restart_in" / ("restart-eq.nc" + sd.name[len("restart-sc.nc"):]))
else:
    rs = case / "restart0.nc"; shutil.copy2(rs, rin)
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (case / "spinup/config/config.js").read_text().replace(root, str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
over = {k: ms[k] for k in extra if k in ms}
ms.update(extra)
S = (Path.home() / "tem-dev/hg_t2/sites2/N2_T_R117_E_RIcx/spec.csv").read_text(); (dst / "spec.csv").write_text(S)
io["restart_from"] = str(rin); io["output_spec_file"] = str(dst / "spec.csv"); io["output_dir"] = str(dst / "output") + "/"
(dst / "output").mkdir(); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"ph": ph, "tag": tag, "extra": extra, "overrode": over, "years": N, "FY0": FY0, "restart_src": str(rs), "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest(),
       "restart_sc_stage": True, "params_calparbgc_md5": hashlib.md5((dst / "parameters/cmt_calparbgc.txt").read_bytes()).hexdigest(), "sidecars": sorted(p.name for p in (dst / "restart_in").iterdir()),
       "model_settings_n": len(ms)}
json.dump(rec, open(dst / "r120_record.json", "w"), indent=1); print(dst.name, json.dumps(rec)[:400])
