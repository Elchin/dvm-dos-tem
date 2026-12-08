#!/usr/bin/env python3
"""§129: fresh diagnostic site N2_T_R129_<tag> = copy of N2_T_R78_FA (params, norg, spec; config as written; mode 0, no DON). Nothing in place, refuses to overwrite.
Changes on the COPY's config only: --remove k1,k2 (key removed = binary default = legacy), --set k=v (JSON). output_nc_eq 1, sp/tr/sc 0 (only pr + eq are run). restart_from ''.
usage: prep129.py TAG [--remove k1,k2] [--set k=v ...] [--legacy]"""
import sys, json, re, shutil, argparse
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
ap = argparse.ArgumentParser(); ap.add_argument("tag"); ap.add_argument("--remove", default=""); ap.add_argument("--set", action="append", default=[]); ap.add_argument("--legacy", action="store_true"); a = ap.parse_args()
NEW = ["fire_n_redep_fix", "fire_c_bookkeep_fix", "monthly2daily_mean_preserving", "thermokarst", "rts_regrow_n_rate1", "rts_regrow_t_active", "deep_carbon", "rhmoistfrozen_override", "moss_dyn", "wetland",
       "thermokarst_folr", "thermokarst_c_resp_frac", "thermokarst_veg_remove_frac", "thermokarst_thaw_depth", "thermokarst_post_drainage", "thermokarst_excess_fraction", "thermokarst_excess_top", "thermokarst_excess_bottom",
       "thermal_solver", "moss_water_scheme", "moss_tc_scheme", "snowmelt_heat_cap", "richards_mass_guard", "richards_sat_deriv_fix", "richards_ksat_harmonic", "richards_lowsat_deriv_fix", "eq_nunlim_years", "energy_diag"]
src = T / "N2_T_R78_FA"; dst = T / f"N2_T_R129_{a.tag}"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
rem = [k for k in a.remove.split(",") if k] + (NEW if a.legacy else [])
rec = {"template": "N2_T_R78_FA", "tag": a.tag, "removed": {k: ms.get(k, "<absent>") for k in rem}, "set": {}}
for k in rem: ms.pop(k, None)
for kv in a.set:
    k, v = kv.split("=", 1); rec["set"][k] = {"old": ms.get(k, "<absent>"), "new": json.loads(v)}; ms[k] = json.loads(v)
io["restart_from"] = ""
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st == "eq" else 0
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
json.dump(rec, open(dst / "r129_record.json", "w"), indent=1); print(dst.name, json.dumps(rec)[:300])
