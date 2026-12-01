#!/usr/bin/env python3
"""§78 REGS1 site prep (no run): fresh site N2_T_R78_<NAME> from a TEMPLATE site (default RBLD_F1: section 62 F1 recipe, pr100+eq1000 config, params copy) with
  --legacy   : the 28 model_settings keys that the record binaries (binP71, binM1RND, binROOTTF) do not implement are REMOVED from the config copy (so the union build uses its defaults);
  --set k=v  : extra model_settings (e.g. nimmob_thawshare=1).
Params, norg and spec are copied; all paths in config.js are re-pointed to the new site. Refuses to overwrite."""
import sys, re, json, shutil, argparse
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
NEW = ["fire_n_redep_fix", "fire_c_bookkeep_fix", "monthly2daily_mean_preserving", "thermokarst", "rts_regrow_n_rate1", "rts_regrow_t_active", "deep_carbon", "rhmoistfrozen_override", "moss_dyn", "wetland",
       "thermokarst_folr", "thermokarst_c_resp_frac", "thermokarst_veg_remove_frac", "thermokarst_thaw_depth", "thermokarst_post_drainage", "thermokarst_excess_fraction", "thermokarst_excess_top", "thermokarst_excess_bottom",
       "thermal_solver", "moss_water_scheme", "moss_tc_scheme", "snowmelt_heat_cap", "richards_mass_guard", "richards_sat_deriv_fix", "richards_ksat_harmonic", "richards_lowsat_deriv_fix", "eq_nunlim_years", "energy_diag"]
ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("--template", default="RBLD_F1"); ap.add_argument("--legacy", action="store_true"); ap.add_argument("--set", action="append", default=[]); a = ap.parse_args()
src = T / f"N2_T_{a.template}"; dst = T / f"N2_T_R78_{a.name}"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"):
    if (src / n).exists(): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
txt = (src / "config.js").read_text().replace(f"N2_T_{a.template}", f"N2_T_R78_{a.name}")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", txt)); ms = cfg["model_settings"]
if a.legacy:
    for k in NEW: ms.pop(k, None)
for kv in a.set:
    k, v = kv.split("=", 1); ms[k] = json.loads(v)
cfg["IO"]["restart_from"] = ""
(dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"template": a.template, "legacy": a.legacy, "set": a.set, "removed": [k for k in NEW if a.legacy and k in json.loads(re.sub(r"(?m)^\s*//.*$", "", txt))["model_settings"]], "ms_thermal_keys": {k: ms.get(k, "<absent>") for k in ("thermal_solver", "moss_water_scheme", "moss_tc_scheme", "moss_dyn", "org_tc_scheme", "snowmelt_heat_cap", "richards_ksat_harmonic", "richards_lowsat_deriv_fix", "deep_carbon", "energy_diag", "nimmob_thawshare", "thawfrac_decomp")}}
json.dump(rec, open(dst / "r78_record.json", "w"), indent=1); print(dst.name, json.dumps(rec["ms_thermal_keys"]))
