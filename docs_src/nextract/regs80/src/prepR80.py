#!/usr/bin/env python3
"""Section 80: fresh site N2_T_R80_<name> for an sp40 continuation from the end-of-eq restart of an existing arm (all copies, nothing in place; refuses to overwrite).
usage: prepR80.py NAME --src SITE [--set k=v ...] ; SITE = existing site dir name under sites2 (params, norg, spec.csv, config.js copied; output/restart-eq.nc copied to <new>/restart_in/)."""
import sys, re, json, shutil, argparse, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("--src", required=True); ap.add_argument("--set", action="append", default=[]); a = ap.parse_args()
src = T / a.src; dst = T / f"N2_T_R80_{a.name}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"
if not rs.exists(): sys.exit(f"no restart {rs}")
dst.mkdir()
for n in ("params", "norg"):
    if (src / n).exists(): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
txt = (src / "config.js").read_text().replace(str(src), str(dst))
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", txt)); ms = cfg["model_settings"]
for kv in a.set:
    k, v = kv.split("=", 1); ms[k] = json.loads(v)
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); cfg["IO"]["restart_from"] = str(dst / "restart_in/restart-eq.nc")
(dst / "config.js").write_text(json.dumps(cfg, indent=2))
md5 = hashlib.md5((dst / "restart_in/restart-eq.nc").read_bytes()).hexdigest()
keys = ("thermal_solver", "moss_water_scheme", "moss_tc_scheme", "org_tc_scheme", "snowmelt_heat_cap", "richards_ksat_harmonic", "richards_lowsat_deriv_fix", "thawfrac_decomp", "nimmob_thawshare", "diag_layer_nstate", "bageq_diag")
rec = {"src": a.src, "set": a.set, "restart_md5": md5, "ms": {k: ms.get(k, "<absent>") for k in keys}}
json.dump(rec, open(dst / "r80_record.json", "w"), indent=1); print(dst.name, json.dumps(rec["ms"]), md5)
