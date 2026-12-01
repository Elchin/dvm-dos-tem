#!/usr/bin/env python3
"""Section 79: fresh site N2_T_R79_<name> from a template site (params/norg copied, never in place). Refuses to overwrite.
  --template T (site N2_T_<T>); --spec-from S (default T); --keep A,B,..: keep only these spec rows; --unset k1,k2: remove model_settings keys (absent = legacy default);
  --set k=v; --restart: copy <template>/restart_in/restart-eq.nc into <new>/restart_in and point restart_from at it (else restart_from empty). Writes r79_record.json."""
import sys, re, json, shutil, argparse, hashlib, csv
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("--template", required=True); ap.add_argument("--spec-from"); ap.add_argument("--keep"); ap.add_argument("--unset", default=""); ap.add_argument("--set", action="append", default=[]); ap.add_argument("--restart", action="store_true"); a = ap.parse_args()
src = T / f"N2_T_{a.template}"; dst = T / f"N2_T_R79_{a.name}"; sp = T / f"N2_T_{a.spec_from or a.template}" / "spec.csv"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"):
    if (src / n).exists(): shutil.copytree(src / n, dst / n)
rows = list(csv.DictReader(open(sp))); fn = list(rows[0].keys())
if a.keep: k = set(a.keep.split(",")); rows = [r for r in rows if r["Name"] in k]
with open(dst / "spec.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fn); w.writeheader(); w.writerows(rows)
txt = (src / "config.js").read_text().replace(f"N2_T_{a.template}", f"N2_T_R79_{a.name}")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", txt)); ms = cfg["model_settings"]; removed = []
for k in [x for x in a.unset.split(",") if x]:
    if k in ms: ms.pop(k); removed.append(k)
for kv in a.set: k, v = kv.split("=", 1); ms[k] = json.loads(v)
md5 = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
if a.restart:
    (dst / "restart_in").mkdir(); shutil.copy2(src / "restart_in/restart-eq.nc", dst / "restart_in/restart-eq.nc")
    cfg["IO"]["restart_from"] = str(dst / "restart_in/restart-eq.nc")
else: cfg["IO"]["restart_from"] = ""
(dst / "config.js").write_text(json.dumps(cfg, indent=2))
keys = ("thermal_solver", "moss_water_scheme", "moss_tc_scheme", "org_tc_scheme", "snowmelt_heat_cap", "richards_ksat_harmonic", "richards_lowsat_deriv_fix", "moss_dyn", "energy_diag", "deep_carbon", "thawfrac_decomp", "nimmob_thawshare", "diag_layer_nstate")
rec = {"template": a.template, "spec_from": a.spec_from or a.template, "spec_rows": len(rows), "unset": removed, "set": a.set, "restart_md5": md5(dst / "restart_in/restart-eq.nc") if a.restart else None, "ms": {k: ms.get(k, "<absent>") for k in keys}}
json.dump(rec, open(dst / "r79_record.json", "w"), indent=1); print(dst.name, json.dumps(rec["ms"]), "restart", rec["restart_md5"])
