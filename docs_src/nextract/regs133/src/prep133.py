#!/usr/bin/env python3
"""§133 site N2_T_R133_<TAG>: continuation from a COPY of the restart in sites2/<RESTART_SITE>/output (default N2_T_R113_E_RIcx = RI year 300), the same config,
params, norg and spec as that site (copies; nothing in place), extra model_settings from argv[2] (JSON; keys already in the source are refused unless they are
listed in argv[3] as override keys). All sidecars of the restart travel as copies. Refuses to overwrite. usage: prep133.py TAG '{"key": value}' [override keys comma list]"""
import sys, re, json, shutil, hashlib, os
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; tag, extra = sys.argv[1], json.loads(sys.argv[2]); ovr = set(sys.argv[3].split(",")) if len(sys.argv) > 3 and sys.argv[3] else set()
RS = os.environ.get("RESTART_SITE", "N2_T_R113_E_RIcx"); src = T / "N2_T_R113_E_RIcx"; dst = T / f"N2_T_R133_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = T / RS / "output/restart-eq.nc"
if not rs.exists(): sys.exit(f"no restart {rs}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
txt = (src / "config.js").read_text().replace(str(src), str(dst)); cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", txt)); ms = cfg["model_settings"]; io = cfg["IO"]; over = {}
for k in extra:
    if k in ms and k not in ovr: sys.exit(f"source already has {k}")
    if k in ms: over[k] = ms[k]
ms.update(extra)
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc")
for sd in rs.parent.glob(rs.name + ".*"): shutil.copy2(sd, dst / "restart_in" / sd.name)
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv"); io["output_dir"] = str(dst / "output") + "/"
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"restart_site": RS, "tag": tag, "extra": extra, "overrode_source_values": over, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest(), "sidecars": sorted(p.name for p in (dst / "restart_in").iterdir()),
       "params_md5": {p.name: hashlib.md5(p.read_bytes()).hexdigest() for p in sorted((dst / "params").glob("*.txt"))}}
json.dump(rec, open(dst / "r133_record.json", "w"), indent=1); print(dst.name, json.dumps({k: rec[k] for k in ("restart_site", "extra", "restart_md5", "sidecars")}))
