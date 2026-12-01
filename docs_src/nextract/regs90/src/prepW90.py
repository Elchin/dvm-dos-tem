#!/usr/bin/env python3
"""§90 bit-identity sites N2_T_R90_W_<tag>: continuation of the §89 2000-yr no-change control N2_T_R89_C_K (same config as S11: n_rescale_mode 1,
n_don_leach 1 sol 0.022, bnf 0.6, fnloss 0.01) from a COPY of its restart-eq.nc; model_settings extra keys from JSON (none = keys absent).
Refuses to overwrite. usage: prepW90.py TAG '{"key": value, ...}'"""
import sys, re, json, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; tag, extra = sys.argv[1], json.loads(sys.argv[2])
src = T / "N2_T_R89_C_K"; dst = T / f"N2_T_R90_W_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"; dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
for k in ("fnloss_over_factor", "fnloss_drain_factor", "n_avln_perc", "avln_perc_r", "n_avln_pool"):
    if k in ms: sys.exit(f"source already has {k}")
ms.update(extra)
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv")
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": src.name, "tag": tag, "extra": extra, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest()}
json.dump(rec, open(dst / "r90_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
