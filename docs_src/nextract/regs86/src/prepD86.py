#!/usr/bin/env python3
"""§86 item 1: fresh site N2_T_R86_D_<A|B> copied from N2_T_R81_S_FA (params, norg, spec, config; all keys as written, bnf_asym 0.6; only IO paths/output_nc_*/restart_from change; parameters/ untouched; refuses to overwrite).
A: restart_from "" (in-process pr -> eq -> sp, run -p 10 -e 12 -s 1). B: restart_from = a COPY of A's restart-eq.nc (+ nstarve sidecar), run -p 0 -e 0 -s 1 (fresh process, sp from the file). usage: prepD86.py A|B"""
import sys, re, json, shutil
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; seg = sys.argv[1]; src = T / "N2_T_R81_S_FA"; dst = T / f"N2_T_R86_D_{seg}"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); io = cfg["IO"]
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 0
if seg == "B":
    rs = T / "N2_T_R86_D_A/output/restart-eq.nc"
    if not rs.exists(): sys.exit(f"no restart {rs}")
    (dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
    if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
    io["restart_from"] = str(dst / "restart_in/restart-eq.nc")
else: io["restart_from"] = ""
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2)); print(dst.name, "bnf_asym", cfg["model_settings"].get("bnf_asym"), "restart_from", io["restart_from"])
