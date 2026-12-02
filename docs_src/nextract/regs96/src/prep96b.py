#!/usr/bin/env python3
"""§96 site N2_T_R96_<PH>_<TAG>: continuation of N2_T_R89_C_K from a COPY of its restart-eq.nc, CK config (copies of params, norg, spec.csv; nothing in place),
model_settings extra keys from JSON. SPEC: base = CK spec; nup = + yearly per-PFT NUPTAKEST / NUPTAKELAB / NUPTAKEORG (output only);
diag = nup + monthly LAI. Refuses to overwrite. usage: prep92.py PH TAG '{"key": value}' base|nup|diag"""
import sys, re, json, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; ph, tag, extra, spec = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), sys.argv[4]
src = T / "N2_T_R89_C_K"; dst = T / f"N2_T_R96_{ph}_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"; dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
S = (src / "spec.csv").read_text().splitlines()
if spec in ("nup", "diag"):
    S += ["NUPTAKEST,Structural nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,,invalid,double,", "NUPTAKELAB,Labile nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,invalid,invalid,double,",
          "NUPTAKEORG,Organic N uptake by plants,g/m2/time,y,,invalid,p,invalid,invalid,double,"]
if spec == "diag":
    S = [("LAI,LAI,m2/m2,y,m,invalid,,invalid,invalid,double," if l.startswith("LAI,") else l) for l in S]
(dst / "spec.csv").write_text("\n".join(S) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
OVR = {"rh_frozen_mode"}   # §96: keys the CK config sets to their default that an arm may override (recorded in the run record)
over = {}
for k in extra:
    if k in ms and k not in OVR: sys.exit(f"source already has {k}")
    if k in ms: over[k] = ms[k]
ms.update(extra)
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv")
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": src.name, "ph": ph, "tag": tag, "extra": extra, "overrode_source_values": over, "spec": spec, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest()}
json.dump(rec, open(dst / "r96_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
