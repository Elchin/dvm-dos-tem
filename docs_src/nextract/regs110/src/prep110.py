#!/usr/bin/env python3
"""§110 site N2_T_R110_<PH>_<TAG>: continuation of N2_T_R89_C_K from a COPY of its restart-eq.nc, CK config (copies of params, norg, spec.csv; nothing in place),
model_settings extra keys from JSON. SPEC: base = CK spec; nup = + yearly per-PFT NUPTAKEST / NUPTAKELAB / NUPTAKEORG (output only);
diag = nup + monthly LAI. Refuses to overwrite. usage: prep92.py PH TAG '{"key": value}' base|nup|diag|tl|t5"""
import sys, re, json, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; ph, tag, extra, spec = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), sys.argv[4]
src = T / "N2_T_R89_C_K"; dst = T / f"N2_T_R110_{ph}_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"; dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
S = (src / "spec.csv").read_text().splitlines()
if spec in ("nup", "diag", "tl", "t5", "b2"):
    S += ["NUPTAKEST,Structural nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,,invalid,double,", "NUPTAKELAB,Labile nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,invalid,invalid,double,",
          "NUPTAKEORG,Organic N uptake by plants,g/m2/time,y,,invalid,p,invalid,invalid,double,"]
if spec == "t5":   # §99: nup + monthly TLAYER only (T5; output only)
    S = [l for l in S if l.split(",")[0] != "TLAYER"] + ["TLAYER,Temperature by layer,degree_C,y,m,invalid,invalid,invalid,forced,double,"]
B2 = spec == "b2"
if B2: spec = "tl"   # §102: b2 = tl + yearly layered SOM C (SOMRAWC/SOMA/SOMPR/SOMCR) for the B2a C:N drift (output only)
if spec == "tl":   # §98: nup + monthly TLAYER (T5) + C-closure terms (output only)
    add = {"TLAYER": "TLAYER,Temperature by layer,degree_C,y,m,invalid,invalid,invalid,forced,double,",
           "RHSOM": "RHSOM,Heterotrophic respiration,g/m2/time,y,m,invalid,invalid,invalid,,double,",
           "RHDWD": "RHDWD,Dead woody debris HR,g/m2/time,y,,invalid,invalid,invalid,invalid,double,",
           "DEADC": "DEADC,Standing dead C,g/m2,y,,invalid,invalid,invalid,invalid,double,",
           "DWDC": "DWDC,Dead woody debris C,g/m2/time,y,,invalid,invalid,invalid,invalid,double,",
           "VEGC": "VEGC,Total vegetation biomass carbon,g/m2,y,m,invalid,p,c,invalid,double,"}
    S = [l for l in S if l.split(",")[0] not in add] + list(add.values())
if B2:
    add = {n: "%s,%s,g/m2,y,,invalid,invalid,invalid,layer,double," % (n, d) for n, d in (("SOMRAWC", "Raw soil organic carbon"), ("SOMA", "Active soil organic carbon"), ("SOMPR", "Physically resistant soil organic carbon"), ("SOMCR", "Chemically resistant soil organic carbon"))}
    S = [l for l in S if l.split(",")[0] not in add] + list(add.values()); spec = "b2"
if spec == "diag":
    S = [("LAI,LAI,m2/m2,y,m,invalid,,invalid,invalid,double," if l.startswith("LAI,") else l) for l in S]
(dst / "spec.csv").write_text("\n".join(S) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
OVR = {"rh_frozen_mode"}   # §97: keys the CK config sets to their default that an arm may override (recorded in the run record)
over = {}
for k in extra:
    if k in ms and k not in OVR: sys.exit(f"source already has {k}")
    if k in ms: over[k] = ms[k]
ms.update(extra)
import os
RSITE = os.environ.get("RESTART_SITE", "")   # §102: restart copied from sites2/<RESTART_SITE>/output (chained runs), else the CK end state
if RSITE:
    rs = T / RSITE / "output/restart-eq.nc"
    if not rs.exists(): sys.exit(f"no restart {rs}")
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc")
for suf in (".nstarve_y0_x0.txt", ".frzhold.txt", ".thermal.txt", ".b2warm.json", ".d2mcn.txt", ".orgreinit.txt"):   # sidecars travel with the restart (copies)
    sd = rs.with_name(rs.name + suf)
    if sd.exists(): shutil.copy2(sd, dst / ("restart_in/restart-eq.nc" + suf))
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv")
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": (RSITE or src.name), "restart_site": RSITE, "ph": ph, "tag": tag, "extra": extra, "overrode_source_values": over, "spec": spec, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest()}
json.dump(rec, open(dst / "r110_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
