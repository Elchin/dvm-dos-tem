#!/usr/bin/env python3
"""§115 site N2_T_R115_<PH>_<TAG>: continuation from a COPY of the CK restart (or of sites2/<RESTART_SITE>/output when RESTART_SITE is set), CK config,
copies of params/norg/spec.csv (nothing in place). Env CNEVENBR=<v>: in the COPY of cmt_bgcvegetation.txt, CMT06 cnevenbr for Sedges and Grasses
(cols 1, 2) is set to v (litter C:N lever, §115). spec b2 as §112. Refuses to overwrite. usage: prep115.py PH TAG '{"key": value}' b2"""
import sys, re, json, shutil, hashlib, os
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; ph, tag, extra, spec = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), sys.argv[4]
assert spec == "b2"
src = T / "N2_T_R89_C_K"; dst = T / f"N2_T_R115_{ph}_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"; dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
CB = os.environ.get("CNEVENBR", ""); edit = None
if CB:
    p = dst / "params/cmt_bgcvegetation.txt"; L = p.read_text().split("\n"); cur = None; hit = 0
    for i, l in enumerate(L):
        mm = re.match(r"//\s*CMT(\d+)", l)
        if mm: cur = int(mm.group(1))
        if cur == 6 and l.rstrip().endswith("//cnevenbr:"):
            body, com = l.split("//", 1); v = body.split(); old = (v[1], v[2]); v[1] = v[2] = "%.2f" % float(CB)
            L[i] = "  ".join(v) + "        //" + com; edit = dict(line=i + 1, old_sedge_grass=old, new=v[1:3], text=L[i]); hit += 1
    if hit != 1: sys.exit(f"cnevenbr CMT06 hits {hit}")
    p.write_text("\n".join(L))
S = (src / "spec.csv").read_text().splitlines()
S += ["NUPTAKEST,Structural nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,,invalid,double,", "NUPTAKELAB,Labile nitrogen uptake by vegetation,g/m2/time,y,,invalid,p,invalid,invalid,double,",
      "NUPTAKEORG,Organic N uptake by plants,g/m2/time,y,,invalid,p,invalid,invalid,double,"]
add = {"TLAYER": "TLAYER,Temperature by layer,degree_C,y,m,invalid,invalid,invalid,forced,double,",
       "RHSOM": "RHSOM,Heterotrophic respiration,g/m2/time,y,m,invalid,invalid,invalid,,double,",
       "RHDWD": "RHDWD,Dead woody debris HR,g/m2/time,y,,invalid,invalid,invalid,invalid,double,",
       "DEADC": "DEADC,Standing dead C,g/m2,y,,invalid,invalid,invalid,invalid,double,",
       "DWDC": "DWDC,Dead woody debris C,g/m2/time,y,,invalid,invalid,invalid,invalid,double,",
       "VEGC": "VEGC,Total vegetation biomass carbon,g/m2,y,m,invalid,p,c,invalid,double,"}
S = [l for l in S if l.split(",")[0] not in add] + list(add.values())
add = {n: "%s,%s,g/m2,y,,invalid,invalid,invalid,layer,double," % (n, d) for n, d in (("SOMRAWC", "Raw soil organic carbon"), ("SOMA", "Active soil organic carbon"), ("SOMPR", "Physically resistant soil organic carbon"), ("SOMCR", "Chemically resistant soil organic carbon"))}
S = [l for l in S if l.split(",")[0] not in add] + list(add.values())
if os.environ.get("RHLAYER"): S = [l for l in S if not l.startswith("RHSOM,")] + ["RHSOM,Heterotrophic respiration,g/m2/time,y,,invalid,invalid,invalid,layer,double,"]   # S115 diag: yearly RHSOM by layer (output only)
(dst / "spec.csv").write_text("\n".join(S) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
OVR = {"rh_frozen_mode"}; over = {}
for k in extra:
    if k in ms and k not in OVR: sys.exit(f"source already has {k}")
    if k in ms: over[k] = ms[k]
ms.update(extra)
RSITE = os.environ.get("RESTART_SITE", "")
if RSITE:
    rs = T / RSITE / "output/restart-eq.nc"
    if not rs.exists(): sys.exit(f"no restart {rs}")
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc")
for suf in (".nstarve_y0_x0.txt", ".frzhold.txt", ".thermal.txt", ".b2warm.json", ".d2mcn.txt", ".orgreinit.txt", ".bgcq.txt", ".gtt.txt"):
    sd = rs.with_name(rs.name + suf)
    if sd.exists(): shutil.copy2(sd, dst / ("restart_in/restart-eq.nc" + suf))
for sd in rs.parent.glob(rs.name + ".*"):   # any other sidecar (F4/F5) travels too (copies)
    tgt = dst / "restart_in" / sd.name
    if not tgt.exists(): shutil.copy2(sd, tgt)
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv")
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": (RSITE or src.name), "restart_site": RSITE, "ph": ph, "tag": tag, "extra": extra, "overrode_source_values": over, "spec": spec, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest(),
       "cnevenbr_edit": edit, "bgcveg_md5": hashlib.md5((dst / "params/cmt_bgcvegetation.txt").read_bytes()).hexdigest(), "sidecars": sorted(p.name for p in (dst / "restart_in").iterdir())}
json.dump(rec, open(dst / "r115_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
