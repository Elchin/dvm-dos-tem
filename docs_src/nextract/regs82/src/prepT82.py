#!/usr/bin/env python3
"""§82 fresh site N2_T_R82_<pfx><name> from an existing arm (all copies, nothing in place, refuses to overwrite). usage: prepT81.py NAME --src SITE --restart eq|sp [--prefix T|S] [--spec lean|same] [--set k=v ...] [--nc eq,sp,tr]
params, norg, config.js copied (paths rewritten); output/restart-<eq|sp>.nc (+ nstarve sidecar) copied to restart_in/; output_nc_<stage> set from --nc (default tr only); lean spec = NETNMIN NIMMOB RHSOM TLAYER LAYERDZ LAYERTYPE ALD NPP ORGN AVLN MINEC (+ yearly C pools for the SPC runs via --spec same)."""
import sys, re, json, shutil, argparse, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("--src", required=True); ap.add_argument("--restart", required=True); ap.add_argument("--prefix", default="T"); ap.add_argument("--spec", default="lean"); ap.add_argument("--set", action="append", default=[]); ap.add_argument("--nc", default="tr"); a = ap.parse_args()
src = T / a.src; dst = T / f"N2_T_R82_{a.prefix}_{a.name}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / f"output/restart-{a.restart}.nc"
if not rs.exists(): sys.exit(f"no restart {rs}")
dst.mkdir()
for n in ("params", "norg"):
    if (src / n).exists(): shutil.copytree(src / n, dst / n)
if a.spec == "lean":
    keep = {"NETNMIN", "NIMMOB", "RHSOM", "TLAYER", "LAYERDZ", "LAYERTYPE", "ALD", "NPP", "ORGN", "AVLN", "MINEC"}; L = (src / "spec.csv").read_text().splitlines()
    (dst / "spec.csv").write_text("\n".join([L[0]] + [l for l in L[1:] if l.split(",")[0] in keep]) + "\n")
else: shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]
for kv in a.set:
    k, v = kv.split("=", 1); ms[k] = json.loads(v)
(dst / "restart_in").mkdir(); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
shutil.copy2(rs, dst / f"restart_in/restart-{a.restart}.nc")
if sd.exists(): shutil.copy2(sd, dst / f"restart_in/restart-{a.restart}.nc.nstarve_y0_x0.txt")
io = cfg["IO"]; io["restart_from"] = str(dst / f"restart_in/restart-{a.restart}.nc"); on = a.nc.split(",")
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st in on else 0
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": a.src, "restart": a.restart, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest(), "set": a.set, "nc": a.nc, "ms": {k: ms.get(k, "<absent>") for k in ("bageq_diag", "nimmob_thawshare", "thawfrac_decomp", "thermal_solver", "n_safetynet_conserve", "rh_frozen_mode")}}
json.dump(rec, open(dst / "r82_record.json", "w"), indent=1); print(dst.name, json.dumps(rec["ms"]), rec["restart_md5"])
