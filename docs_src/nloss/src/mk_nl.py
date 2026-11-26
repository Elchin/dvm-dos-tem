#!/usr/bin/env python3
"""mk_nl.py NAME SRC_DIR [--restart FILE] [--spec FILE] [--addspec VAR] [key=value ...]
New run dir sites2/NAME from sites2/SRC_DIR (config.js, spec.csv, params copied). Restart: a FRESH COPY of FILE (default
sites2/TC_b4f1_A/output/restart-eq.nc) into NAME/restart_in/ (restart files are never reused in place).
--spec FILE: take spec.csv from FILE instead; --addspec VAR: append a yearly row for VAR (e.g. DONLOST) if missing.
key=value edits model_settings (JSON value); key=- removes the key; fnloss=X rewrites CMT06 fnloss in the params copy."""
import json, shutil, sys
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
a = sys.argv[1:]; name, src = a[0], S2 / a[1]; a = a[2:]
rst = S2 / "TC_b4f1_A/output/restart-eq.nc"; spec = src / "spec.csv"; adds = []; kvs = []
while a:
    x = a.pop(0)
    if x == "--restart": rst = Path(a.pop(0))
    elif x == "--spec": spec = Path(a.pop(0))
    elif x == "--addspec": adds.append(a.pop(0))
    else: kvs.append(x)
d = S2 / name
if d.exists(): sys.exit(f"exists: {d}")
(d / "output").mkdir(parents=True); (d / "restart_in").mkdir()
shutil.copytree(src / "params", d / "params"); shutil.copy2(spec, d / "spec.csv")
for v in adds:
    s = (d / "spec.csv").read_text()
    if not any(l.split(",")[0] == v for l in s.splitlines()):
        (d / "spec.csv").write_text(s.rstrip("\n") + f"\n{v},Dissolved organic N leaching (NLOSS),g/m2/time,y,,invalid,invalid,invalid,invalid,double,\n")
shutil.copy2(rst, d / "restart_in" / rst.name)
c = json.load(open(src / "config.js"))
io = c["IO"]
io["parameter_dir"] = f"{d}/params/"; io["output_dir"] = f"{d}/output/"
io["restart_from"] = f"{d}/restart_in/{rst.name}"; io["output_spec_file"] = f"{d}/spec.csv"
ms = c["model_settings"]
for kv in kvs:
    k, v = kv.split("=", 1)
    if k == "fnloss":
        p = d / "params/cmt_bgcsoil.txt"; L = p.read_text().split("\n"); cmt = None
        for i, l in enumerate(L):
            if l.startswith("// CMT"): cmt = l[3:8]
            if cmt == "CMT06" and "//" in l and "fnloss" in l[l.index("//"):]:
                L[i] = f"{float(v):<8}" + l[l.index("//"):]
        p.write_text("\n".join(L)); continue
    if v == "-": ms.pop(k, None)
    else: ms[k] = json.loads(v)
json.dump(c, open(d / "config.js", "w"), indent=2)
print("made", d, "restart", rst)
