#!/usr/bin/env python3
"""§81 item 1 (X3ALD): fresh site N2_T_R81_X3 = COPIES of X3 fl0.03's params, inputs and end-of-sp restart (nothing is run in X3's dir; X3's tree is only read). X3's stage2a model_settings/stage_settings are used unchanged
(the union build's other keys take their defaults); only the paths, the output spec (lean, copy of an existing site spec) and output_nc flags change. usage: prepX3.py"""
import sys, re, json, shutil, hashlib
from pathlib import Path
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03"; T = Path.home() / "tem-dev/hg_t2/sites2"; dst = T / "N2_T_R81_X3"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir(); shutil.copytree(X / "params", dst / "params"); shutil.copytree(Path.home() / "cal-cmt06/j4/inputs/toolik06", dst / "inputs")
(dst / "restart_in").mkdir(); rs = X / "run/stage1/restart-sp.nc"; shutil.copy2(rs, dst / "restart_in/restart-sp.nc")
shutil.copy2(T / "N2_T_R78_FA/spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (X / "run/stage2a_hist/config.js").read_text())); fa = json.loads(re.sub(r"(?m)^\s*//.*$", "", (T / "N2_T_R78_FA/config.js").read_text()))
io = cfg["IO"]
for k, v in list(io.items()):
    if isinstance(v, str) and "/cal-cmt06/j4/inputs/toolik06/" in v: io[k] = str(dst / "inputs" / Path(v).name)
    if k.startswith("fire_f"): io[k] = fa["IO"][k]
io["parameter_dir"] = str(dst / "params") + "/"; io["output_dir"] = str(dst / "output") + "/"; io["restart_from"] = str(dst / "restart_in/restart-sp.nc"); io["output_spec_file"] = str(dst / "spec.csv")
io["output_nc_eq"] = 0; io["output_nc_sp"] = 0; io["output_nc_tr"] = 1; io["output_nc_sc"] = 0
(dst / "output").mkdir(); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = dict(x3_run=str(X), restart_src=str(rs), restart_md5=hashlib.md5(rs.read_bytes()).hexdigest(), params_md5={p.name: hashlib.md5(p.read_bytes()).hexdigest()[:8] for p in sorted((dst / "params").iterdir())}, ms_keys=len(cfg["model_settings"]))
json.dump(rec, open(dst / "r81_record.json", "w"), indent=1); print(dst.name, rec["restart_md5"], rec["ms_keys"])
