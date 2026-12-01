#!/usr/bin/env python3
"""§82 item 2 (X3EQSP): fresh sites N2_T_R82_X_PE (pr100 + eq K from scratch) and N2_T_R82_X_SP (sp200 from a COPY of X3's end-of-eq restart). X3 stage-1 config (config_record.js original_config), params copy, inputs = my §81 copy of toolik06. X3's tree is only read.
Output spec: X3's own spec n0_instr_spec.csv restricted to small yearly N/C variables (spec affects output only). usage: prepX3S.py"""
import sys, re, json, shutil, hashlib
from pathlib import Path
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03"; T = Path.home() / "tem-dev/hg_t2/sites2"; INP = T / "N2_T_R81_X3/inputs"
rec = json.loads(re.sub(r"(?m)^\s*//.*$", "", (X / "run/stage1/config_record.js").read_text())); fa = json.loads(re.sub(r"(?m)^\s*//.*$", "", (T / "N2_T_R78_FA/config.js").read_text()))
keep = {"AVLN", "ORGN", "NETNMIN", "GPP", "NPP", "NINPUT", "NLOST", "VEGNTOT", "DEADN"}; L = (Path.home() / "cal-cmt06/j4/spec/n0_instr_spec.csv").read_text().splitlines()
spec = "\n".join([L[0]] + [l for l in L[1:] if l.split(",")[0] in keep]) + "\n"
for nm, rs, eq in (("PE", None, 1), ("SP", X / "run/stage1/restart-eq.nc", 0)):
    dst = T / f"N2_T_R82_X_{nm}"
    if dst.exists(): sys.exit(f"exists {dst}")
    dst.mkdir(); shutil.copytree(X / "params", dst / "params"); (dst / "spec.csv").write_text(spec)
    cfg = json.loads(json.dumps(rec["original_config"])); io = cfg["IO"]
    for k, v in list(io.items()):
        if isinstance(v, str) and "/cal-cmt06/j4/inputs/toolik06/" in v: io[k] = str(INP / Path(v).name)
        if k.startswith("fire_f"): io[k] = fa["IO"][k]
    io["parameter_dir"] = str(dst / "params") + "/"; io["output_dir"] = str(dst / "output") + "/"; io["output_spec_file"] = str(dst / "spec.csv")
    io["restart_from"] = ""
    if rs is not None:
        (dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); io["restart_from"] = str(dst / "restart_in/restart-eq.nc")
    io["output_nc_eq"] = eq; io["output_nc_sp"] = 0; io["output_nc_tr"] = 0; io["output_nc_sc"] = 0
    (dst / "output").mkdir(); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
    r = dict(x3_run=str(X), restart_src=str(rs), restart_md5=(hashlib.md5(rs.read_bytes()).hexdigest() if rs else None), params_md5={p.name: hashlib.md5(p.read_bytes()).hexdigest()[:8] for p in sorted((dst / "params").iterdir())}, ms_keys=len(cfg["model_settings"]))
    json.dump(r, open(dst / "r82_record.json", "w"), indent=1); print(dst.name, r["restart_md5"], r["ms_keys"], len(spec.splitlines()) - 1, "spec vars")
