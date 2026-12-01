#!/usr/bin/env python3
"""§85 item 2 EQ: fresh site N2_T_R85_E_<A|B> for the F1 A eq rebuild with a lowered free-living BNF term (config key bnf_asym, a COPY; parameters/ untouched, nothing in place, refuses to overwrite).
Everything is copied from N2_T_R81_S_FA (= N2_T_R78_FA config; identical params/norg; only IO differs): params, norg, spec (the lean 14-variable F1 spec).
A: from scratch (restart_from empty, run -p 100 -e 500). B: restart_from = a COPY of A's restart-eq.nc (+nstarve sidecar), run with TEM_EQ_FROM_RESTART=1 -e 500.
Changed keys: model_settings.bnf_asym 0.6 -> NEW (default 0.15; bnf_scheme 3, bnf_const 0, deposition unchanged), bageq_diag 1 (output-only per-layer net N CSV, not a model change), IO paths/restart_from/output_nc_* (eq only). usage: prepE85.py A|B [--asym 0.15]"""
import sys, re, json, shutil, argparse, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"
ap = argparse.ArgumentParser(); ap.add_argument("seg"); ap.add_argument("--asym", type=float, default=0.15); a = ap.parse_args()
src = T / "N2_T_R81_S_FA"; dst = T / f"N2_T_R85_E_{a.seg}"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
old = ms.get("bnf_asym"); ms["bnf_asym"] = a.asym; ms["bageq_diag"] = 1
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st == "eq" else 0
rec = {"src": "N2_T_R81_S_FA", "seg": a.seg, "bnf_asym_old": old, "bnf_asym_new": a.asym, "bnf_scheme": ms.get("bnf_scheme"), "bnf_const": ms.get("bnf_const"), "bnf_avln_cap": ms.get("bnf_avln_cap", "<absent>")}
if a.seg == "B":
    prev = T / "N2_T_R85_E_A"; rs = prev / "output/restart-eq.nc"
    if not rs.exists(): sys.exit(f"no restart {rs}")
    (dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
    if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
    io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); rec["restart_md5"] = hashlib.md5(rs.read_bytes()).hexdigest()
else: io["restart_from"] = ""
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
json.dump(rec, open(dst / "r85_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
