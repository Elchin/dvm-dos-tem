#!/usr/bin/env python3
"""§88 item 3 (A0 rerun + no-DON control; sol 0 = control): fresh site N2_T_R88_A_<tag> = continuation of the F1 eq (mode 1, BNF 0.6 as written) from a COPY of the §86 restart N2_T_R86_M_A/output/restart-eq.nc, with n_don_leach 1 and n_don_sol = SOL (a copy of the config; nothing in place, refuses to overwrite).
Everything else as written: params, norg copied; spec.csv copied + a DONLOST yearly row (output only). usage: prepA88.py TAG SOL"""
import sys, re, json, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; tag, sol = sys.argv[1], float(sys.argv[2])
src = T / "N2_T_R86_M_A"; dst = T / f"N2_T_R88_A_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
rs = src / "output/restart-eq.nc"; dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
L = (src / "spec.csv").read_text().splitlines()
(dst / "spec.csv").write_text("\n".join(L + ["DONLOST,Dissolved organic N leaching,g/m2/time,y,,invalid,invalid,invalid,invalid,double,"]) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
old = (ms.get("n_don_leach", "<absent>"), ms.get("n_don_sol", "<absent>")); 
if sol > 0: ms["n_don_leach"] = 1; ms["n_don_sol"] = sol   # sol 0 = no-DON control: n_don_leach / n_don_sol left as written
(dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); io["output_spec_file"] = str(dst / "spec.csv")
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st == "eq" else 0
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": "N2_T_R86_M_A", "tag": tag, "n_don_leach_old": old[0], "n_don_sol_old": old[1], "n_don_sol": sol, "restart_md5": hashlib.md5(rs.read_bytes()).hexdigest(), "n_rescale_mode": ms.get("n_rescale_mode"), "bnf_asym": ms.get("bnf_asym"), "bnf_scheme": ms.get("bnf_scheme")}
json.dump(rec, open(dst / "r87_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
