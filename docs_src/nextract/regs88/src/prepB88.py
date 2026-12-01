#!/usr/bin/env python3
"""§88 item 2 (Stage B block B1): fresh site N2_T_R88_B_<tag> from N2_T_R86_M_A (F1 mode-1 eq config, params, norg; nothing in place, refuses to overwrite).
Changed on the COPY only: model_settings.bnf_asym = BNF; params/cmt_bgcsoil.txt CMT06 fnloss = as-written (0.01) x FNF; n_don_leach 1 and n_don_sol 0.022 (Calibration expert, section 88); spec.csv + DONLOST, GPP, LAI, ALD rows (output only).
mode 'screen': restart_from a COPY of the section 86 F1 eq restart (continuation, run with TEM_EQ_FROM_RESTART=1 -p 0 -e 60); mode 'fresh': restart_from "" (pr100 + eq2000 from scratch).
usage: prepB88.py TAG BNF FNF screen|fresh"""
import sys, re, json, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; tag, bnf, fnf, mode = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
src = T / "N2_T_R86_M_A"; dst = T / f"N2_T_R88_B_{tag}"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
# fnloss in the CMT06 block of the COPY
pf = dst / "params/cmt_bgcsoil.txt"; L = pf.read_text().split("\n"); cur = None; done = None
for i, l in enumerate(L):
    m = re.match(r"//\s*CMT(\d+)", l)
    if m: cur = int(m.group(1))
    if cur == 6 and "fnloss" in l and done is None:
        old = float(re.match(r"\s*([-+0-9.eE]+)", l).group(1)); new = old * fnf
        L[i] = re.sub(r"^\s*[-+0-9.eE]+", "%.6g" % new, l, count=1); done = (old, new)
assert done and abs(done[0] - 0.01) < 1e-12, done
pf.write_text("\n".join(L))
S = (src / "spec.csv").read_text().splitlines()
S += ["DONLOST,Dissolved organic N leaching,g/m2/time,y,,invalid,invalid,invalid,invalid,double,", "GPP,GPP,g/m2/time,y,m,invalid,p,c,invalid,double,", "LAI,LAI,m2/m2,y,,invalid,,invalid,invalid,double,", "ALD,Soil active layer depth (max depth of 0 degC isotherm),m,y,,invalid,invalid,invalid,invalid,double,"]
(dst / "spec.csv").write_text("\n".join(S) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
ms["bnf_asym"] = bnf; ms["n_don_leach"] = 1; ms["n_don_sol"] = 0.022; ms["bageq_diag"] = 1
io["output_spec_file"] = str(dst / "spec.csv")
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st == "eq" else 0
rec = {"src": "N2_T_R86_M_A", "tag": tag, "mode": mode, "bnf_asym": bnf, "fnloss_factor": fnf, "fnloss_old": done[0], "fnloss_new": done[1], "n_don_leach": 1, "n_don_sol": 0.022, "n_rescale_mode": ms.get("n_rescale_mode"), "bnf_scheme": ms.get("bnf_scheme")}
if mode == "screen":
    rs = src / "output/restart-eq.nc"; (dst / "restart_in").mkdir(); shutil.copy2(rs, dst / "restart_in/restart-eq.nc"); sd = rs.with_name(rs.name + ".nstarve_y0_x0.txt")
    if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
    io["restart_from"] = str(dst / "restart_in/restart-eq.nc"); rec["restart_md5"] = hashlib.md5(rs.read_bytes()).hexdigest()
else: io["restart_from"] = ""
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
json.dump(rec, open(dst / "r88_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
