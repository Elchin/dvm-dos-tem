#!/usr/bin/env python3
"""§86 item 3: fresh site N2_T_R86_M_A = scored n_rescale_mode 1 F1 eq rebuild from scratch. Copied from N2_T_R81_S_FA (params, norg, lean 14-variable spec, config); parameters/ untouched; refuses to overwrite.
Changed keys: model_settings.n_rescale_mode 1 (new, default 0), bageq_diag 1 (output only), IO paths, output_nc_eq 1 (others 0), restart_from "". bnf_asym stays AS WRITTEN (0.6), bnf_scheme 3, bnf_const 0, bnf_avln_cap absent, deposition unchanged. usage: prepM86.py [--asym X] (X only for a sensitivity arm; default as written)"""
import sys, re, json, shutil, argparse
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; ap = argparse.ArgumentParser(); ap.add_argument("--asym", type=float, default=None); ap.add_argument("--name", default="N2_T_R86_M_A"); a = ap.parse_args()
src = T / "N2_T_R81_S_FA"; dst = T / a.name
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)))); ms = cfg["model_settings"]; io = cfg["IO"]
old = ms.get("bnf_asym")
if a.asym is not None: ms["bnf_asym"] = a.asym
ms["n_rescale_mode"] = 1; ms["bageq_diag"] = 1
for st in ("eq", "sp", "tr", "sc"): io[f"output_nc_{st}"] = 1 if st == "eq" else 0
io["restart_from"] = ""
(dst / "output").mkdir(exist_ok=True); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = {"src": "N2_T_R81_S_FA", "bnf_asym_as_written": old, "bnf_asym_used": ms["bnf_asym"], "bnf_scheme": ms.get("bnf_scheme"), "bnf_const": ms.get("bnf_const"), "bnf_avln_cap": ms.get("bnf_avln_cap", "<absent>"), "n_rescale_mode": 1, "n_extract_limiter": ms.get("n_extract_limiter"), "n_org_uptake": ms.get("n_org_uptake")}
json.dump(rec, open(dst / "r86_record.json", "w"), indent=1); print(dst.name, json.dumps(rec))
