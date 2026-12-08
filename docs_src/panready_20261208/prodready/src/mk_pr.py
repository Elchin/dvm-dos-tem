#!/usr/bin/env python3
"""Stage the production-readiness checks (fresh pr10 + eq, new dirs runs/PR/): repo parameters with binHD (this commit),
bit-identity partners, and the Hg-on hg_t2-default smoke runs. Prints jobs."""
import sys, json
from pathlib import Path
sys.argv = [sys.argv[0], "item1"]
exec((Path.home() / "tem-dev/panarctic_ready/mk_sites.py").read_text().split("what = sys.argv[1]")[0])
W = P / "wt"; REPO = W / "parameters"; HD = P / "bins/binHD"; PR1 = P / "bins/binPR1"
J = []
# A: repo parameters, Hg-off default, the CMTs touched by the parameter change + unchanged controls (Toolik / bog templates)
for nm, cfg, c in (("T06", TLK, 6), ("T55", TLK, 55), ("T31", TLK, 31), ("W31", BOG, 31), ("W61", BOG, 61), ("T75", TLK, 75), ("T92", TLK, 92), ("T93", TLK, 93),
                   ("W75", BOG, 75), ("W92", BOG, 92), ("W93", BOG, 93), ("T05", TLK, 5), ("T13", TLK, 13), ("T50", TLK, 50)):
    d = site(f"PR/{nm}_repo", cfg, REPO); J.append(f"PR_{nm}_repo {HD} {d} -p 10 -e 65" + ("" if (nm == "T06") else f" --force-cmt {c}"))
# B: Hg on (tracer 1 + Toolik GEOS-Chem deposition components), Toolik CMT06, repo parameters, pr10 + eq30
DEP = str(W / "config/hg_deposition_tlk_geoschem.csv")
for nm, b, extra in (("HG_absent_HD", HD, {}), ("HG_t2eq1_HD", HD, {"hg_t2": 1}), ("HG_t2eq0_HD", HD, {"hg_t2": 0}),
                     ("HG_t2eq0_PR1", PR1, {"hg_t2": 0}), ("HG_absent_PR1", PR1, {})):
    d = site(f"PR/{nm}", TLK, REPO); c = json.loads((d / "config.js").read_text())
    c["model_settings"].update({"hg_tracer": 1, "hg_dep_file": DEP, **extra}); (d / "config.js").write_text(json.dumps(c, indent=2) + "\n")
    J.append(f"PR_{nm} {b} {d} -p 10 -e 30")
print("\n".join(J))
