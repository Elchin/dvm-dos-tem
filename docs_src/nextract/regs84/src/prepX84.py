#!/usr/bin/env python3
"""§84 item 1: fresh site N2_T_R84_V_SP = copy of the §83 site N2_T_R83_X_SP (X3 stage-1 config, params copy, spec, X3 end-of-eq restart copy; paths rewritten); nothing run or overwritten. usage: prepX84.py"""
import sys, shutil, hashlib
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2/sites2"; src = T / "N2_T_R83_X_SP"; dst = T / "N2_T_R84_V_SP"
if dst.exists(): sys.exit(f"exists {dst}")
dst.mkdir()
for n in ("params", "restart_in"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv"); (dst / "output").mkdir()
(dst / "config.js").write_text((src / "config.js").read_text().replace(str(src), str(dst)))
X = Path.home() / "cal-cmt06/j4/runs/R0_X3_fl03/run/stage1/restart-eq.nc"
a, b = hashlib.md5((dst / "restart_in/restart-eq.nc").read_bytes()).hexdigest(), hashlib.md5(X.read_bytes()).hexdigest()
print("restart md5 copy", a, "X3", b, "SAME" if a == b else "DIFFERENT")
