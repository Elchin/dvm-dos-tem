#!/usr/bin/env python3
"""REGS1 phase ledger (section 78): core-h = sum of WALL over out/N2_T_R78_*.time (model runs; WALL = seconds, 1 core each)
+ compile / link / unit CPU seconds (files out/N2_T_R78_c_*.time, CPU seconds in the WALL field); cap 0.05 core-h incl. compile."""
import subprocess, sys, time, re
from pathlib import Path
CAP = 0.60; O = Path.home() / "tem-dev/hg_t2/out"
def tot(g): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob(g)) / 3600
runs = tot("N2_T_R78_[!c]*.time"); comp = tot("N2_T_R78_c_*.time"); used = runs + comp
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE REGS1 | {sys.argv[2]} | REGS1 used {used:.4f} / {CAP} (runs {runs:.4f}, compile+link+unit CPU {comp:.4f}) | total {T:.4f}\n")
print(f"{used:.4f}")
