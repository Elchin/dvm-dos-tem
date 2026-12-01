#!/usr/bin/env python3
"""M1RND phase ledger (section 75): core-h = sum of WALL over out/N2_T_M1RND_*.time (model runs; WALL = seconds, 1 core each) + the compile / link / unit-test CPU seconds
(user+sys, files out/N2_T_M1RND_c_*.time, which hold CPU seconds in the WALL field) counted this time at Elchin's request; cap 0.05 core-h."""
import subprocess, sys, time, re
from pathlib import Path
CAP = 0.05; O = Path.home() / "tem-dev/hg_t2/out"
def tot(g): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob(g)) / 3600
runs = tot("N2_T_M1RND_[!c]*.time"); comp = tot("N2_T_M1RND_c_*.time"); used = runs + comp
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE M1RND | {sys.argv[2]} | M1RND used {used:.4f} / {CAP} (runs {runs:.4f}, compile+link+unit CPU {comp:.4f}) | total {T:.4f}\n")
print(f"{used:.4f}")
