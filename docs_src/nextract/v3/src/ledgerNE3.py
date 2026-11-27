#!/usr/bin/env python3
"""NEXTRACT3 phase ledger (HPC/TVC confirmation of shared cap v2 + floor fix 46bf3441; Elchin 2026-11-27 ~7:23 AM ET): core-h = T2 ledger
total (src/ledger.py) - 15.9889 (total at the NEXTRACT3 start); hard cap 0.15."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.2378, 0.15
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NEXTRACT3 | {sys.argv[2]} | NEXTRACT3 used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
