#!/usr/bin/env python3
"""VEGLEAK2 phase ledger (per-layer soil N diagnostic K3P2 run; Elchin 2026-11-27 12:23 PM ET): core-h = T2 ledger total
(src/ledger.py) - 16.6225 (total at the VEGLEAK2 start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.6225, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE VEGLEAK2 | {sys.argv[2]} | VEGLEAK2 used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
