#!/usr/bin/env python3
"""MICB phase ledger (section 58: single-lever micbnup x0.8 / x0.65 K3P2 runs on the section 53 B config; Elchin/Calibration-expert order 2026-11-28, t268u):
core-h = T2 ledger total (src/ledger.py) - 16.7311 (total at the MICB start); hard cap 0.03."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7311, 0.03
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE MICB | {sys.argv[2]} | MICB used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
