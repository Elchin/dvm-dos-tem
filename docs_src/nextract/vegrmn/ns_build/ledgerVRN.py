#!/usr/bin/env python3
"""VEGRMN phase ledger (section 50: veg_rm_n_release build, identity, K3P2 pair; Elchin 2026-11-27 5:57 PM ET):
core-h = T2 ledger total (src/ledger.py) - 16.6653 (total at the VEGRMN start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.6653, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE VEGRMN | {sys.argv[2]} | VEGRMN used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
