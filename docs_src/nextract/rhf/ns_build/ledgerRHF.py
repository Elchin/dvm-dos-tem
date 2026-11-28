#!/usr/bin/env python3
"""RHF phase ledger (section 54: rh_frozen_mode K3P2 pair on the section 53 B config; Elchin 2026-11-27 10:26 PM ET):
core-h = T2 ledger total (src/ledger.py) - 16.7150 (total at the RHF start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7150, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE RHF | {sys.argv[2]} | RHF used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
