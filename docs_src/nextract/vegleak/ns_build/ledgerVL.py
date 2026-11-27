#!/usr/bin/env python3
"""VEGLEAK phase ledger (veg give-up uptake leak fix; Elchin 2026-11-27 11:33 AM ET): core-h = T2 ledger total
(src/ledger.py) - 16.5819 (total at the VEGLEAK start); hard cap 0.05."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.5819, 0.05
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE VEGLEAK | {sys.argv[2]} | VEGLEAK used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
