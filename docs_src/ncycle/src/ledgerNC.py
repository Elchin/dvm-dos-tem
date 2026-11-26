#!/usr/bin/env python3
"""NCYCLE ledger line (faster internal N cycling at Toolik, /workspace/hg/nloss/NCYCLE_design.md; Elchin 2026-11-26 6:10 PM ET):
core-h = T2 ledger total (src/ledger.py) - 15.3797 (total at the NCYCLE start, after NLOSS); hard cap 0.45."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 15.3797, 0.45
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NCYCLE | {sys.argv[2]} | NCYCLE used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
