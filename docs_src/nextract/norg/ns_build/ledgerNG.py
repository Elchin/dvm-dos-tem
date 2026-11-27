#!/usr/bin/env python3
"""NORG phase ledger (n_org_uptake build + T0-T5; Elchin 2026-11-27 9:02 AM ET): core-h = T2 ledger total
(src/ledger.py) - 16.3908 (total at the NORG start); hard cap 0.20."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.3908, 0.20
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NORG | {sys.argv[2]} | NORG used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
