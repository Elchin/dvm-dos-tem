#!/usr/bin/env python3
"""CNEVENA phase ledger (section 48: K3P2 pair, CMT06 cnevena current vs 0 on a parameter copy; Elchin 2026-11-27
4:04 PM ET): core-h = T2 ledger total (src/ledger.py) - 16.6508 (total at the CNEVENA start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.6508, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE CNEVENA | {sys.argv[2]} | CNEVENA used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
