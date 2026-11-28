#!/usr/bin/env python3
"""Generic phase ledger: ledgerPH.py PHASE S0 CAP [--append 'text'] ; core-h = T2 ledger total (src/ledger.py) - S0 (total at the phase start)."""
import subprocess, sys, time
from pathlib import Path
PH, S0, CAP = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 5 and sys.argv[4] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE {PH} | {sys.argv[5]} | {PH} used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
