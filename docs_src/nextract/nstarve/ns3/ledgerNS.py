#!/usr/bin/env python3
"""NSTARVE phase ledger (mode 3 bounded debit + N debt; Elchin 2026-11-27 ~7:47 AM ET): core-h = T2 ledger
total (src/ledger.py) - 16.3114 (total at the NSTARVE start); hard cap 0.12."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.3114, 0.12
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NSTARVE | {sys.argv[2]} | NSTARVE used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
