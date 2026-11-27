#!/usr/bin/env python3
"""NEXTRACT ledger (inside the NCYCLE phase; remaining NCYCLE budget 0.154 core-h, hard cap NCYCLE 0.45):
core-h = T2 ledger total (src/ledger.py) - 15.3797 (NCYCLE start); NEXTRACT share = that - 0.2956 (N1)."""
import subprocess, sys, time
from pathlib import Path
S0, CAP, N1 = 15.3797, 0.45, 0.2956
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NCYCLE (NEXTRACT) | {sys.argv[2]} | NEXTRACT used {T - S0 - N1:.4f} / 0.154 | NCYCLE used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
