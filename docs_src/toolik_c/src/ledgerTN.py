#!/usr/bin/env python3
"""TOOLIK_N ledger line (Toolik CMT06 N diagnostics, approved 2026-11-26 3:46 PM ET): core-h = T2 ledger total (src/ledger.py)
- 14.8961 (total at the TOOLIK_N start, after FCONN F-P1..P4); hard cap 0.30."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 14.8961, 0.30
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE TOOLIK_N | {sys.argv[2]} | TOOLIK_N used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
