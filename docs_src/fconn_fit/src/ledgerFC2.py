#!/usr/bin/env python3
"""FCONN ledger for F-P1..F-P4 (approved 2026-11-26 3:21 PM ET). The original ledgerFC.py measures T - 13.6339 and would now also
count the TOOLIK_C runs (0.7659), so this copy uses FCONN used = 0.2141 (F-P0, LEDGER.txt) + (T - 14.6139) (total at the F-P1 start,
after TOOLIK_C); hard cap 0.60 for the whole FCONN phase (remaining 0.3859)."""
import subprocess, sys, time
from pathlib import Path
U0, S0, CAP = 0.2141, 14.6139, 0.60
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE FCONN | {sys.argv[2]} | FCONN used {U0 + T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{U0 + T - S0:.4f}")
