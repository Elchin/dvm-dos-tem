#!/usr/bin/env python3
"""NLOSS ledger line (N-loss structural fix + production check, Elchin 2026-11-26 4:26 PM ET):
core-h = T2 ledger total (src/ledger.py) - 15.0989 (total at NLOSS start, after TOOLIK_N); hard cap 0.30."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 15.0989, 0.30
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NLOSS | {sys.argv[2]} | NLOSS used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
