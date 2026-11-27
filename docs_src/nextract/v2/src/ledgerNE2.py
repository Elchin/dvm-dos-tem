#!/usr/bin/env python3
"""NEXTRACT2 phase ledger (n_uptake_shared_cap v2 actual-uptake rework + 13-arm plan; Elchin 2026-11-26 ~10:46 PM ET): core-h = T2 ledger
total (src/ledger.py) - 15.9889 (total at the NEXTRACT2 start); hard cap 0.25."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 15.9889, 0.25
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NEXTRACT2 | {sys.argv[2]} | NEXTRACT2 used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
