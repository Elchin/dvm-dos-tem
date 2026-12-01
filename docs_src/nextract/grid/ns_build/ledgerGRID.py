#!/usr/bin/env python3
"""GRID phase ledger (section 65: revised core grid, 8 pr100+eq1000 builds N2_T_GRID_B1..B8 + 8 sp200 scoring runs, Elchin order 2026-11-30 21:52 ET, widget answer): core-h = T2 ledger total - 16.8758; hard cap 0.55."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.8758, 0.55
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE GRID | {sys.argv[2]} | GRID used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
