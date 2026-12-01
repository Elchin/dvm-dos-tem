#!/usr/bin/env python3
"""REBUILD phase ledger (section 62: equilibrium rebuild pr100+eq1000, layer_n_remap_fix 1 (F1) and legacy control (F0), then 2 x sp200 scoring; Elchin order 2026-11-30 21:02, widget answer): core-h = T2 ledger total - 16.7780; hard cap 0.20."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7780, 0.20
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE REBUILD | {sys.argv[2]} | REBUILD used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
