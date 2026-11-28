#!/usr/bin/env python3
"""NMDIAG phase ledger (section 55: read-only N immobilisation vs gross mineralisation diagnostic; Elchin 2026-11-28, widget t266s2151):
0 core-h by construction (no model run); cap 0. core-h = T2 ledger total (src/ledger.py) - 16.7311 (total at the NMDIAG start)."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7311, 0.0
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NMDIAG | {sys.argv[2]} | NMDIAG used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
