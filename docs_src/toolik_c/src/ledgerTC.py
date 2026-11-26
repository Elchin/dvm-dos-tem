#!/usr/bin/env python3
"""TOOLIK_C ledger line (Toolik carbon recalibration, /workspace/hg/toolik_c/TOOLIK_C_design.md): core-h = T2 ledger total
(src/ledger.py, every run under ~/tem-dev/hg_t2/out) - 13.8480 (total at the TOOLIK_C start, after FCONN F-P0); hard cap 1.5
(approved 2026-11-26 14:36 ET)."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 13.8480, 1.5
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE TOOLIK_C | {sys.argv[2]} | TOOLIK_C used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
