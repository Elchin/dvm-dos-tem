#!/usr/bin/env python3
"""DIAGP0 phase ledger (section 69; Elchin order 2026-12-01 05:57 ET, widget answer): core-h = sum of WALL over out/N2_T_DIAG_*.time; hard cap 0.08."""
import subprocess, sys, time, re
from pathlib import Path
CAP = 0.08; O = Path.home() / "tem-dev/hg_t2/out"
used = sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob("N2_T_DIAG_*.time")) / 3600
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE DIAGP0 | {sys.argv[2]} | DIAGP0 used {used:.4f} / {CAP} | total {T:.4f}\n")
print(f"{used:.4f}")
