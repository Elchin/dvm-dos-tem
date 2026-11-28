#!/usr/bin/env python3
"""REMAP phase ledger (section 60: K3P2 layer_n_remap_fix 0 vs 1 pair; Elchin order t268s2182, 2026-11-28): core-h = T2 ledger total - 16.7603; hard cap 0.03."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7603, 0.03
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE REMAP | {sys.argv[2]} | REMAP used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
