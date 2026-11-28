#!/usr/bin/env python3
"""TFD phase ledger (section 53: thawfrac_decomp K3P2 pair on the section 52 B config; Elchin 2026-11-27 10:11 PM ET):
core-h = T2 ledger total (src/ledger.py) - 16.7011 (total at the TFD start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.7011, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE TFD | {sys.argv[2]} | TFD used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
