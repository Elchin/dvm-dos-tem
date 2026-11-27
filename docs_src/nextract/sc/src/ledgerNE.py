#!/usr/bin/env python3
"""NEXTRACT phase ledger (n_uptake_shared_cap build + test plan; Elchin 2026-11-26 ~8:00 PM ET): core-h = T2 ledger
total (src/ledger.py) - 15.7836 (total at the NEXTRACT start); hard cap 0.27."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 15.7836, 0.27
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE NEXTRACT | {sys.argv[2]} | NEXTRACT used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
