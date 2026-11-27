#!/usr/bin/env python3
"""CNNEUT phase ledger (section 52: n_cut_cn_neutral build, identity, K3P2 pair; Elchin 2026-11-27 6:41 PM ET):
core-h = T2 ledger total (src/ledger.py) - 16.6847 (total at the CNNEUT start); hard cap 0.02."""
import subprocess, sys, time
from pathlib import Path
S0, CAP = 16.6847, 0.02
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{ts} | PHASE CNNEUT | {sys.argv[2]} | CNNEUT used {T - S0:.4f} / {CAP} | total {T:.4f}\n")
print(f"{T - S0:.4f}")
