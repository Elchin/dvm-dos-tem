#!/usr/bin/env python3
"""Phase ledger (section 71): ledgerX.py PREFIX CAP PHASE [--append TEXT]; core-h = sum of WALL over out/N2_T_<PREFIX>_*.time (1 core per run)."""
import subprocess, sys, time, re
from pathlib import Path
pre, cap, ph = sys.argv[1], float(sys.argv[2]), sys.argv[3]; O = Path.home() / "tem-dev/hg_t2/out"
used = sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob(f"N2_T_{pre}_*.time")) / 3600
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 5 and sys.argv[4] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE {ph} | {sys.argv[5]} | {ph} used {used:.4f} / {cap} | total {T:.4f}\n")
print(f"{used:.4f}")
