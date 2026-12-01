#!/usr/bin/env python3
"""ROOTTF phase ledger (section 74): core-h = sum of WALL over out/N2_T_RTF_*.time (model runs only; compile/unit tests not counted); cap 0.30."""
import subprocess, sys, time, re
from pathlib import Path
CAP = 0.30; O = Path.home() / "tem-dev/hg_t2/out"
used = sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob("N2_T_RTF_*.time")) / 3600
T = float(subprocess.check_output(["python3", str(Path.home() / "tem-dev/hg_t2/src/ledger.py")]).decode())
if len(sys.argv) > 2 and sys.argv[1] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE ROOTTF | {sys.argv[2]} | ROOTTF used {used:.4f} / {CAP} | total {T:.4f}\n")
print(f"{used:.4f}")
