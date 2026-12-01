#!/usr/bin/env python3
"""Section 82 ledger: core-h = sum WALL/3600 over out/N2_T_R82_*.time (1 core each; compile/prep/analysis CPU counted).
usage: ledgerR82.py X3S|F1S|WIN [--append TEXT]; X3S: N2_T_R82_X_* (cap 0.02); F1S: N2_T_R82_F_* (cap 0.02); WIN: N2_T_R82_W_* (plan item, cap 0: analysis on existing output is booked and reported)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"X3S": (["N2_T_R82_X_*.time"], 0.02), "F1S": (["N2_T_R82_F_*.time"], 0.02), "WIN": (["N2_T_R82_W_*.time"], 0.0)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R82-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
