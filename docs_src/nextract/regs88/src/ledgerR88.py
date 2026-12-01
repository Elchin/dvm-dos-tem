#!/usr/bin/env python3
"""Section 88 ledger: core-h = sum WALL/3600 over out/N2_T_R88_<phase>_*.time (1 core each; prep/analysis/compile CPU counted).
usage: ledgerR88.py PRE|B1|A0 [--append TEXT]; PRE: N2_T_R88_P_* (nominal 0); B1: N2_T_R88_B_* (cap 0.6: screen + controls + confirms + analysis); A0: N2_T_R88_A_* (cap 0.055)"""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"PRE": (["N2_T_R88_P_*.time"], 0.0), "B1": (["N2_T_R88_B_*.time"], 0.6), "A0": (["N2_T_R88_A_*.time"], 0.055)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R88-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
