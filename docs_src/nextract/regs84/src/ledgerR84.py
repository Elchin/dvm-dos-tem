#!/usr/bin/env python3
"""Section 84 ledger: core-h = sum WALL/3600 over out/N2_T_R84_*.time (1 core each; prep/analysis CPU counted).
usage: ledgerR84.py V4CTL|BAPC|RESC [--append TEXT]; V4CTL: N2_T_R84_V_* (cap 0.015); BAPC: N2_T_R84_B_* (cap 0.03); RESC: N2_T_R84_R_* (cap 0 nominal, trivial analysis disclosed)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"V4CTL": (["N2_T_R84_V_*.time"], 0.015), "BAPC": (["N2_T_R84_B_*.time"], 0.03), "RESC": (["N2_T_R84_R_*.time"], 0.0)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R84-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
