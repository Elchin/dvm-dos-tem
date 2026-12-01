#!/usr/bin/env python3
"""Section 81 ledger: core-h = sum WALL/3600 over out/N2_T_R81_*.time (1 core each; compile/analysis CPU counted).
usage: ledgerR81.py X3|TRB|SPC [--append TEXT]; X3: N2_T_R81_X_* (cap 0.01); TRB: N2_T_R81_T_* (runs and ALL §81 analysis incl. the steering analyses, cap 0.10); SPC: N2_T_R81_S_* (cap 0.12)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"X3": (["N2_T_R81_X_*.time"], 0.01), "TRB": (["N2_T_R81_T_*.time"], 0.10), "SPC": (["N2_T_R81_S_*.time"], 0.12)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R81-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
