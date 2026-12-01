#!/usr/bin/env python3
"""Section 89 ledger: core-h = sum WALL/3600 over out/N2_T_R89_<phase>_*.time. usage: ledgerR89.py DIAG|DENI|CTRL [--append TEXT]; DIAG: N2_T_R89_D_* (analysis CPU of existing output, cap 0 nominal); DENI: N2_T_R89_N_* (0, literature only); CTRL: N2_T_R89_C_* (cap 0.14 incl. analysis)"""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"DIAG": (["N2_T_R89_D_*.time"], 0.0), "DENI": (["N2_T_R89_N_*.time"], 0.0), "CTRL": (["N2_T_R89_C_*.time"], 0.14)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R89-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
