#!/usr/bin/env python3
"""Section 80 ledger: core-h = sum WALL/3600 over out/N2_T_R80_*.time (WALL in s, 1 core each; compile/unit tests = CPU user+sys; analysis CPU counted).
usage: ledgerR80.py BAG|BNF [--append TEXT]; BAG: files N2_T_R80_c_* (compile+unit tests), N2_T_R80_B_* (runs), N2_T_R80_x_* (analysis); cap 0.15.
BNF: files N2_T_R80_N_* (runs and analysis); cap 0.02."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"BAG": (["N2_T_R80_c_*.time", "N2_T_R80_B_*.time", "N2_T_R80_x_*.time"], 0.15), "BNF": (["N2_T_R80_N_*.time"], 0.02)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    parts = {k: tot([k]) for k in g}
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R80-{ph} | {sys.argv[3]} | used {used:.4f} / {cap} ({', '.join(f'{k.split('_', 3)[-1] if False else k} {v:.4f}' for k, v in parts.items())})\n")
print(f"{used:.4f}")
