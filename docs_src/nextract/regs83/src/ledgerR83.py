#!/usr/bin/env python3
"""Section 82 ledger: core-h = sum WALL/3600 over out/N2_T_R83_*.time (1 core each; compile/prep/analysis CPU counted).
usage: ledgerR83.py NBUD|X3SP|WINN [--append TEXT]; NBUD: N2_T_R83_N_* (cap 0, trivial analysis disclosed); X3SP: N2_T_R83_X_* (cap 0.015); WINN: N2_T_R83_W_* (cap 0.05, compile+tests+smoke)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"NBUD": (["N2_T_R83_N_*.time"], 0.0), "X3SP": (["N2_T_R83_X_*.time"], 0.015), "WINN": (["N2_T_R83_W_*.time"], 0.05)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R83-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
