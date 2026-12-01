#!/usr/bin/env python3
"""Section 85 ledger: core-h = sum WALL/3600 over out/N2_T_R85_<phase>_*.time (1 core each; prep/analysis/compile/test CPU counted).
usage: ledgerR85.py RMODE|EQ|HAND [--append TEXT]; RMODE: N2_T_R85_I_* (cap 0.03: implementation, compile, unit tests, identity-off); EQ: N2_T_R85_E_* (cap 0.12: F1 eq rebuild with lowered bnf_asym); HAND: N2_T_R85_H_* (cap 0 nominal: code reading, trivial listing disclosed)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"RMODE": (["N2_T_R85_I_*.time"], 0.03), "EQ": (["N2_T_R85_E_*.time"], 0.12), "HAND": (["N2_T_R85_H_*.time"], 0.0)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R85-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
