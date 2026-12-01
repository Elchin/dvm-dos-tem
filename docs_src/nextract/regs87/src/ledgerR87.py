#!/usr/bin/env python3
"""Section 87 ledger: core-h = sum WALL/3600 over out/N2_T_R87_<phase>_*.time (1 core each; prep/analysis/compile/test CPU counted).
usage: ledgerR87.py A0|WARN|X|PLAN [--append TEXT]; A0: N2_T_R87_A_* (cap 0.04: DON calibration incl. probes, prep, analysis); WARN: N2_T_R87_W_* (cap 0.01: build, unit test, identity runs); X: N2_T_R87_X_* (extra mode-1 score breakdown, read-only analysis, nominal 0); PLAN: nominal 0."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"A0": (["N2_T_R87_A_*.time"], 0.04), "WARN": (["N2_T_R87_W_*.time"], 0.01), "X": (["N2_T_R87_X_*.time"], 0.0), "PLAN": (["N2_T_R87_P_*.time"], 0.0)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R87-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
