#!/usr/bin/env python3
"""Section 86 ledger: core-h = sum WALL/3600 over out/N2_T_R86_<phase>_*.time (1 core each; prep/analysis/compile/test CPU counted).
usage: ledgerR86.py LOCK|DUMP|PLAN|RB [--append TEXT]; LOCK: no compute (record only); DUMP: N2_T_R86_D_* (cap 0.006: decisive hand-over experiment incl. compile); PLAN: N2_T_R86_P_* (cap 0 nominal); RB: N2_T_R86_M_* (cap 0.08: scored n_rescale_mode 1 F1 eq rebuild)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"LOCK": (["N2_T_R86_L_*.time"], 0.0), "DUMP": (["N2_T_R86_D_*.time"], 0.006), "PLAN": (["N2_T_R86_P_*.time"], 0.0), "RB": (["N2_T_R86_M_*.time"], 0.08)}
ph = sys.argv[1]; g, cap = PH[ph]
def tot(pats): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for pat in pats for p in O.glob(pat)) / 3600
used = tot(g)
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R86-{ph} | {sys.argv[3]} | used {used:.4f} / {cap}\n")
print(f"{used:.4f}")
