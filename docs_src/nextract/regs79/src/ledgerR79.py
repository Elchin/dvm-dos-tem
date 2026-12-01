#!/usr/bin/env python3
"""Section 79 ledger: core-h = sum WALL/3600 over out/N2_T_R79_<phase prefix>*.time (WALL in s, 1 core each; compile CPU would be N2_T_R79_c_*.time (none: binR78 reused)).
usage: ledgerR79.py ALD|GATE [--append TEXT]; ALD = ALDGAP runs (files N2_T_R79_A*.time, cap 0.05), GATE = INITA/B6 runs + analysis (files N2_T_R79_G*.time, cap 0.50)."""
import sys, re, time
from pathlib import Path
O = Path.home() / "tem-dev/hg_t2/out"; PH = {"ALD": ("N2_T_R79_A*.time", 0.05), "GATE": ("N2_T_R79_G*.time", 0.50)}
ph = sys.argv[1]; g, cap = PH[ph]
used = sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob(g)) / 3600
comp = sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob("N2_T_R79_c_*.time")) / 3600
if len(sys.argv) > 3 and sys.argv[2] == "--append":
    with open(Path.home() / "tem-dev/hg_t2/LEDGER.txt", "a") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M %Z')} | PHASE R79-{ph} | {sys.argv[3]} | used {used:.4f} / {cap} (compile 0.0000: binR78 reused; c_ files {comp:.4f})\n")
print(f"{used:.4f}")
