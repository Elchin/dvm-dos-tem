#!/usr/bin/env python3
"""§90 core-h ledger: sum WALL (user+sys CPU s for compile/link/unit steps, wall s for 1-core runs/prep) of out/N2_T_R90_*.time; cap 0.05 core-h."""
import glob, re, os, sys
T = os.path.expanduser("~/tem-dev/hg_t2/out"); tot = 0.0; rows = []
for f in sorted(glob.glob(T + "/N2_T_R90_*.time")):
    w = float(re.search(r"WALL=([0-9.]+)", open(f).read()).group(1)); tot += w; rows.append((os.path.basename(f)[:-5], w))
if "-v" in sys.argv:
    for n, w in rows: print(f"{n} {w:.2f} s")
print(f"{tot/3600:.4f} core-h ({tot:.1f} s, {len(rows)} entries; cap 0.05)")
