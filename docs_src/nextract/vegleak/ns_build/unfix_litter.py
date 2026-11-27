#!/usr/bin/env python3
"""VEGLEAK (section 43): take the litter-placement change (fix_litter.py) back out of a tree, exactly (inverse of
each substitution); the added header and test are moved aside to DEST (not deleted). The NSB diagnostic stays.
usage: unfix_litter.py TREE DEST"""
import sys, shutil, re
from pathlib import Path
t, dest = Path(sys.argv[1]), Path(sys.argv[2]); dest.mkdir(parents=True, exist_ok=True)
tag = t.name
for f in ["include/LitterPlace.h", "tests/unit/test_vegleak_litter.cpp"]:
    shutil.move(str(t / f), str(dest / f"{tag}_{Path(f).name}"))
def cut(p, a, b=""):
    s = p.read_text(); assert s.count(a) == 1, (p, a[:60]); p.write_text(s.replace(a, b))
H = t / "include/Soil_Bgc.h"
cut(H, "  bool litter_fix = false;        // VEGLEAK: litter placement closure (set by Cohort = NORG active), see LitterPlace.h\n"
       "  static long long lfix_events;   // VEGLEAK: months with unplaced litter N > 1e-9 g/m2 (moved to the first non-moss layer)\n"
       "  static double lfix_n, lfix_c;   // VEGLEAK: litter N / C moved (cumulative, g/m2)\n")
C = t / "src/Soil_Bgc.cpp"
cut(C, "long long Soil_Bgc::lfix_events = 0;   // VEGLEAK\ndouble Soil_Bgc::lfix_n = 0.0, Soil_Bgc::lfix_c = 0.0;\n")
cut(C, '#include "../include/LitterPlace.h"   // VEGLEAK\n')
s = C.read_text(); a = s.index("  if (litter_fix) {   // VEGLEAK"); b = s.index("  //SOM decompositin Kd will updated based on previous 12\n")
C.write_text(s[:a] + s[b:])
cut(t / "src/Cohort.cpp", "  soilbgc.litter_fix = norg_on;   // VEGLEAK: litter placement closure on the NORG (switch-on) path only\n")
R = t / "src/Runner.cpp"; s = R.read_text()
a = s.index('    std::cerr << "VEGLEAK summary: stage="'); b = s.index("\n", s.index("litter_c_moved", a)) + 1
R.write_text(s[:a] + s[b:])
print("litter fix removed", t)
