#!/usr/bin/env python3
"""S116b: also move the S107 restart_debug_log parse (Cohort config.js read, rst7::parseFromSite) into ModelData.cpp: with -f config/config.js
and no config.js in the cwd (the standard regression protocol) the F4/F5 and S107 Cohort-side reads were FATAL (binR110: S104; binR116: S107).
Key, default and validation unchanged. usage: patch116b.py WT"""
import sys, re
from pathlib import Path
W = Path(sys.argv[1])
def sub1(p, old, new, regex=False):
    t = p.read_text()
    if regex: t2, n = re.subn(old, new, t, flags=re.S)
    else: n = t.count(old); t2 = t.replace(old, new)
    assert n == 1, f"{p.name}: {n} hits for {old[:70]!r}"
    p.write_text(t2)
p = W / "include/Restart107.h"
sub1(p, r"inline std::string parseFromSite\(const std::string& output_dir\) \{.*?\n  return parse\(root\[\"model_settings\"\]\);\n\}\n", "", regex=True)
sub1(p, " * Read from the run's config.js at restart load (Cohort), as F4/F5; ModelData.cpp is not patched. */",
        " * Section 116: parsed by ModelData.cpp from model_settings, as F4/F5 (key, default and validation unchanged); the former read\n * of the run's config.js at restart load (Cohort) is removed. */")
assert "parseFromSite" not in p.read_text()
c = W / "src/Cohort.cpp"
sub1(c, '  { const std::string e107 = rst7::parseFromSite(md->output_dir); if (!e107.empty()) { std::cerr << e107 << std::endl; exit(EXIT_FAILURE); } }   // S107\n',
        '  // S107 restart_debug_log (rst7::debug_log): parsed by ModelData.cpp from model_settings (section 116 parse move)\n')
m = W / "src/ModelData.cpp"
sub1(m, '#include "../include/Restart105.h"   // S105 F5 restart_growingttime (parsed here since section 116)\n',
        '#include "../include/Restart105.h"   // S105 F5 restart_growingttime (parsed here since section 116)\n#include "../include/Restart107.h"   // S107 restart_debug_log (parsed here since section 116)\n')
t = m.read_text(); L = t.split("\n"); hit = [i for i, l in enumerate(L) if "rst5::parse(controldata" in l]; assert len(hit) == 1
ind = " " * (len(L[hit[0]]) - len(L[hit[0]].lstrip()))
L.insert(hit[0] + 1, ind + '{ const std::string e107 = rst7::parse(controldata["model_settings"]); if (!e107.empty()) { std::cerr << e107 << std::endl; exit(EXIT_FAILURE); } }   // S107 (section 116: moved from Cohort config.js read)')
m.write_text("\n".join(L))
for f in ("src/Cohort.cpp", "src/ModelData.cpp", "include/Restart104.h", "include/Restart105.h", "include/Restart107.h"):
    assert "parseFromSite" not in (W / f).read_text(), f
print("PATCH116B OK")
