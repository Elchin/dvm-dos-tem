#!/usr/bin/env python3
"""S116 parse move: F4/F5 restart switches (restart_bgc_queue, restart_growingttime) parsed by ModelData.cpp from
model_settings (keys, defaults, validation unchanged); the Cohort-side read of config.js (parseFromSite) is removed.
usage: patch116.py WT  (edits WT/src/{ModelData,Cohort}.cpp and WT/include/Restart10{4,5}.h in place on the branch)"""
import sys, re
from pathlib import Path
W = Path(sys.argv[1])
def sub1(p, old, new, regex=False):
    t = p.read_text()
    if regex:
        t2, n = re.subn(old, new, t, flags=re.S)
    else:
        n = t.count(old); t2 = t.replace(old, new)
    assert n == 1, f"{p.name}: {n} hits for {old[:60]!r}"
    p.write_text(t2)
for h, s, k in (("Restart104.h", "S104", "restart_bgc_queue"), ("Restart105.h", "S105", "restart_growingttime")):
    p = W / "include" / h
    sub1(p, r"inline std::string parseFromSite\(const std::string& output_dir\) \{.*?\n  return parse\(root\[\"model_settings\"\]\);\n\}\n", "", regex=True)
    if h == "Restart104.h":
        sub1(p, " * The switch is read from the run's config.js at restart load (Cohort); ModelData.cpp is not patched,\n * so ModelData.o does not need a recompile (item cap 0.004). */",
             " * Section 116: the switch is parsed by ModelData.cpp from model_settings (with the other switches; key, default\n * and validation unchanged). The former read of the run's config.js at restart load (Cohort) is removed. */")
    else:
        sub1(p, " * The switch is read from the run's config.js at restart load (Cohort), as F4; ModelData.cpp is not patched\n * (cap decision, item cap 0.004). */",
             " * Section 116: the switch is parsed by ModelData.cpp from model_settings, as F4 (key, default and validation\n * unchanged). The former read of the run's config.js at restart load (Cohort) is removed. */")
    assert "parseFromSite" not in p.read_text() and "ifstream" not in p.read_text()
c = W / "src/Cohort.cpp"
sub1(c, '  { const std::string e104 = rst4::parseFromSite(md->output_dir); if (!e104.empty()) { std::cerr << e104 << std::endl; exit(EXIT_FAILURE); } }   // S104\n'
        '  { const std::string e105 = rst5::parseFromSite(md->output_dir); if (!e105.empty()) { std::cerr << e105 << std::endl; exit(EXIT_FAILURE); } }   // S105\n',
     '  // S104/S105 F4/F5 (rst4::bgc_queue, rst5::growingttime): parsed by ModelData.cpp from model_settings (section 116 parse move)\n')
m = W / "src/ModelData.cpp"
sub1(m, '#include "../include/Restart102.h"\n', '#include "../include/Restart102.h"\n#include "../include/Restart104.h"   // S104 F4 restart_bgc_queue (parsed here since section 116)\n#include "../include/Restart105.h"   // S105 F5 restart_growingttime (parsed here since section 116)\n')
t = m.read_text(); L = t.split("\n"); hit = [i for i, l in enumerate(L) if l.lstrip().startswith("if (rst2::thermal_memory || rst2::pft_frozen || rst2::b2_top_min > 0.0)")]
assert len(hit) == 1, hit
ind = " " * (len(L[hit[0]]) - len(L[hit[0]].lstrip()))
ins = [ind + '{ const std::string e104 = rst4::parse(controldata["model_settings"]); if (!e104.empty()) { std::cerr << e104 << std::endl; exit(EXIT_FAILURE); } }   // S104 F4 (section 116: moved from Cohort config.js read)',
       ind + '{ const std::string e105 = rst5::parse(controldata["model_settings"]); if (!e105.empty()) { std::cerr << e105 << std::endl; exit(EXIT_FAILURE); } }   // S105 F5 (section 116: moved from Cohort config.js read)']
L[hit[0] + 1:hit[0] + 1] = ins; m.write_text("\n".join(L))
for f in ("src/Cohort.cpp", "src/ModelData.cpp"):   # (first version asserted no parseFromSite at all; S107 diag rst7::parseFromSite is out of scope and stays)
    assert "rst4::parseFromSite" not in (W / f).read_text() and "rst5::parseFromSite" not in (W / f).read_text()
print("PATCH116 OK")
