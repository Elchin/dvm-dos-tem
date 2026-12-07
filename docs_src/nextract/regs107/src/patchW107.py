#!/usr/bin/env python3
"""Section 107 (S107) 6c: patch the b105 Cohort.cpp in SRC_DIR -> Cohort.cpp.new. Put the S104/S105 stderr
diagnostics behind rst7::on() (model_settings.restart_debug_log, default 0). stderr only."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
t = open(os.path.join(d, "Cohort.cpp")).read()
a = '#include "../include/Restart105.h"   // S105\n'
t = sub(t, a, a + '#include "../include/Restart107.h"   // S107\n', "inc")
a = "  { const std::string e105 = rst5::parseFromSite(md->output_dir); if (!e105.empty()) { std::cerr << e105 << std::endl; exit(EXIT_FAILURE); } }   // S105\n"
t = sub(t, a, a + "  { const std::string e107 = rst7::parseFromSite(md->output_dir); if (!e107.empty()) { std::cerr << e107 << std::endl; exit(EXIT_FAILURE); } }   // S107\n", "parse")
t = sub(t, '  { std::cerr << "S104 prvltrfcnque lens (F4="', '  if (rst7::on()) { std::cerr << "S104 prvltrfcnque lens (F4="', "lens")
t = sub(t, '  { std::cerr << "S104 prvltrfcnque write lens:"', '  if (rst7::on()) { std::cerr << "S104 prvltrfcnque write lens:"', "wlens")
t = sub(t, '    std::cerr << "S104 F4: prvltrfcnque rebuilt', '    if (rst7::on()) std::cerr << "S104 F4: prvltrfcnque rebuilt', "f4msg")
t = sub(t, '    const std::streamsize p0 = std::cerr.precision(17); std::cerr << "S105 F5="', '    if (rst7::on()) { const std::streamsize p0 = std::cerr.precision(17); std::cerr << "S105 F5="', "f5a")
t = sub(t, '<< edall->d_soid.rtdpgdd << std::endl; std::cerr.precision(p0); }\n', '<< edall->d_soid.rtdpgdd << std::endl; std::cerr.precision(p0); } }\n', "f5b")
open(os.path.join(d, "Cohort.cpp.new"), "w").write(t)
print("patched W107")
