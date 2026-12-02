#!/usr/bin/env python3
"""Section 105 (S105) F5: patch the b104 Cohort.cpp in SRC_DIR -> Cohort.cpp.new.
Parse restart_growingttime from config.js (rst5::parseFromSite) next to the S104 parse. After
solprntenv.set_state_from_restartdata (soilenv has seeded rtdpgdd from growingttime[0]), if the switch is 1
apply rst5::seedRtdpgdd to edall and every ed[ip] (d_soid and m_soid). Switch off: a stderr log only."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
t = open(os.path.join(d, "Cohort.cpp")).read()
a = '#include "../include/Restart104.h"   // S104\n'
t = sub(t, a, a + '#include "../include/Restart105.h"   // S105\n', "inc")
a = "  { const std::string e104 = rst4::parseFromSite(md->output_dir); if (!e104.empty()) { std::cerr << e104 << std::endl; exit(EXIT_FAILURE); } }   // S104\n"
t = sub(t, a, a + "  { const std::string e105 = rst5::parseFromSite(md->output_dir); if (!e105.empty()) { std::cerr << e105 << std::endl; exit(EXIT_FAILURE); } }   // S105\n", "parse")
a = "  solprntenv.set_state_from_restartdata(this->restartdata);\n"
new = (a +
  "  { const double up = edall->d_soid.rtdpgdd;   // S105 F5: rtdpgdd seed (upstream = growingttime[0])\n"
  "    const double s = rst5::seedRtdpgdd(up, edall->rtfrozendays, rst5::growingttime);\n"
  "    if (rst5::growingttime == 1) { edall->d_soid.rtdpgdd = s; edall->m_soid.rtdpgdd = s; for (int ip = 0; ip < NUM_PFT; ip++) { ed[ip].d_soid.rtdpgdd = s; ed[ip].m_soid.rtdpgdd = s; } }\n"
  "    const std::streamsize p0 = std::cerr.precision(17); std::cerr << \"S105 F5=\" << rst5::growingttime << \" rtfrozendays=\" << edall->rtfrozendays << \" rtdpgdd upstream=\" << up << \" used=\" << edall->d_soid.rtdpgdd << std::endl; std::cerr.precision(p0); }\n")
t = sub(t, a, new, "f5")
open(os.path.join(d, "Cohort.cpp.new"), "w").write(t)
print("patched W105")
