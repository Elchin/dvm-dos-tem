#!/usr/bin/env python3
"""Section 104 (S104) F4: patch the b103 Cohort.cpp in SRC_DIR -> Cohort.cpp.new.
After soilbgc.set_state_from_restartdata, if restart_bgc_queue 1, rebuild bdall->prvltrfcnque
from all 12 restart entries and copy into bd[ip] (vegcov > 0). The switch is parsed from the
run's config.js (rst4::parseFromSite). Switch off: rebuild not reached; a length log only."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
t = open(os.path.join(d, "Cohort.cpp")).read()
a = '#include "../include/Restart103.h"   // S103\n'
t = sub(t, a, a + '#include "../include/Restart104.h"   // S104\n', "inc")
# parse at the start of set_state_from_restartdata, before any module load
old = "  if (b2w::mode == 1 && !b2w::applied) {   // S101 B2a warm start: once, on the restart values, before any module reads them\n"
new = ("  { const std::string e104 = rst4::parseFromSite(md->output_dir); if (!e104.empty()) { std::cerr << e104 << std::endl; exit(EXIT_FAILURE); } }   // S104\n"
       "  if (b2w::mode == 1 && !b2w::applied) {   // S101 B2a warm start: once, on the restart values, before any module reads them\n")
t = sub(t, old, new, "parse")
old = "  soilbgc.set_state_from_restartdata(this->restartdata);\n"
new = ("  soilbgc.set_state_from_restartdata(this->restartdata);\n"
       "  if (rst4::bgc_queue == 1) {   // S104 F4: rebuild the 12-entry litterfall C:N queue (written order)\n"
       "    for (int il = 0; il < MAX_SOI_LAY; il++) { double v[12]; for (int i = 0; i < 12; i++) { v[i] = restartdata.prvltrfcnA[i][il]; } rst4::fillFrom12(bdall->prvltrfcnque[il], v, MISSING_D); }\n"
       "    for (int ip = 0; ip < NUM_PFT; ip++) { if (restartdata.vegcov[ip] > 0.0) { for (int il = 0; il < MAX_SOI_LAY; il++) { bd[ip].prvltrfcnque[il] = bdall->prvltrfcnque[il]; } } }\n"
       "    std::cerr << \"S104 F4: prvltrfcnque rebuilt from 12 restart entries\" << std::endl;\n"
       "  }\n"
       "  { std::cerr << \"S104 prvltrfcnque lens (F4=\" << rst4::bgc_queue << \"):\"; for (int il = 0; il < MAX_SOI_LAY; il++) { if (!bdall->prvltrfcnque[il].empty()) std::cerr << \" L\" << il << \"=\" << bdall->prvltrfcnque[il].size(); } std::cerr << std::endl; }\n")
t = sub(t, old, new, "f4")
# log written lengths (the in-process / continuous queue at restart write)
old = "    deque<double> tmpdeque = bdall->prvltrfcnque[il];\n    int recnum = tmpdeque.size();\n\n    for (int i=0; i<recnum; i++) {\n      restartdata.prvltrfcnA[i][il]= tmpdeque[i];\n    }\n  }\n"
new = ("    deque<double> tmpdeque = bdall->prvltrfcnque[il];\n    int recnum = tmpdeque.size();\n\n    for (int i=0; i<recnum; i++) {\n      restartdata.prvltrfcnA[i][il]= tmpdeque[i];\n    }\n  }\n"
       "  { std::cerr << \"S104 prvltrfcnque write lens:\"; for (int il = 0; il < MAX_SOI_LAY; il++) { if (!bdall->prvltrfcnque[il].empty()) std::cerr << \" L\" << il << \"=\" << bdall->prvltrfcnque[il].size(); } std::cerr << std::endl; }\n")
t = sub(t, old, new, "write")
open(os.path.join(d, "Cohort.cpp.new"), "w").write(t)
print("patched W104")
