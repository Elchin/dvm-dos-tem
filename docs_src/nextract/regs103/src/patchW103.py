#!/usr/bin/env python3
"""Section 103 (S103) F3: patch the b102 Cohort.cpp in SRC_DIR -> Cohort.cpp.new. The F1 sidecar (restart_thermal_memory 1) becomes THERMAL2
(include/Restart103.h): restart read restores, besides the enthalpy memory, ed->d_snws swesum/snowthick/extraswe, the pending enthalpy bookings and
seb_fc_last; restart write saves them. Reads THERMAL1 sidecars as before (enthalpy memory only). Switch off: code not reached."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
t = open(os.path.join(d, "Cohort.cpp")).read()
a = '#include "../include/Restart102.h"   // S102\n'
t = sub(t, a, a + '#include "../include/Restart103.h"   // S103\n', "inc")
old = ("    bool hv = false; double h = 0.0;\n"
       "    if (rst2::readThermal(rst2::thermalName(md->restart_from), hv, h)) { soilenv.enth_init_pending = false; soilenv.enth_have_last = hv; soilenv.enth_h_last = h; std::cerr << \"S102 F1: thermal memory restored (have \" << hv << \"), no re-projection\" << std::endl; }\n")
new = ("    rst3::ThermalMem tm;   // S103 F3: THERMAL2 adds the previous-day snow state + pending bookings; THERMAL1 = enthalpy memory only\n"
       "    if (rst3::readThermalAny(rst2::thermalName(md->restart_from), tm)) { soilenv.enth_init_pending = false; soilenv.enth_have_last = tm.have; soilenv.enth_h_last = tm.h;\n"
       "      if (tm.ver == 2) { edall->d_snws.swesum = tm.swesum; edall->d_snws.snowthick = tm.snowthick; edall->d_snws.extraswe = tm.extraswe;\n"
       "        soilenv.enth_bk_snow = tm.bk_snow; soilenv.enth_bk_water = tm.bk_water; soilenv.enth_bk_layer = tm.bk_layer; soilenv.enth_bk_fire = tm.bk_fire;\n"
       "        soilenv.enth_rm_snow = tm.rm_snow; soilenv.enth_rm_water = tm.rm_water; soilenv.enth_wk_layer = tm.wk_layer; soilenv.seb_fc_last = tm.fc_last; }\n"
       "      std::cerr << \"S103 F1/F3: thermal memory restored (THERMAL\" << tm.ver << \", have \" << tm.have << \"), no re-projection\" << std::endl; }\n")
t = sub(t, old, new, "read")
old = "    const std::string fn = rst2::thermalName(md->output_dir + \"restart-eq.nc\"); if (!rst2::writeThermal(fn, soilenv.enth_have_last, soilenv.enth_h_last)) { std::cerr << \"S102 F1: cannot write \" << fn << std::endl; }\n"
new = ("    rst3::ThermalMem tm; tm.have = soilenv.enth_have_last; tm.h = soilenv.enth_h_last;   // S103 F3: THERMAL2\n"
       "    tm.swesum = edall->d_snws.swesum; tm.snowthick = edall->d_snws.snowthick; tm.extraswe = edall->d_snws.extraswe;\n"
       "    tm.bk_snow = soilenv.enth_bk_snow; tm.bk_water = soilenv.enth_bk_water; tm.bk_layer = soilenv.enth_bk_layer; tm.bk_fire = soilenv.enth_bk_fire;\n"
       "    tm.rm_snow = soilenv.enth_rm_snow; tm.rm_water = soilenv.enth_rm_water; tm.wk_layer = soilenv.enth_wk_layer; tm.fc_last = soilenv.seb_fc_last;\n"
       "    const std::string fn = rst2::thermalName(md->output_dir + \"restart-eq.nc\"); if (!rst3::writeThermal2(fn, tm)) { std::cerr << \"S103 F3: cannot write \" << fn << std::endl; }\n")
t = sub(t, old, new, "write")
open(os.path.join(d, "Cohort.cpp.new"), "w").write(t)
print("patched W103")
