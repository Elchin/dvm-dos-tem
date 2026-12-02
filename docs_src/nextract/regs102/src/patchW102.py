#!/usr/bin/env python3
"""Section 102 (S102): patch the b101 Cohort.cpp and ModelData.cpp in SRC_DIR -> <file>.new: F1/F2 restart fixes + b2_top_min (include/Restart102.h)."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
t = rd("ModelData.cpp")
a = '#include "../include/B2Warm101.h"\n'
t = sub(t, a, a + '#include "../include/Restart102.h"\n', "minc")
a = "        if (b2w::mode == 1) { std::cerr << \"B2 warm start (section 101)"
t = sub(t, a, "        { const std::string e102 = rst2::parse(controldata[\"model_settings\"], b2w::mode); if (!e102.empty()) { std::cerr << e102 << std::endl; exit(EXIT_FAILURE); }   // S102\n"
        "          if (rst2::thermal_memory || rst2::pft_frozen || rst2::b2_top_min > 0.0) { std::cerr << \"S102: restart_thermal_memory \" << rst2::thermal_memory << \", restart_pft_frozen \" << rst2::pft_frozen << \", b2_top_min \" << rst2::b2_top_min << std::endl; } }\n" + a, "mparse")
wr("ModelData.cpp", t)
t = rd("Cohort.cpp")
a = '#include "../include/B2Warm101.h"   // S101\n'
t = sub(t, a, a + '#include "../include/Restart102.h"   // S102\n', "cinc")
a = "    for (int i = 0; i < nsl; i++) { restartdata.orgn[i] += dN[i]; }\n"
t = sub(t, a, "    if (rst2::b2_top_min > 0.0) { b2w::total = rst2::topMask(nsl, restartdata.DZsoil, dN, rst2::b2_top_min); std::cerr << \"B2 b2_top_min \" << rst2::b2_top_min << \" m: layers above it get no N (S102)\" << std::endl; }\n" + a, "ctop")
a = "  soilenv.set_state_from_restartdata(this->restartdata);\n"
t = sub(t, a, a + "  if (rst2::thermal_memory == 1 && !md->restart_from.empty()) {   // S102 F1: enthalpy memory from the restart sidecar, skip the Option C re-projection\n"
        "    bool hv = false; double h = 0.0;\n"
        "    if (rst2::readThermal(rst2::thermalName(md->restart_from), hv, h)) { soilenv.enth_init_pending = false; soilenv.enth_have_last = hv; soilenv.enth_h_last = h; std::cerr << \"S102 F1: thermal memory restored (have \" << hv << \"), no re-projection\" << std::endl; }\n"
        "    else { std::cerr << \"S102 F1: no thermal sidecar for '\" << md->restart_from << \"' -> Option C re-projection\" << std::endl; }\n"
        "  }\n"
        "  if (rst2::pft_frozen == 1) {   // S102 F2: restored frozen counters into every PFT (as assignGroundEd2pfts_daily)\n"
        "    for (int ip = 0; ip < NUM_PFT; ip++) { if (restartdata.vegcov[ip] > 0.0) { ed[ip].monthsfrozen = edall->monthsfrozen; ed[ip].rtfrozendays = edall->rtfrozendays; ed[ip].rtunfrozendays = edall->rtunfrozendays; } }\n"
        "  }\n", "cf1")
a = "  if (b2w::applied) {   // S101: B2 guard sidecar next to the eq restart\n"
t = sub(t, a, "  if (rst2::thermal_memory == 1) {   // S102 F1: enthalpy memory sidecar next to the eq restart\n"
        "    const std::string fn = rst2::thermalName(md->output_dir + \"restart-eq.nc\"); if (!rst2::writeThermal(fn, soilenv.enth_have_last, soilenv.enth_h_last)) { std::cerr << \"S102 F1: cannot write \" << fn << std::endl; }\n"
        "  }\n" + a, "cwrite")
wr("Cohort.cpp", t)
print("patched W102")
