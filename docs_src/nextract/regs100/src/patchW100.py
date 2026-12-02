#!/usr/bin/env python3
"""Section 100 (S100): patch the b98 Soil_Bgc.cpp, ModelData.cpp, Cohort.cpp in SRC_DIR -> <file>.new: rh_frozen_nrelease 2 (include/FrozenRel100.h).
Anchors exact (count checked)."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
t = rd("Soil_Bgc.cpp")
a = '#include "../include/FrozenGate98.h"   // S98: d2m_transfer_gate 3, rh_deep_frozen_mode, rh_frozen_nrelease (default off)\n'
t = sub(t, a, a + '#include "../include/FrozenRel100.h"   // S100: rh_frozen_nrelease 2 (default off)\n', "inc")
a = "  if (frzrh::nrel == 1 && this->nfeed == 1) {   // S98 FRZRH (ii)"
t = sub(t, a, "  if (frzrh::nrel == 2 && this->nfeed == 1) {   // S100 FRZRH v2: frozen-part net N (winter_nmin expressions) above the table -> held pool; to AVLN at thaw\n"
        "    const int nl = std::min(cd->m_soil.numsl, (int)frzrh::NL);\n"
        "    const double zt = rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr);\n"
        "    for (int i = 0; i < nl; i++) {\n"
        "      if (ed->m_sois.ts[i] > 0.0) { if (frzrh::hold[i] != 0.0) { bd->m_sois.avln[i] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } continue; }\n"
        "      const double rhs = bd->m_soi2a.rhrawc[i] + bd->m_soi2a.rhsoma[i] + bd->m_soi2a.rhsompr[i] + bd->m_soi2a.rhsomcr[i];\n"
        "      const double fz = rhs * (1.0 - fmin(1.0, fmax(0.0, tfd_thawshare[i]))) * fmin(1.0, fmax(0.0, fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], zt)));\n"
        "      if (!(fz > 0.0)) { continue; }\n"
        "      const double c = bd->m_sois.rawc[i] + bd->m_sois.soma[i] + bd->m_sois.sompr[i] + bd->m_sois.somcr[i];\n"
        "      const double ksn = winn::nimmobKsoil(winn::nimmob_mode, bd->m_soid.knmoist[i], bgcpar.rhmoistfrozen);\n"
        "      const double h2o = winn::nimmobWater(winn::nimmob_mode, ed->m_sois.liq[i], ed->m_sois.ice[i]);\n"
        "      const double nim = getNimmob(h2o, c, bd->m_sois.orgn[i], bd->m_sois.avln[i], ksn, bgcpar.kn2);\n"
        "      const double net = getNetmin(nim, c, bd->m_sois.orgn[i], fz, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0);\n"
        "      const double h0 = frzrh::hold[i];\n"
        "      frz2::applyNet(net, bd->m_sois.orgn[i], frzrh::hold[i], bd->m_sois.avln[i]);\n"
        "      if (frzrh::hold[i] > h0) { frzrh::yin += frzrh::hold[i] - h0; } else { frzrh::yout += h0 - frzrh::hold[i]; }\n"
        "    }\n"
        "    for (int i = nl; i < frzrh::NL; i++) { if (frzrh::hold[i] != 0.0 && nl > 0) { bd->m_sois.avln[nl - 1] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } }   // removed layers: held N to the deepest AVLN\n"
        "  }\n" + a, "after")
wr("Soil_Bgc.cpp", t)
t = rd("ModelData.cpp")
a = '#include "../include/FrozenGate98.h"\n'
t = sub(t, a, a + '#include "../include/FrozenRel100.h"\n', "minc")
a = "      const std::string e98 = frzrh::parse(controldata[\"model_settings\"], thawfrac_decomp, frzrh::deep_mode, frzrh::nrel);\n"
t = sub(t, a, "      bool on100 = false; const std::string e100 = frz2::parse(controldata[\"model_settings\"], thawfrac_decomp, winn::mode, on100);   // S100: value 2\n"
        "      if (!e100.empty()) { std::cerr << e100 << std::endl; exit(EXIT_FAILURE); }\n"
        "      Json::Value ms98 = controldata[\"model_settings\"]; if (on100) { ms98.removeMember(\"rh_frozen_nrelease\"); }\n"
        "      const std::string e98 = frzrh::parse(ms98, thawfrac_decomp, frzrh::deep_mode, frzrh::nrel);\n"
        "      if (e98.empty() && on100) { frzrh::nrel = 2; std::cerr << \"FRZRH v2 (section 100): rh_frozen_nrelease 2 (frozen-part net N held, to AVLN at thaw; held pool in <restart>.frzhold.txt)\" << std::endl; }\n"
        "      frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0;\n", "mparse")
wr("ModelData.cpp", t)
t = rd("Cohort.cpp")
a = '#include "../include/FrozenGate98.h"   // S98\n'
t = sub(t, a, a + '#include "../include/FrozenRel100.h"   // S100\n', "cinc")
t = sub(t, "  if (frzrh::nrel == 1 && currmind == 11) { fprintf(stderr, \"FRZN %ld",
        "  if (frzrh::nrel >= 1 && currmind == 11) { if (frzrh::nrel == 2) { fprintf(stderr, \"FRZI %ld %.12g %.12g %.12g\\n\", frzrh::yrs, frz2::imm_from_hold, frz2::imm_from_avln, frz2::imm_short); frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0; } fprintf(stderr, \"FRZN %ld", "cfrzn")
a = "  cd.d2m_ald_prevyr = (restartdata.d2m_ald_prevyr >= 0.0) ? restartdata.d2m_ald_prevyr : 0.0;\n"
t = sub(t, a, a + "  if (frzrh::nrel == 2) {   // S100: held pool from the restart sidecar (missing -> 0)\n"
        "    double ex = 0.0; const int nr = md->restart_from.empty() ? -1 : frz2::readSidecar(frz2::sidecarName(md->restart_from), frzrh::hold, frzrh::NL, &ex);\n"
        "    if (nr < 0) { for (int i = 0; i < frzrh::NL; i++) { frzrh::hold[i] = 0.0; } std::cerr << \"FRZRH v2: no restart sidecar for '\" << md->restart_from << \"' -> held N = 0\" << std::endl; }\n"
        "    else { frzrh::hold[frzrh::NL - 1] += ex; std::cerr << \"FRZRH v2: restart sidecar read: \" << nr << \" layers, held N \" << frzrh::holdTotal() << std::endl; }\n"
        "  }\n", "cread")
a = "  restartdata.reinitValue();\n"
t = sub(t, a, a + "  if (frzrh::nrel == 2) {   // S100: held pool -> sidecar next to the eq restart\n"
        "    const std::string fn = frz2::sidecarName(md->output_dir + \"restart-eq.nc\");\n"
        "    if (!frz2::writeSidecar(fn, frzrh::hold, frzrh::NL)) { std::cerr << \"FRZRH v2: cannot write \" << fn << std::endl; }\n"
        "  }\n", "cwrite")
wr("Cohort.cpp", t)
print("patched OK")
