#!/usr/bin/env python3
"""Section 101 (S101): patch the b100 Cohort.cpp and ModelData.cpp in SRC_DIR -> <file>.new: B2a warm start (include/B2Warm101.h). Anchors exact."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
t = rd("ModelData.cpp")
a = '#include "../include/FrozenRel100.h"\n'
t = sub(t, a, a + '#include "../include/B2Warm101.h"\n', "minc")
a = "      frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0;\n"
t = sub(t, a, a + "      { const std::string e101 = b2w::parse(controldata[\"model_settings\"]); if (!e101.empty()) { std::cerr << e101 << std::endl; exit(EXIT_FAILURE); }   // S101 B2a\n"
        "        if (b2w::mode == 1) { std::cerr << \"B2 warm start (section 101): n_b2_warm 1, cn_min_target \" << b2w::target << \", b2_band \" << b2w::band << \", b2_maxald \" << b2w::maxald << \", depth below \" << b2w::depth << std::endl; } }\n", "mparse")
wr("ModelData.cpp", t)
t = rd("Cohort.cpp")
a = '#include "../include/FrozenRel100.h"   // S100\n'
t = sub(t, a, a + '#include "../include/B2Warm101.h"   // S101\n', "cinc")
a = "  veg.set_state_from_restartdata(this->restartdata);\n  ground.set_state_from_restartdata(&cd.d_snow, &cd.m_soil, this->restartdata);\n"
t = sub(t, a, "  if (b2w::mode == 1 && !b2w::applied) {   // S101 B2a warm start: once, on the restart values, before any module reads them\n"
        "    const std::string g = b2w::guard(md->restart_from, b2w::allow_reapply); if (!g.empty()) { std::cerr << g << std::endl; exit(EXIT_FAILURE); }\n"
        "    int nsl = 0; while (nsl < MAX_SOI_LAY && restartdata.DZsoil[nsl] > 0.0 && restartdata.DZsoil[nsl] < 1.0e10) { nsl++; }\n"
        "    double C[MAX_SOI_LAY], N0[MAX_SOI_LAY], dN[MAX_SOI_LAY];\n"
        "    for (int i = 0; i < nsl; i++) { C[i] = restartdata.rawc[i] + restartdata.soma[i] + restartdata.sompr[i] + restartdata.somcr[i]; N0[i] = restartdata.orgn[i]; }\n"
        "    b2w::total = b2w::increments(nsl, restartdata.DZsoil, restartdata.TYPEsoil, C, N0, b2w::maxald, b2w::band, b2w::depth, b2w::target, dN);\n"
        "    for (int i = 0; i < nsl; i++) { restartdata.orgn[i] += dN[i]; }\n"
        "    b2w::applied = true;\n"
        "    FILE* f = fopen((md->output_dir + \"b2_warm_record.json\").c_str(), \"w\");\n"
        "    if (f) { fprintf(f, \"{\\\"target\\\": %.6g, \\\"band\\\": %d, \\\"maxald\\\": %.6g, \\\"depth_below\\\": %.6g, \\\"restart_from\\\": \\\"%s\\\", \\\"total_dN\\\": %.17g, \\\"layers\\\": [\", b2w::target, b2w::band, b2w::maxald, b2w::depth, md->restart_from.c_str(), b2w::total);\n"
        "      double top = 0.0; for (int i = 0; i < nsl; i++) { fprintf(f, \"%s{\\\"il\\\": %d, \\\"top\\\": %.6f, \\\"dz\\\": %.6f, \\\"type\\\": %d, \\\"C\\\": %.17g, \\\"orgn_before\\\": %.17g, \\\"dN\\\": %.17g, \\\"orgn_after\\\": %.17g}\", i ? \", \" : \"\", i, top, restartdata.DZsoil[i], restartdata.TYPEsoil[i], C[i], N0[i], dN[i], restartdata.orgn[i]); top += restartdata.DZsoil[i]; }\n"
        "      fprintf(f, \"]}\\n\"); fclose(f); }\n"
        "    std::cerr << \"B2 warm start applied: +\" << b2w::total << \" g N m-2 to ORGN (\" << nsl << \" soil layers; record b2_warm_record.json)\" << std::endl;\n"
        "  }\n" + a, "cset")
a = "  if (frzrh::nrel == 2) {   // S100: held pool -> sidecar next to the eq restart\n"
t = sub(t, a, "  if (b2w::applied) {   // S101: B2 guard sidecar next to the eq restart\n"
        "    FILE* f = fopen(b2w::sidecarName(md->output_dir + \"restart-eq.nc\").c_str(), \"w\"); if (f) { fprintf(f, \"{\\\"n_b2_warm\\\": 1, \\\"target\\\": %.6g, \\\"band\\\": %d, \\\"total_dN\\\": %.17g}\\n\", b2w::target, b2w::band, b2w::total); fclose(f); }\n"
        "  }\n" + a, "cwrite")
wr("Cohort.cpp", t)
print("patched W101")
