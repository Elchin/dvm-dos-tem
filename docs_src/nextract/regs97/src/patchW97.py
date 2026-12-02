#!/usr/bin/env python3
"""Section 97 (SINKBUD2): patch the b96 Soil_Bgc.cpp, ModelData.cpp, Cohort.cpp in SRC_DIR -> <file>.new (Integrator unchanged). Anchors exact."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
t = rd("Soil_Bgc.cpp")
t = sub(t, '#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96): output-only counter of the budget ORGN fallback (default off)\n',
        '#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96): output-only counter of the budget ORGN fallback (default off)\n'
        '#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97): sink_budget_tau, n_sink_budget 2 (default off)\n', "inc")
t = sub(t, "      if (sinkbud::mode == 1) { for (int i = 0; i < nsl; i++) { perc_f[i] = pf[i]; } }   // SINKBUD (section 94)\n",
        "      if (sinkbud::mode >= 1) { for (int i = 0; i < nsl; i++) { perc_f[i] = pf[i]; } }   // SINKBUD (section 94; mode 2 section 97)\n", "pf")
t = sub(t, "    if (sinkbud::mode == 1) {\n      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n      bool inp[MAX_SOI_LAY] = {false};\n",
        "    if (sinkbud::mode >= 1) {   // SINKBUD2 (section 97): mode 2 uses the same budget\n      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n      bool inp[MAX_SOI_LAY] = {false};\n", "blk")
t = sub(t, "      sinkbud::budget(nsl, sb_a, sb_rx, sb_d2, perc_f, sb_phi, n_extract_tau);   // perc_f scaled in place\n",
        "      sinkbud::budget(nsl, sb_a, sb_rx, sb_d2, perc_f, sb_phi, sinkbud2::tauFor(n_extract_tau));   // perc_f scaled in place; SINKBUD2: sink_budget_tau if set\n", "tau")
old = ("      if (sinkbud::mode == 1 && il < MAX_SOI_LAY) {   // SINKBUD (section 94): unpaid extraction + T2 draw stay in AVLN, taken from ORGN of the layer\n"
       "        const double back = sinkbud::payback(sb_phi[il], sb_rx[il], sb_d2[il]);\n"
       "        if (sbdiag::on && sb_phi[il] < 1.0) { sbdiag::cur[0][il] = (1.0 - sb_phi[il]) * sb_rx[il]; sbdiag::cur[1][il] = (1.0 - sb_phi[il]) * sb_d2[il]; }   // SBDIAG (section 96)\n")
new = ("      if (sinkbud::mode == 2 && il < MAX_SOI_LAY) {   // SINKBUD2 (section 97, option a): unpaid extraction stays in AVLN (vegetation cut after the soil step), unpaid T2 draw reduces immobilisation (capped)\n"
       "        const double brx = sinkbud2::backRx(sb_phi[il], sb_rx[il]);\n"
       "        const double bd2 = sinkbud2::backD2(sb_phi[il], sb_d2[il], del_soi2soi.netnmin[il]);\n"
       "        if (brx != 0.0 || bd2 != 0.0) { del_sois.avln[il] += brx + bd2; del_sois.orgn[il] -= bd2; }\n"
       "        sbdiag::cur[0][il] = brx; sbdiag::cur[1][il] = bd2;   // integrated by the SBDIAG hooks (sbdiag::on >= 1 with mode 2)\n"
       "      }\n" + old)
t = sub(t, old, new, "loop")
wr("Soil_Bgc.cpp", t)
t = rd("ModelData.cpp")
t = sub(t, '#include "../include/SinkBudgetDiag.h"\n', '#include "../include/SinkBudgetDiag.h"\n#include "../include/SinkBudget2.h"\n', "minc")
old = "    if (err.empty()) { err = sinkbud::parse(controldata[\"model_settings\"], avlnperc::mode, avlnpool::mode, sinkbud::mode); }   // SINKBUD (section 94)\n"
new = ("    if (err.empty()) {   // SINKBUD (section 94); SINKBUD2 (section 97): value 2 parsed by sinkbud2::parseMode, 0/1 by the unchanged sinkbud::parse\n"
       "      const Json::Value nsbv = controldata[\"model_settings\"].get(\"n_sink_budget\", 0);\n"
       "      if (sinkbud2::vint(nsbv, 2, 2)) { err = sinkbud2::parseMode(controldata[\"model_settings\"], avlnperc::mode, avlnpool::mode, n_uptake_shared_cap, sinkbud::mode); }\n"
       "      else { err = sinkbud::parse(controldata[\"model_settings\"], avlnperc::mode, avlnpool::mode, sinkbud::mode); }\n"
       "    }\n"
       "    if (err.empty()) { err = sinkbud2::parseTau(controldata[\"model_settings\"], sinkbud::mode, sinkbud2::tau); }   // SINKBUD2 (section 97)\n"
       "    if (err.empty() && sinkbud::mode == 2) { std::cerr << \"SINKBUD2 (section 97): n_sink_budget 2 (unpaid extraction -> vegetation uptake cut, unpaid T2 draw -> less immobilisation)\" << std::endl; }\n"
       "    if (err.empty() && sinkbud2::tau > 0.0) { std::cerr << \"SINKBUD2 (section 97): sink_budget_tau \" << sinkbud2::tau << \" (n_extract_tau \" << n_extract_tau << \" unchanged)\" << std::endl; }\n")
t = sub(t, old, new, "mparse")
old = "    const std::string err = sbdiag::parse(controldata[\"model_settings\"], sinkbud::mode, sbdiag::on);\n    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n"
new = ("    const std::string err = sbdiag::parse(controldata[\"model_settings\"], sinkbud::mode >= 1 ? 1 : 0, sbdiag::on);\n    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n"
       "    if (sinkbud::mode == 2 && sbdiag::on == 0) { sbdiag::on = 2; }   // SINKBUD2 (section 97): accumulate the unpaid extraction (no CSV unless sink_budget_diag 1)\n")
t = sub(t, old, new, "sbd")
wr("ModelData.cpp", t)
t = rd("Cohort.cpp")
t = sub(t, '#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96)\n', '#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96)\n#include "../include/SinkBudget.h"   // SINKBUD (section 94)\n#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97)\n', "cinc")
t = sub(t, "  soilbgc.afterIntegration();\n",
        "  soilbgc.afterIntegration();\n"
        "  if (sinkbud::mode == 2 && md->get_nfeed() && sbdiag::last_blackhole) { sinkbud2::skipped_bh++; }   // SINKBUD2: no cut after an integrator fallback month (state does not hold the refund)\n"
        "  if (sinkbud::mode == 2 && md->get_nfeed() && !sbdiag::last_blackhole) {   // SINKBUD2 (section 97, option a): unpaid root extraction of the month -> existing vegetation uptake cut\n"
        "    const int nl2 = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);\n"
        "    double cutp[NUM_PFT] = {0.0};\n"
        "    for (int il = 0; il < nl2; il++) {\n"
        "      const double u = sbdiag::last[0][il];\n"
        "      if (!(u > 0.0)) { continue; }\n"
        "      double es = 0.0;\n"
        "      for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0. && bd[ip].m_soi2v.nextract[il] > 0.0) { es += bd[ip].m_soi2v.nextract[il]; } }\n"
        "      if (!(es > 0.0)) { continue; }\n"
        "      for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0. && bd[ip].m_soi2v.nextract[il] > 0.0) { cutp[ip] += u * bd[ip].m_soi2v.nextract[il] / es; } }\n"
        "    }\n"
        "    for (int ip = 0; ip < NUM_PFT; ip++) { if (cutp[ip] > 0.0 && cd.m_veg.vegcov[ip] > 0.) { vegbgc[ip].applyUptakeCut(cutp[ip]); sinkbud2::cut_total += cutp[ip]; } }\n"
        "  }\n", "after")
wr("Cohort.cpp", t)
print("patched OK")
