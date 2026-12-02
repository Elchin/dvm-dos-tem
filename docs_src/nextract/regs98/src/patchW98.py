#!/usr/bin/env python3
"""Section 98 (S98): patch the b97 Soil_Bgc.cpp, ModelData.cpp, Cohort.cpp in SRC_DIR -> <file>.new. Adds d2m_transfer_gate 3,
rh_deep_frozen_mode 1, rh_frozen_nrelease 1 (all default off; see include/FrozenGate98.h). Anchors exact (count checked)."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
# ---------------- Soil_Bgc
t = rd("Soil_Bgc.cpp")
a = '#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97): sink_budget_tau, n_sink_budget 2 (default off)\n'
t = sub(t, a, a + '#include "../include/FrozenGate98.h"   // S98: d2m_transfer_gate 3, rh_deep_frozen_mode, rh_frozen_nrelease (default off)\n', "inc")
a = "  const double rhf_zt = (rh_frozen_mode == 1)\n                        ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;\n"
t = sub(t, a, a + "  static_assert(MAX_SOI_LAY <= frzrh::NL, \"FrozenGate98.h NL\");\n"
        "  const double frz_zt = (frzrh::deep_mode == 1) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;   // S98 FRZRH (i): permafrost table\n", "zt")
a = "      bd->m_soid.rhmoist[il] = E / bd->m_soid.rhq10[il];   // rhq10 = Q10^(ts/10) > 0\n"
t = sub(t, a, "      if (frzrh::deep_mode == 1) {   // S98 FRZRH (i): no frozen respiration in the part of the layer below the permafrost table\n"
        "        const double wab = fracAboveDepth(cd->m_soil.z[il], cd->m_soil.dz[il], frz_zt);\n"
        "        const double efr_leg = bgcpar.rhmoistfrozen * getRhq10(fmin(ed->m_sois.ts[il], 0.0));\n"
        "        E = frzrh::stopBelow(E, fthaw, wab, efr_leg, tfd_thawshare[il]);\n"
        "      }\n" + a, "rhm")
# legacy (deep_carbon 0) gate path
t = sub(t, "  if (d2m_transfer_gate == 1) {\n    double w[MAX_SOI_LAY];\n", "  if (d2m_transfer_gate == 1 || d2m_transfer_gate == 3) {   // S98: gate 3 uses the gate-1 receivers, full donor amount\n    double w[MAX_SOI_LAY];\n", "lg1")
t = sub(t, "                                      cd->m_soil.dz, xtopmlthick, zgate, w);\n    double mc = 0.0, mn = 0.0;\n",
        "                                      cd->m_soil.dz, xtopmlthick, zgate, w);\n    const double fd = frzrh::donorFactor(d2m_transfer_gate, f);   // S98 GATE3\n    double mc = 0.0, mn = 0.0;\n", "lg2")
t = sub(t, "        const double totmobile = f*rhsum*mobiletoco2;\n", "        const double totmobile = fd*rhsum*mobiletoco2;\n", "lg3")
t = sub(t, "        const double cr = f*del_soi2a.rhrawc[il]*mobiletoco2, ca = f*del_soi2a.rhsoma[il]*mobiletoco2;\n",
        "        const double cr = fd*del_soi2a.rhrawc[il]*mobiletoco2, ca = fd*del_soi2a.rhsoma[il]*mobiletoco2;\n", "lg4")
t = sub(t, "        const double cp = f*del_soi2a.rhsompr[il]*mobiletoco2, cc = f*del_soi2a.rhsomcr[il]*mobiletoco2;\n",
        "        const double cp = fd*del_soi2a.rhsompr[il]*mobiletoco2, cc = fd*del_soi2a.rhsomcr[il]*mobiletoco2;\n", "lg5")
# deep-C path (deep_carbon 1, the CK path)
t = sub(t, "      if (d2m_transfer_gate == 1) {\n        for (int k = 0; k < 4; k++) { dnr[il][k] = amt[k]; }\n",
        "      if (d2m_transfer_gate == 1 || d2m_transfer_gate == 3) {   // S98: gate 3 donors as gate 1\n        for (int k = 0; k < 4; k++) { dnr[il][k] = amt[k]; }\n", "dc1")
t = sub(t, "  if (d2m_on && d2m_transfer_gate == 1) {   // v5q thaw gate applied to the deep-C transfer\n",
        "  if (d2m_on && (d2m_transfer_gate == 1 || d2m_transfer_gate == 3)) {   // v5q thaw gate applied to the deep-C transfer (S98: gate 3 = full donor amount)\n", "dc2")
a = "    const double f = d2mGateReceivers(numsl, cd->m_soil.type, cd->m_soil.z, cd->m_soil.dz, xtopmlthick, zgate, w);\n"
t = sub(t, a, a + "    const double fd = frzrh::donorFactor(d2m_transfer_gate, f);   // S98 GATE3\n", "dc3")
t = sub(t, "        const double totmobile = f * dsum;\n", "        const double totmobile = fd * dsum;\n", "dc4")
t = sub(t, "for (int k = 0; k < 4; k++) { const double c = f * dnr[il][k]; *dp[k] -= c; mc[k] += c; }",
        "for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c; }", "dc5")
a = "void Soil_Bgc::afterIntegration() {\n"
t = sub(t, a, a + "  if (frzrh::nrel == 1 && this->nfeed == 1) {   // S98 FRZRH (ii): frozen-part RH above the table releases N (pool N:C) into a held pool; to AVLN at thaw\n"
        "    const int nl = std::min(cd->m_soil.numsl, (int)frzrh::NL);\n"
        "    const double zt = rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr);\n"
        "    for (int i = 0; i < nl; i++) {\n"
        "      const double rh = bd->m_soi2a.rhrawc[i] + bd->m_soi2a.rhsoma[i] + bd->m_soi2a.rhsompr[i] + bd->m_soi2a.rhsomcr[i];\n"
        "      const double c = bd->m_sois.rawc[i] + bd->m_sois.soma[i] + bd->m_sois.sompr[i] + bd->m_sois.somcr[i];\n"
        "      frzrh::nrelLayer(rh, tfd_thawshare[i], fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], zt), c, bd->m_sois.orgn[i], frzrh::hold[i], bd->m_sois.avln[i], ed->m_sois.ts[i] > 0.0);\n"
        "    }\n"
        "    for (int i = nl; i < frzrh::NL; i++) { if (frzrh::hold[i] != 0.0 && nl > 0) { bd->m_sois.avln[nl - 1] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } }   // removed layers: held N to the deepest AVLN\n"
        "  }\n", "after")
wr("Soil_Bgc.cpp", t)
# ---------------- ModelData
t = rd("ModelData.cpp")
a = '#include "../include/SinkBudget2.h"\n'
t = sub(t, a, a + '#include "../include/FrozenGate98.h"\n', "minc")
t = sub(t, "    if (!bnf::valid_int(dg, 0, 2)) {\n      std::cerr << \"FATAL: model_settings.d2m_transfer_gate must be 0 (legacy), 1 (thaw-gated) or 2 (off)\" << std::endl;\n",
        "    if (!frzrh::validGate(dg)) {   // S98: 3 = gate-1 receivers with the full gate-0 donor amount\n      std::cerr << \"FATAL: model_settings.d2m_transfer_gate must be 0 (legacy), 1 (thaw-gated), 2 (off) or 3 (thaw-gated receivers, full donor amount)\" << std::endl;\n", "mgate")
a = "    if (err.empty() && sinkbud2::tau > 0.0) { std::cerr << \"SINKBUD2 (section 97): sink_budget_tau \" << sinkbud2::tau << \" (n_extract_tau \" << n_extract_tau << \" unchanged)\" << std::endl; }\n"
t = sub(t, a, a + "    {   // S98 FRZRH: rh_deep_frozen_mode, rh_frozen_nrelease (default 0)\n"
        "      const std::string e98 = frzrh::parse(controldata[\"model_settings\"], thawfrac_decomp, frzrh::deep_mode, frzrh::nrel);\n"
        "      if (!e98.empty()) { std::cerr << e98 << std::endl; exit(EXIT_FAILURE); }\n"
        "      for (int i = 0; i < frzrh::NL; i++) { frzrh::hold[i] = 0.0; } frzrh::yin = frzrh::yout = 0.0; frzrh::yrs = 0;\n"
        "      if (frzrh::deep_mode == 1) { std::cerr << \"FRZRH (section 98): rh_deep_frozen_mode 1 (no frozen respiration below the permafrost table)\" << std::endl; }\n"
        "      if (frzrh::nrel == 1) { std::cerr << \"FRZRH (section 98): rh_frozen_nrelease 1 (frozen-part N held, to AVLN at thaw; held pool not in the restart)\" << std::endl; }\n"
        "    }\n", "mfrz")
wr("ModelData.cpp", t)
# ---------------- Cohort
t = rd("Cohort.cpp")
a = '#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97)\n'
t = sub(t, a, a + '#include "../include/FrozenGate98.h"   // S98\n', "cinc")
t = sub(t, "    if ((md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2) && md->get_envmodule()) {",
        "    if ((md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2 || frzrh::deep_mode != 0 || frzrh::nrel != 0) && md->get_envmodule()) {", "c906")
t = sub(t, "  restartdata.d2m_ald_prevyr = (md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2) ? cd.d2m_ald_prevyr : MISSING_D;",
        "  restartdata.d2m_ald_prevyr = (md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2 || frzrh::deep_mode != 0 || frzrh::nrel != 0) ? cd.d2m_ald_prevyr : MISSING_D;", "c2790")
a = "  soilbgc.afterIntegration();\n"
t = sub(t, a, a + "  if (frzrh::nrel == 1 && currmind == 11) { fprintf(stderr, \"FRZN %ld %.12g %.12g %.12g\\n\", frzrh::yrs++, frzrh::holdTotal(), frzrh::yin, frzrh::yout); frzrh::yin = 0.0; frzrh::yout = 0.0; }   // S98 FRZRH (ii): year-end held N, in, out\n", "cfrzn")
wr("Cohort.cpp", t)
print("patched OK")
