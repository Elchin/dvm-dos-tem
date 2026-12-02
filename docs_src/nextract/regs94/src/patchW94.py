#!/usr/bin/env python3
"""Section 94 (SINKBUD): patch src/Soil_Bgc.cpp and src/ModelData.cpp. usage: patchW94.py SRC_DIR -> <file>.new. Every anchor exactly once."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag):
    n = t.count(old)
    if n != 1: sys.exit(f"anchor {tag}: {n}")
    return t.replace(old, new)
p = os.path.join(d, "Soil_Bgc.cpp"); t = open(p).read()
t = sub(t, '#include "../include/AvlnPool.h"      // AVLNPOOL (section 90, T2): pooled organic-horizon immobilisation limit (default off)\n',
        '#include "../include/AvlnPool.h"      // AVLNPOOL (section 90, T2): pooled organic-horizon immobilisation limit (default off)\n'
        '#include "../include/SinkBudget.h"    // SINKBUD (section 94): shared per-layer AVLN sink budget (default off)\n', "inc")
t = sub(t, "    double perc_d[MAX_SOI_LAY] = {0.0};   // AVLNPERC (section 90, T1): AVLN advection with infiltration water (see include/AvlnPerc.h)\n",
        "    double perc_d[MAX_SOI_LAY] = {0.0};   // AVLNPERC (section 90, T1): AVLN advection with infiltration water (see include/AvlnPerc.h)\n"
        "    double perc_f[MAX_SOI_LAY] = {0.0};   // SINKBUD (section 94): T1 outflow per layer (only filled with n_sink_budget 1)\n", "pd")
t = sub(t, "      avlnperc::layerDelta(nsl, pf, perc_d);\n    }\n",
        "      avlnperc::layerDelta(nsl, pf, perc_d);\n"
        "      if (sinkbud::mode == 1) { for (int i = 0; i < nsl; i++) { perc_f[i] = pf[i]; } }   // SINKBUD (section 94)\n"
        "    }\n"
        "    double sb_phi[MAX_SOI_LAY] = {0.0}, sb_rx[MAX_SOI_LAY] = {0.0}, sb_d2[MAX_SOI_LAY] = {0.0};   // SINKBUD (section 94, see include/SinkBudget.h)\n"
        "    if (sinkbud::mode == 1) {\n"
        "      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n"
        "      bool inp[MAX_SOI_LAY] = {false};\n"
        "      if (avlnpool::mode == 1) {   // same pool membership as deltan (AvlnPool.h poolMask, same inputs)\n"
        "        bool unf[MAX_SOI_LAY]; double zt[MAX_SOI_LAY];\n"
        "        for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }\n"
        "        avlnpool::poolMask(nsl, cd->m_soil.type, unf, zt, avlnpool::maxdepth, inp);\n"
        "      }\n"
        "      double sb_a[MAX_SOI_LAY];\n"
        "      for (int i = 0; i < nsl; i++) {\n"
        "        sb_a[i] = tmp_sois.avln[i];\n"
        "        if (bd->m_v2soi.rtlfalfrac[i] > 0. || n_rootless_fix == 2) {   // the layers where the loop below takes the extraction from AVLN\n"
        "          sb_rx[i] = nxLimiterOn() ? limitedExtraction(rtnextract[i], tmp_sois.avln[i], n_extract_tau) : rtnextract[i];\n"
        "        }\n"
        "        if (inp[i] && i < avlnpool::NX) { const double v = del_soi2soi.netnmin[i] + avlnpool::xfer[i]; if (v < 0.0) { sb_d2[i] = -v; } }\n"
        "      }\n"
        "      sinkbud::budget(nsl, sb_a, sb_rx, sb_d2, perc_f, sb_phi, n_extract_tau);   // perc_f scaled in place\n"
        "      if (avlnperc::mode == 1) { avlnperc::layerDelta(nsl, perc_f, perc_d); }   // scaled T1 transfer (still sums to 0)\n"
        "    }\n", "perc")
t = sub(t, "      if (avlnpool::mode == 1 && il < avlnpool::NX && avlnpool::xfer[il] != 0.0) { del_sois.avln[il] += avlnpool::xfer[il]; }   // AVLNPOOL (section 90, T2): within-pool AVLN draw (sums to 0)\n",
        "      if (avlnpool::mode == 1 && il < avlnpool::NX && avlnpool::xfer[il] != 0.0) { del_sois.avln[il] += avlnpool::xfer[il]; }   // AVLNPOOL (section 90, T2): within-pool AVLN draw (sums to 0)\n"
        "      if (sinkbud::mode == 1 && il < MAX_SOI_LAY) {   // SINKBUD (section 94): unpaid extraction + T2 draw stay in AVLN, taken from ORGN of the layer\n"
        "        const double back = sinkbud::payback(sb_phi[il], sb_rx[il], sb_d2[il]);\n"
        "        if (back != 0.0) { del_sois.avln[il] += back; del_sois.orgn[il] -= back; }\n"
        "      }\n", "loop")
open(p + ".new", "w").write(t)
p = os.path.join(d, "ModelData.cpp"); t = open(p).read()
t = sub(t, '#include "../include/AvlnPool.h"\n', '#include "../include/AvlnPool.h"\n#include "../include/SinkBudget.h"\n', "minc")
t = sub(t, "    if (err.empty()) { err = avlnpool::parse(controldata[\"model_settings\"], resc::mode, avlnpool::mode, avlnpool::maxdepth); }\n",
        "    if (err.empty()) { err = avlnpool::parse(controldata[\"model_settings\"], resc::mode, avlnpool::mode, avlnpool::maxdepth); }\n"
        "    if (err.empty()) { err = sinkbud::parse(controldata[\"model_settings\"], avlnperc::mode, avlnpool::mode, sinkbud::mode); }   // SINKBUD (section 94)\n"
        "    if (err.empty() && sinkbud::mode == 1) { std::cerr << \"SINKBUD (section 94): n_sink_budget 1 (shared per-layer AVLN sink budget, tau = n_extract_tau)\" << std::endl; }\n", "mparse")
open(p + ".new", "w").write(t)
print("patched OK")
