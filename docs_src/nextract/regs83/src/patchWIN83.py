#!/usr/bin/env python3
"""§83 WINN: apply the winter_nmin v1 source patch to a tree root (argv[1]); asserts every anchor occurs exactly once; refuses a second application.
usage: patchWIN83.py ROOT HEADER_SRC"""
import sys, shutil
from pathlib import Path
root = Path(sys.argv[1]); hdr = Path(sys.argv[2])
def sub(rel, old, new, cnt=1):
    p = root / rel; s = p.read_text(); assert s.count(old) == cnt, (rel, old[:60], s.count(old)); p.write_text(s.replace(old, new))
dst = root / "include/WinterNmin.h"; assert not dst.exists(), "already patched"; shutil.copy2(hdr, dst)
# ModelData.cpp: include + parse
sub("src/ModelData.cpp", '#include "../include/BagEq.h"   // BAGEQ (section 80)\n', '#include "../include/BagEq.h"   // BAGEQ (section 80)\n#include "../include/WinterNmin.h"   // WINTERN (section 83)\n')
sub("src/ModelData.cpp", "  // v5q-gpp-fleaf: gpp_fleaf_mode (0 = legacy, default; 1 = GPP x fleaf, all PFTs; 2 = non-woody PFTs only).\n",
'''  {  // WINTERN (section 83): winter_nmin / winter_nimmob_mode (0 = off, default), see include/WinterNmin.h
    const std::string werr = winn::parse(controldata["model_settings"], thawfrac_decomp, nimmob_thawshare, winn::mode, winn::nimmob_mode);
    if (!werr.empty()) { std::cerr << werr << std::endl; exit(EXIT_FAILURE); }
  }
  // v5q-gpp-fleaf: gpp_fleaf_mode (0 = legacy, default; 1 = GPP x fleaf, all PFTs; 2 = non-woody PFTs only).
''')
# Cohort.cpp: include + prevyr ALD conditions
sub("src/Cohort.cpp", '#include "../include/BagEq.h"   // BAGEQ (section 80)\n', '#include "../include/BagEq.h"   // BAGEQ (section 80)\n#include "../include/WinterNmin.h"   // WINTERN (section 83)\n')
sub("src/Cohort.cpp", "if ((md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0) && md->get_envmodule()) {", "if ((md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2) && md->get_envmodule()) {")
sub("src/Cohort.cpp", "restartdata.d2m_ald_prevyr = (md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0) ? cd.d2m_ald_prevyr : MISSING_D;", "restartdata.d2m_ald_prevyr = (md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2) ? cd.d2m_ald_prevyr : MISSING_D;")
# Soil_Bgc.cpp
sub("src/Soil_Bgc.cpp", '#include "../include/BagEq.h"   // BAGEQ (section 80): default-off output-only diagnostic\n', '#include "../include/BagEq.h"   // BAGEQ (section 80): default-off output-only diagnostic\n#include "../include/WinterNmin.h"   // WINTERN (section 83): default-off frozen-layer N mineralisation\n')
sub("src/Soil_Bgc.cpp", "    totnetnmin = 0.0;\n\n    for(int i=0; i<cd->m_soil.numsl; i++) {\n      double totc = tmp_sois.rawc[i] +",
"""    totnetnmin = 0.0;
    // WINTERN (section 83): permafrost table for the seasonally frozen layer weight (winter_nmin 2), see include/WinterNmin.h
    const double winn_zt = (winn::mode == 2) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;

    for(int i=0; i<cd->m_soil.numsl; i++) {
      double totc = tmp_sois.rawc[i] +""")
sub("src/Soil_Bgc.cpp", "      if (bageq::on && i < bageq::NL) {   // BAGEQ (section 80): read-only split of the net just computed (same inputs as getNetmin)\n",
"""      // WINTERN (section 83): N of the frozen part of the layer's decomposition (default off: winn::mode == 0 skips this block)
      double fz_gp = 0.0, fz_ip = 0.0, fz_ge = 0.0, fz_ie = 0.0, fz_rh = 0.0;
      if (winn::mode != 0 && thawfrac_decomp == 1) {
        const double wfz = winn::layerWeight(winn::mode, fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], winn_zt));
        fz_rh = rhsum * (1.0 - tfd_thawshare[i]) * wfz;
        if (fz_rh > 0.0) {
          const double ksn_fz = winn::nimmobKsoil(winn::nimmob_mode, bd->m_soid.knmoist[i], bgcpar.rhmoistfrozen);
          const double h2o_fz = winn::nimmobWater(winn::nimmob_mode, ed->m_sois.liq[i], ed->m_sois.ice[i]);
          const double nimmob_fz = getNimmob(h2o_fz, totc, tmp_sois.orgn[i], tmp_sois.avln[i], ksn_fz, bgcpar.kn2);
          del_soi2soi.netnmin[i] += getNetmin(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil,
                                              decay, calpar.micbnup, 1.0);
          if (bageq::on) { bageq::split(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0, fz_gp, fz_ip, fz_ge, fz_ie); }
        } else { fz_rh = 0.0; }
      }

      if (bageq::on && i < bageq::NL) {   // BAGEQ (section 80): read-only split of the net just computed (same inputs as getNetmin)
""")
sub("src/Soil_Bgc.cpp", "        bageq::cur[bageq::NET_RAW][i] = del_soi2soi.netnmin[i]; bageq::cur[bageq::RH_USED][i] = rh_u;\n",
"""        bageq::cur[bageq::GROSS_PLAIN][i] += fz_gp; bageq::cur[bageq::IMMOB_PLAIN][i] += fz_ip;   // WINTERN: frozen part added to the split sums
        bageq::cur[bageq::GROSS_EFF][i] += fz_ge;   bageq::cur[bageq::IMMOB_EFF][i] += fz_ie;
        bageq::cur[bageq::NET_RAW][i] = del_soi2soi.netnmin[i]; bageq::cur[bageq::RH_USED][i] = rh_u + fz_rh;
""")
print("patched", root)
