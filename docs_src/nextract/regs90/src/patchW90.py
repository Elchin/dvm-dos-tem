#!/usr/bin/env python3
"""Section 90: patch src/Soil_Bgc.cpp and src/ModelData.cpp (T1 AVLNPERC, T2 AVLNPOOL, T4 FNSPLIT). usage: patchW90.py SRC_DIR
Every anchor must match exactly once; the patched file is written to <file>.new (caller moves it). No deletions."""
import sys, os
d = sys.argv[1]
def sub(t, old, new, tag):
    n = t.count(old)
    if n != 1: sys.exit(f"anchor {tag}: {n} matches")
    return t.replace(old, new)

p = os.path.join(d, "Soil_Bgc.cpp"); t = open(p).read()
a = '#include "../include/RescaleMode.h"'
line = [l for l in t.splitlines() if l.startswith(a)]
if len(line) != 1: sys.exit("anchor inc")
t = sub(t, line[0] + "\n", line[0] + "\n"
  '#include "../include/FnlossSplit.h"   // FNSPLIT (section 90, T4): fnloss overland / drainage factors (default 1 = legacy)\n'
  '#include "../include/AvlnPerc.h"      // AVLNPERC (section 90, T1): AVLN advection between layers (default off)\n'
  '#include "../include/AvlnPool.h"      // AVLNPOOL (section 90, T2): pooled organic-horizon immobilisation limit (default off)\n'
  'static_assert(avlnpool::NX >= MAX_SOI_LAY, "avlnpool::NX must cover MAX_SOI_LAY");\n', "inc")

# T2: split per layer (thawed part, the same inputs as getNetmin) when the pool is on
t = sub(t, "    double winn_fz[MAX_SOI_LAY] = {0.0};",
  "    double pool_ge[MAX_SOI_LAY] = {0.0}, pool_ie[MAX_SOI_LAY] = {0.0};   // AVLNPOOL (section 90): thawed-part gross / immobilisation by layer\n"
  "    double winn_fz[MAX_SOI_LAY] = {0.0};", "pool_arr")
t = sub(t, "      totnetnmin += del_soi2soi.netnmin[i];\n    }\n\n    //m_soi2v.nuptake IS calculated",
  "      if (avlnpool::mode == 1) {   // AVLNPOOL (section 90, T2): gross / immobilisation split of the thawed-part net (same inputs as getNetmin)\n"
  "        const bool tf = (thawfrac_decomp == 1);\n"
  "        const double rh_u = tf ? rhsum * tfd_thawshare[i] : rhsum;\n"
  "        const double ts_u = tf ? ((tfd_thawshare[i] > 0.0) ? 1.0 : ed->m_sois.ts[i]) : ed->m_sois.ts[i];\n"
  "        double gp, ip;\n"
  "        bageq::split(nimmob, totc, tmp_sois.orgn[i], rh_u, bgcpar.nmincnsoil, decay, calpar.micbnup, ts_u, gp, ip, pool_ge[i], pool_ie[i]);\n"
  "      }\n\n"
  "      totnetnmin += del_soi2soi.netnmin[i];\n    }\n\n    //m_soi2v.nuptake IS calculated", "pool_split")
old_resc = ("    if (resc::mode == 1) {   // RESC (section 85): immobilising layers limited by their own AVLN; the column-wide rescale below is skipped\n"
            "      totnetnmin = limitImmobilisation(del_soi2soi.netnmin, tmp_sois.avln, cd->m_soil.numsl, n_extract_tau);\n    }\n")
t = sub(t, old_resc,
  "    if (resc::mode == 1 && avlnpool::mode == 1) {   // AVLNPOOL (section 90, T2): pooled limit over the thawed organic horizon (see include/AvlnPool.h)\n"
  "      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n"
  "      bool unf[MAX_SOI_LAY], inp[MAX_SOI_LAY]; double zt[MAX_SOI_LAY];\n"
  "      for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }\n"
  "      const int np = avlnpool::poolMask(nsl, cd->m_soil.type, unf, zt, avlnpool::maxdepth, inp);\n"
  "      double pI = 0.0, pG = 0.0, pA = 0.0;\n"
  "      for (int i = 0; i < nsl; i++) {\n"
  "        if (inp[i]) { pI += std::max(0.0, pool_ie[i]); pG += std::max(0.0, pool_ge[i]); pA += std::max(0.0, tmp_sois.avln[i]); }\n"
  "        else if (del_soi2soi.netnmin[i] < 0.0) { del_soi2soi.netnmin[i] = -limitedExtraction(-del_soi2soi.netnmin[i], tmp_sois.avln[i], n_extract_tau); }   // outside the pool: mode-1 own-AVLN limit\n"
  "      }\n"
  "      const double pD = pI - pG;   // net demand of the pool on AVLN\n"
  "      const double pS = (np > 0 && pD > 0.0) ? pD - limitedExtraction(pD, pA, n_extract_tau) : 0.0;   // shortfall\n"
  "      avlnpool::share(nsl, inp, pool_ie, tmp_sois.avln, pS, del_soi2soi.netnmin, avlnpool::xfer);\n"
  "      totnetnmin = 0.0;\n"
  "      for (int i = 0; i < cd->m_soil.numsl; i++) { totnetnmin += del_soi2soi.netnmin[i]; }\n"
  "    } else if (resc::mode == 1) {   // RESC (section 85): immobilising layers limited by their own AVLN; the column-wide rescale below is skipped\n"
  "      totnetnmin = limitImmobilisation(del_soi2soi.netnmin, tmp_sois.avln, cd->m_soil.numsl, n_extract_tau);\n    }\n", "resc")
# T4
t = sub(t, "        del_soi2l.avlnlost = dzavln / totdzliq * bgcpar.fnloss\n                             * ed->m_soi2l.qdrain;",
           "        del_soi2l.avlnlost = dzavln / totdzliq * bgcpar.fnloss * fnls::drain   // FNSPLIT (section 90): x 1.0 by default (exact)\n                             * ed->m_soi2l.qdrain;", "t4d")
t = sub(t, "                              * bgcpar.fnloss * ed->m_soi2l.qover;",
           "                              * bgcpar.fnloss * fnls::over * ed->m_soi2l.qover;   // FNSPLIT (section 90): x 1.0 by default (exact)", "t4o")
# T1 fluxes (current state) before the deltastate layer loop
t = sub(t, "    double nsb_nin = 0.0, nsb_ndr = 0.0;   // VEGLEAK2 diag\n",
  "    double perc_d[MAX_SOI_LAY] = {0.0};   // AVLNPERC (section 90, T1): AVLN advection with infiltration water (see include/AvlnPerc.h)\n"
  "    if (avlnperc::mode == 1) {\n"
  "      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n"
  "      bool unf[MAX_SOI_LAY]; double zt[MAX_SOI_LAY], pf[MAX_SOI_LAY];\n"
  "      for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }\n"
  "      avlnperc::fluxes(nsl, tmp_sois.avln, ed->m_sois.liq, unf, zt, ed->m_soi2l.qinfl, ed->m_soi2l.qover, avlnperc::r, avlnperc::maxdepth, pf);\n"
  "      avlnperc::layerDelta(nsl, pf, perc_d);\n"
  "    }\n"
  "    double nsb_nin = 0.0, nsb_ndr = 0.0;   // VEGLEAK2 diag\n", "t1flux")
t = sub(t, "      if (nsb_on) { nsb_nin += ninput; nsb_ndr += ndrain; }   // VEGLEAK2 diag\n",
  "      if (avlnperc::mode == 1 && perc_d[il] != 0.0) { del_sois.avln[il] += perc_d[il]; }   // AVLNPERC (section 90, T1): between-layer transfer (sums to 0)\n"
  "      if (avlnpool::mode == 1 && il < avlnpool::NX && avlnpool::xfer[il] != 0.0) { del_sois.avln[il] += avlnpool::xfer[il]; }   // AVLNPOOL (section 90, T2): within-pool AVLN draw (sums to 0)\n"
  "      if (nsb_on) { nsb_nin += ninput; nsb_ndr += ndrain; }   // VEGLEAK2 diag\n", "t1apply")
open(p + ".new", "w").write(t)

p = os.path.join(d, "ModelData.cpp"); t = open(p).read()
line = [l for l in t.splitlines() if l.startswith('#include "../include/RescaleMode.h"')]
if len(line) != 1: sys.exit("anchor md inc")
t = sub(t, line[0] + "\n", line[0] + "\n#include \"../include/FnlossSplit.h\"\n#include \"../include/AvlnPerc.h\"\n#include \"../include/AvlnPool.h\"\n", "mdinc")
i = t.find("resc::parse(")
if i < 0 or t.count("resc::parse(") != 1: sys.exit("anchor resc::parse")
j = t.find("\n  }\n", i)
if j < 0: sys.exit("anchor resc block end")
j += len("\n  }\n")
blk = ("  {  // FNSPLIT / AVLNPERC / AVLNPOOL (section 90): default 1.0 / off / off; see include/FnlossSplit.h, AvlnPerc.h, AvlnPool.h\n"
       "    std::string err = fnls::parse(controldata[\"model_settings\"], fnls::over, fnls::drain);\n"
       "    if (err.empty()) { err = avlnperc::parse(controldata[\"model_settings\"], avlnperc::mode, avlnperc::r, avlnperc::qmode, avlnperc::maxdepth); }\n"
       "    if (err.empty()) { err = avlnpool::parse(controldata[\"model_settings\"], resc::mode, avlnpool::mode, avlnpool::maxdepth); }\n"
       "    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n"
       "    if (fnls::over != 1.0 || fnls::drain != 1.0) { std::cerr << fnls::report(fnls::over, fnls::drain) << std::endl; }   // T4: both factors reported\n"
       "  }\n")
t = t[:j] + blk + t[j:]
open(p + ".new", "w").write(t)
print("patched OK")
