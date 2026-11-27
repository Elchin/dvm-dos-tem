#!/usr/bin/env python3
"""VEGLEAK (section 43) diagnostic, stderr only: monthly N budget of the vegetation and soil steps under
n_uptake_shared_cap == 3 when the environment variable NSBAL_DIAG is set (outputs unchanged; nothing when unset).
Line: NSB yr m gu sgu V0 V1 V2 S0 S1 up1 up2 litn nex nexo norg bnfd ain oin alost olost sdebt vdebt
  gu = bitmask of PFTs whose vegetation integrator gave up this month; sgu = soil safety net fired.
usage: diag_nsbal.py TREE"""
import sys
from pathlib import Path
t = Path(sys.argv[1]); p = t / "src/Cohort.cpp"; s = p.read_text()
def sub(a, b):
    global s; assert s.count(a) == 1, a; s = s.replace(a, b)
if "#include <cstdlib>" not in s:
    i = s.index("#include"); s = s[:i] + "#include <cstdlib>   // VEGLEAK diag (getenv)\n" + s[i:]
sub('  BOOST_LOG_NAMED_SCOPE("bgc");\n',
    '  BOOST_LOG_NAMED_SCOPE("bgc");\n'
    '  // VEGLEAK diagnostic (stderr only; env NSBAL_DIAG and n_uptake_shared_cap == 3): monthly veg/soil N budget\n'
    '  static const bool nsb = (getenv("NSBAL_DIAG") != NULL);\n'
    '  const bool nsb_on = nsb && Vegetation_Bgc::n_uptake_shared_cap == 3;\n'
    '  auto nsb_veg = [&]() { double v = 0.0; for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {\n'
    '      v += bd[ip].m_vegs.labn + bd[ip].m_vegs.deadn; for (int i = 0; i < NUM_PFT_PART; i++) { v += bd[ip].m_vegs.strn[i]; } } } return v; };\n'
    '  auto nsb_soi = [&]() { double v = bdall->m_sois.wdebrisn; for (int il = 0; il < cd.m_soil.numsl && il < MAX_SOI_LAY; il++) {\n'
    '      v += bdall->m_sois.orgn[il] + bdall->m_sois.avln[il]; } return v; };\n'
    '  auto nsb_up = [&]() { double v = 0.0; for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {\n'
    '      v += bd[ip].m_soi2v.snuptakeall + bd[ip].m_soi2v.lnuptake; } } return v; };\n'
    '  double nsb_v0 = 0.0, nsb_s0 = 0.0, nsb_v1 = 0.0, nsb_up1 = 0.0; int nsb_gu = 0;\n'
    '  if (nsb_on) { nsb_v0 = nsb_veg(); nsb_s0 = nsb_soi(); }\n')
sub('      vegbgc[ip].afterIntegration();\n',
    '      vegbgc[ip].afterIntegration();\n'
    '      if (nsb_on && vegintegrator[ip].monthFractionDone() < 1.0) { nsb_gu |= (1 << ip); }   // VEGLEAK diag\n')
sub('  if (Vegetation_Bgc::n_uptake_shared_cap >= 2) {   // 2 = v2, 3 = v2 + NSTARVE\n',
    '  if (nsb_on) { nsb_v1 = nsb_veg(); nsb_up1 = nsb_up(); }   // VEGLEAK diag\n'
    '  if (Vegetation_Bgc::n_uptake_shared_cap >= 2) {   // 2 = v2, 3 = v2 + NSTARVE\n')
sub('  soilbgc.afterIntegration();\n',
    '  soilbgc.afterIntegration();\n'
    '  if (nsb_on) {   // VEGLEAK diag line\n'
    '    double up2 = 0.0, litn = 0.0, nex = 0.0, nexo = 0.0, norg = 0.0, vdebt = 0.0;\n'
    '    for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {\n'
    '      up2 += bd[ip].m_soi2v.snuptakeall + bd[ip].m_soi2v.lnuptake; litn += bd[ip].m_v2soi.ltrfalnall + bd[ip].m_v2soi.mossdeathn;\n'
    '      norg += bd[ip].m_soi2v.norguptake; vdebt += vegbgc[ip].ndebt;\n'
    '      for (int il = 0; il < cd.m_soil.numsl && il < MAX_SOI_LAY; il++) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; } } }\n'
    '    fprintf(stderr, "NSB %d %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\\n",\n'
    '            (int)vegbgc[0].ndebt_year, currmind, nsb_gu, solintegrator.safetynet_fired ? 1 : 0, nsb_v0, nsb_v1, nsb_veg(), nsb_s0, nsb_soi(),\n'
    '            nsb_up1, up2, litn, nex, nexo, norg, soilbgc.bnf_veg_delivered, bdall->m_a2soi.avlninput, bdall->m_a2soi.orgninput,\n'
    '            bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, solintegrator.n_debt, vdebt);\n'
    '  }\n')
p.write_text(s); print("diag patched", t)
