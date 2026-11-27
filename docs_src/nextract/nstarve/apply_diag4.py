#!/usr/bin/env python3
"""NX4 per-PFT veg give-up diagnostic (DIAGNOSTIC COPIES ONLY; never applied to wt/prod_wt).
usage: apply_diag4.py TREE   (TREE = a copy of wt or prod_wt)
- Cohort.cpp veg loop: snapshot each PFT's state before integration; when vegintegrator[ip].blackhole_count
  increases, print NX4GU with month, PFT, give-up time, the pool that was negative, pre/post state, fluxes,
  N demand estimate and the previous month's v2 debit. NX4CUT for every v2 debit (before/after pools).
- Integrator.cpp: the mode-2 floor fix can be switched off with env NX4_NOFIX=1 (to reproduce v2 in the same binary).
stderr only; model state is not touched."""
import sys, re
T = sys.argv[1]
c = open(f"{T}/src/Cohort.cpp").read()
assert "NX4GU" not in c
helper = r'''
// ---- NX4 diagnostic (copy only) ----
static const char* nx4name(int k) {
  static char b[16];
  if (k < 0) return "none";
  if (k < Integrator::I_STRN) { snprintf(b, 16, "VEGC%d", k); return b; }
  if (k < Integrator::I_LABN) { snprintf(b, 16, "STRN%d", k - Integrator::I_STRN); return b; }
  if (k == Integrator::I_LABN) return "LABN";
  if (k == Integrator::I_DEADC) return "DEADC";
  if (k == Integrator::I_DEADN) return "DEADN";
  snprintf(b, 16, "idx%d", k); return b;
}
static long nx4_m = -1;
static double nx4_prevcut[NUM_PFT] = {0.0};
static void nx4pools(std::ostream &o, const vegstate_bgc &v) {
  o << " labn=" << v.labn;
  for (int i = 0; i < NUM_PFT_PART; i++) o << " strn" << i << "=" << v.strn[i];
  for (int i = 0; i < NUM_PFT_PART; i++) o << " c" << i << "=" << v.c[i];
  o << " deadc=" << v.deadc << " deadn=" << v.deadn;
}
// ---- end NX4 ----
'''
i = c.index("void Cohort::updateMonthly_Bgc(")
c = c[:i] + helper + c[i:]
old = "      vegbgc[ip].prepareIntegration(md->get_nfeed());\n      vegintegrator[ip].updateMonthlyVbgc();\n"
assert c.count(old) == 1
new = ("      if (ip == 0) { ++nx4_m; }   // NX4 diag\n"
       "      vegstate_bgc nx4pre = bd[ip].m_vegs; const int nx4bh = vegintegrator[ip].blackhole_count;   // NX4 diag\n"
       + old +
       "      if (vegintegrator[ip].blackhole_count > nx4bh) {   // NX4 diag: veg give-up this month\n"
       "        double innpp = 0, npp = 0, ltn = 0, ltc = 0, nrs = 0, nmb = 0, ndem = 0, ex = 0;\n"
       "        for (int i = 0; i < NUM_PFT_PART; i++) { innpp += bd[ip].m_a2v.innpp[i]; npp += bd[ip].m_a2v.npp[i]; ltn += bd[ip].m_v2soi.ltrfaln[i]; ltc += bd[ip].m_v2soi.ltrfalc[i];\n"
       "          nrs += bd[ip].m_v2v.nresorb[i]; nmb += bd[ip].m_v2v.nmobil[i];\n"
       "          if (nx4pre.c[i] > 0) ndem += std::max(0.0, (double)bd[ip].m_a2v.innpp[i]) * nx4pre.strn[i] / nx4pre.c[i]; }\n"
       "        for (int il = 0; il < MAX_SOI_LAY; il++) { if (bd[ip].m_soi2v.nextract[il] > 0 && bd[ip].m_soi2v.nextract[il] < 1e9) ex += bd[ip].m_soi2v.nextract[il]; }\n"
       "        std::cerr << \"NX4GU m=\" << nx4_m << \" mo=\" << currmind << \" ip=\" << ip << \" frac=\" << vegintegrator[ip].monthFractionDone()\n"
       "                  << \" pool=\" << nx4name(vegintegrator[ip].last_reject_pool) << \" negpool=\" << nx4name(vegintegrator[ip].last_negpool) << \" PRE\";\n"
       "        nx4pools(std::cerr, nx4pre); std::cerr << \" POST\"; nx4pools(std::cerr, bd[ip].m_vegs);\n"
       "        std::cerr << \" innpp=\" << innpp << \" npp=\" << npp << \" ltrfaln=\" << ltn << \" ltrfalc=\" << ltc << \" nresorb=\" << nrs << \" nmobil=\" << nmb\n"
       "                  << \" innuptake=\" << bd[ip].m_soi2v.innuptake << \" lnuptake=\" << bd[ip].m_soi2v.lnuptake << \" snuptake=\" << bd[ip].m_soi2v.snuptakeall\n"
       "                  << \" nextract=\" << ex << \" ndemand_est=\" << ndem << \" prevcut=\" << nx4_prevcut[ip] << std::endl;\n"
       "      }\n")
c = c.replace(old, new)
old2 = "          vegbgc[ip].applyUptakeCut(cut2[ip]);\n"
assert c.count(old2) == 1
c = c.replace(old2, "          { const double l0 = bd[ip].m_vegs.labn, s0 = bd[ip].m_vegs.strnall;   // NX4 diag\n" + old2 +
    "            std::cerr << \"NX4CUT m=\" << nx4_m << \" mo=\" << currmind << \" ip=\" << ip << \" cut=\" << cut2[ip] << \" labn0=\" << l0 << \" strnall0=\" << s0 << \" labn1=\" << bd[ip].m_vegs.labn << \" strnall1=\" << bd[ip].m_vegs.strnall << std::endl; }\n")
# prevcut bookkeeping: reset at start of the v2 block, set after cut
old3 = "      const int ns = nushare::scaleLayers(NUM_PFT, nl, ex2, b2, cut2);\n"
assert c.count(old3) == 1
c = c.replace(old3, old3 + "      for (int ip = 0; ip < NUM_PFT; ip++) { nx4_prevcut[ip] = cut2[ip]; }   // NX4 diag\n")
open(f"{T}/src/Cohort.cpp", "w").write(c)
g = open(f"{T}/src/Integrator.cpp").read()
o = "  if (Vegetation_Bgc::n_uptake_shared_cap == 2) {   // NEXTRACT2 fix"
assert g.count(o) == 1
g = g.replace(o, "  if (Vegetation_Bgc::n_uptake_shared_cap == 2 && !getenv(\"NX4_NOFIX\")) {   // NX4 diag toggle; NEXTRACT2 fix")
if "#include <cstdlib>" not in g: g = "#include <cstdlib>\n" + g
open(f"{T}/src/Integrator.cpp", "w").write(g)
print("patched", T)
