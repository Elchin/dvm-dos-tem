import sys
from pathlib import Path
W = Path(sys.argv[1])
def sub1(f, old, new):
    p = W / f; s = p.read_text(); assert s.count(old) == 1, (f, old[:70], s.count(old)); p.write_text(s.replace(old, new, 1)); print("patched", f)
sub1("include/ModelData.h", "  int diag_layer_nstate;\n",
"  int diag_layer_nstate;\n"
"  // NIMMOB_THAWSHARE (section 71): model_settings.nimmob_thawshare (0 = legacy, default, bit-identical;\n"
"  // 1 = getNimmob uses the same thawed-part moisture scalar as decomposition (knmoist of sws_th = thawedPartSws,\n"
"  // no extra factor: the flux already carries the thawed share through rh); 2 = nimmob multiplied by the layer\n"
"  // thawed share tfd_thawshare (literal, double counts the thawed share in the flux; for comparison only).\n"
"  // Integers 0/1/2 only, else FATAL; 1 and 2 need thawfrac_decomp = 1.\n"
"  int nimmob_thawshare;\n")
s = (W / "src/ModelData.cpp").read_text()
i = s.index("  // v5q-rh-frozen"); assert i > 0
new = ('  {  // NIMMOB_THAWSHARE (section 71): immobilisation scalar set follows the thawfrac_decomp decomposition scalars\n'
'    Json::Value nt = controldata["model_settings"].get("nimmob_thawshare", 0);\n'
'    if (!bnf::valid_int(nt, 0, 2)) {\n'
'      std::cerr << "FATAL: model_settings.nimmob_thawshare must be 0 (legacy), 1 (thawed-part moisture scalar) or 2 (nimmob x thawed share)" << std::endl;\n'
'      exit(EXIT_FAILURE);\n'
'    }\n'
'    nimmob_thawshare = nt.asInt();\n'
'    if (nimmob_thawshare != 0 && thawfrac_decomp != 1) {\n'
'      std::cerr << "FATAL: model_settings.nimmob_thawshare != 0 requires thawfrac_decomp = 1 (it uses the thawed fraction and share of that modifier)" << std::endl;\n'
'      exit(EXIT_FAILURE);\n'
'    }\n'
'  }\n')
(W / "src/ModelData.cpp").write_text(s[:i] + new + s[i:]); print("patched src/ModelData.cpp parse")
sub1("src/ModelData.cpp", "  thawfrac_moist_mode = 0; // v5q-thawfrac-lmoist (sws/f)\n", "  thawfrac_moist_mode = 0; // v5q-thawfrac-lmoist (sws/f)\n  nimmob_thawshare = 0; // NIMMOB_THAWSHARE (legacy)\n")
sub1("include/Soil_Bgc.h", "  int thawfrac_moist_mode = 0;\n",
"  int thawfrac_moist_mode = 0;\n"
"  // NIMMOB_THAWSHARE (section 71): model_settings.nimmob_thawshare (0/1/2, see ModelData.h; 1 and 2 need\n"
"  // thawfrac_decomp = 1). 0 = legacy getNimmob arguments (code path unchanged).\n"
"  int nimmob_thawshare = 0;\n"
"  // pure helpers (unit-tested): ksoil argument of getNimmob. mode 1 and a partly thawed layer (0 < fthaw < 1):\n"
"  // (sws_th)^3 with sws_th = thawedPartSws(sws, fthaw, moist_mode), the same arithmetic as getKnsoilmoist;\n"
"  // otherwise the legacy knmoist unchanged. nimmobScale: thawshare for mode 2, else 1.\n"
"  static double nimmobKsoil(const double knmoist_legacy, const double sws, const double fthaw, const int mode, const int moist_mode);\n"
"  static double nimmobScale(const double thawshare, const int mode);\n")
sub1("src/Soil_Bgc.cpp", "double Soil_Bgc::thawfracModifier(const double fthaw, const double ts, const double sws,\n                                  double & thawshare) {\n",
"// NIMMOB_THAWSHARE (section 71), see Soil_Bgc.h. Refs: as thawfrac_decomp (Koven et al. 2013, doi:10.5194/bg-10-7109-2013).\n"
"double Soil_Bgc::nimmobKsoil(const double knmoist_legacy, const double sws, const double fthaw, const int mode, const int moist_mode) {\n"
"  if (mode != 1 || !(fthaw > 0.0 && fthaw < 1.0)) { return knmoist_legacy; }\n"
"  const double s = thawedPartSws(sws, fthaw, moist_mode);\n"
"  return (s > 0.) ? pow(s, 3.0) : 0.;   // as getKnsoilmoist\n"
"}\n\n"
"double Soil_Bgc::nimmobScale(const double thawshare, const int mode) {\n"
"  return (mode == 2) ? thawshare : 1.0;\n"
"}\n\n"
"double Soil_Bgc::thawfracModifier(const double fthaw, const double ts, const double sws,\n                                  double & thawshare) {\n")
sub1("src/Soil_Bgc.cpp",
"      double nimmob = getNimmob(ed->m_sois.liq[i], totc,\n                                tmp_sois.orgn[i], tmp_sois.avln[i],\n                                bd->m_soid.knmoist[i], bgcpar.kn2);\n",
"      double ksn = bd->m_soid.knmoist[i];\n"
"      if (nimmob_thawshare == 1) {   // NIMMOB_THAWSHARE 1: thawed-part moisture scalar, as decomposition\n"
"        ksn = nimmobKsoil(ksn, ed->m_soid.sws[i], thawFraction(ed->m_sois.frozenfrac[i], ed->m_sois.ts[i]),\n"
"                          nimmob_thawshare, thawfrac_moist_mode);\n"
"      }\n"
"      double nimmob = getNimmob(ed->m_sois.liq[i], totc,\n                                tmp_sois.orgn[i], tmp_sois.avln[i],\n                                ksn, bgcpar.kn2);\n"
"      if (nimmob_thawshare == 2) { nimmob *= nimmobScale(tfd_thawshare[i], nimmob_thawshare); }   // NIMMOB_THAWSHARE 2\n")
sub1("src/Cohort.cpp", "  soilbgc.thawfrac_moist_mode = md->thawfrac_moist_mode; // v5q-thawfrac-lmoist (0 = sws/f)\n",
"  soilbgc.thawfrac_moist_mode = md->thawfrac_moist_mode; // v5q-thawfrac-lmoist (0 = sws/f)\n  soilbgc.nimmob_thawshare = md->nimmob_thawshare;       // NIMMOB_THAWSHARE (0 = legacy)\n")
