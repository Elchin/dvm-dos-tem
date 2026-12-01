#!/usr/bin/env python3
"""ROOTTF (section 74): default-off 'roots to the thaw front' = N-uptake access of graminoid PFTs to unrooted layers at the
thaw front. Applies to a source tree root (p74 build tree, then wt). Every anchor must match exactly once."""
import sys, os
R = sys.argv[1]
def sub(path, old, new, count=1):
    p = os.path.join(R, path); s = open(p).read()
    assert s.count(old) == count, (path, old[:60], s.count(old))
    open(p, "w").write(s.replace(old, new))

# ---- ModelData.h
sub("include/ModelData.h", "  int nimmob_thawshare;\n", """  int nimmob_thawshare;
  // ROOTTF (section 74): model_settings.roottf_access (0 = off, default, bit-identical; a in (0, 1] = N-uptake access of the
  // selected PFTs to unrooted layers at the thaw front, as an equivalent root fraction in the layer weight of
  // Vegetation_Bgc::getNuptake, see there). roottf_pft_mask: bit ip set = PFT ip may use the access (default 6 = PFT 1, 2 =
  // sedges, grasses of CMT05/06). roottf_fthaw_min: minimum thawed fraction of the layer (default 0.05); roottf_liq_min:
  // minimum liquid water of the layer, kg m-2 (default 1). roottf_access > 0 requires n_rootless_fix 2 (a rootless layer must
  // accept the extraction in Soil_Bgc::deltastate, else N is created); invalid values are FATAL.
  double roottf_access;
  int roottf_pft_mask;
  double roottf_fthaw_min;
  double roottf_liq_min;
""")
# ---- ModelData.cpp
sub("src/ModelData.cpp", "  nimmob_thawshare = 0; // NIMMOB_THAWSHARE (legacy)\n", """  nimmob_thawshare = 0; // NIMMOB_THAWSHARE (legacy)
  roottf_access = 0.0; roottf_pft_mask = 6; roottf_fthaw_min = 0.05; roottf_liq_min = 1.0;   // ROOTTF (off)
""")
sub("src/ModelData.cpp", """    nimmob_thawshare = nt.asInt();
""", """    nimmob_thawshare = nt.asInt();
""")  # anchor check only
# ROOTTF parse: after the nimmob block; find the end of that block by the statement that follows it
anchor = """    if (nimmob_thawshare != 0 && thawfrac_decomp != 1) {
      std::cerr << "FATAL: model_settings.nimmob_thawshare != 0 requires thawfrac_decomp = 1 (it uses the thawed fraction and share of that modifier)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
"""
sub("src/ModelData.cpp", anchor, anchor + """  {  // ROOTTF (section 74): uptake access of graminoid PFTs to unrooted layers at the thaw front (default off)
    const Json::Value ms = controldata["model_settings"];
    roottf_access = 0.0; roottf_pft_mask = 6; roottf_fthaw_min = 0.05; roottf_liq_min = 1.0;
    if (ms.isMember("roottf_access")) {
      const Json::Value v = ms["roottf_access"];
      if (!v.isNumeric() || !(v.asDouble() >= 0.0 && v.asDouble() <= 1.0)) {
        std::cerr << "FATAL: model_settings.roottf_access must be a number in [0, 1] (0 = off)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_access = v.asDouble();
    }
    if (ms.isMember("roottf_pft_mask")) {
      const Json::Value v = ms["roottf_pft_mask"];
      if (!v.isInt() || v.asInt() < 0 || v.asInt() > 1023) {
        std::cerr << "FATAL: model_settings.roottf_pft_mask must be an integer bit mask in [0, 1023] (bit ip = PFT ip)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_pft_mask = v.asInt();
    }
    if (ms.isMember("roottf_fthaw_min")) {
      const Json::Value v = ms["roottf_fthaw_min"];
      if (!v.isNumeric() || !(v.asDouble() > 0.0 && v.asDouble() <= 1.0)) {
        std::cerr << "FATAL: model_settings.roottf_fthaw_min must be a number in (0, 1]" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_fthaw_min = v.asDouble();
    }
    if (ms.isMember("roottf_liq_min")) {
      const Json::Value v = ms["roottf_liq_min"];
      if (!v.isNumeric() || !(v.asDouble() >= 0.0)) {
        std::cerr << "FATAL: model_settings.roottf_liq_min must be a number >= 0 (kg m-2)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_liq_min = v.asDouble();
    }
    if (roottf_access > 0.0 && n_rootless_fix != 2) {
      std::cerr << "FATAL: model_settings.roottf_access > 0 requires n_rootless_fix 2 (a rootless layer must accept the extraction)" << std::endl; exit(EXIT_FAILURE);
    }
  }
""")
# ---- Vegetation_Bgc.h
sub("include/Vegetation_Bgc.h", "  static int n_uptake_shared_cap;\n", """  static int n_uptake_shared_cap;
  // ROOTTF (section 74), see ModelData.h: access a > 0 gives PFTs in roottf_pft_mask a layer weight a x AVLN x liq (the form of a
  // rooted layer with frootfrac replaced by a) in the distribution fracnuptake of getNuptake, for the layers selected by roottfGate.
  // The PFT's demand is unchanged (root-zone sums over rooted layers only) and the weights are normalised together with the rooted
  // ones, so the sum of the layer extraction is still the uptake: a re-partition, no new N. 0 = off (code path not entered).
  static double roottf_access, roottf_fthaw_min, roottf_liq_min;
  static int roottf_pft_mask;
  bool rtf_gate[MAX_SOI_LAY] = {false};   // layers that had the access in the last getNuptake (diagnostic)
  // state-based gate: layers below the deepest rooted layer of this PFT, with thawed fraction >= roottf_fthaw_min and liquid water
  // >= roottf_liq_min, and at most one layer above the deepest such layer (the thaw-front layer and the thawed layer above it).
  void roottfGate(bool gate[]) const;
""")
# ---- Vegetation_Bgc.cpp
sub("src/Vegetation_Bgc.cpp", "int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)\n",
"""int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)
double Vegetation_Bgc::roottf_access = 0.0, Vegetation_Bgc::roottf_fthaw_min = 0.05, Vegetation_Bgc::roottf_liq_min = 1.0;   // ROOTTF (off)
int Vegetation_Bgc::roottf_pft_mask = 6;
""")
sub("src/Vegetation_Bgc.cpp", """    sumrootavln +=fracnuptake[il];
  }
""", """    sumrootavln +=fracnuptake[il];
  }

  // ROOTTF (section 74): access of this PFT to unrooted layers at the thaw front. Layer weight a x AVLN x liq (as a rooted layer,
  // frootfrac -> a); demand above is unchanged; normalised below with the rooted weights (sum of nextract = uptake, N conserved).
  // Refs: thaw-front root presence and uptake: Keuper et al. 2017, doi:10.1111/gcb.13804 (Rubus chamaemorus roots at the thaw front;
  // 15N uptake there by R. chamaemorus and Eriophorum vaginatum, end of season to spring). The value of a, the gate and the
  // PFT choice: no published source, unconstrained.
  if (roottf_access > 0.0) {
    bool g[MAX_SOI_LAY];
    roottfGate(g);
    for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) {
      rtf_gate[il] = g[il];
      if (g[il] && bd->m_sois.avln[il] > 0.0 && ed->m_sois.liq[il] > 0.0) {
        fracnuptake[il] = roottf_access * bd->m_sois.avln[il] * ed->m_sois.liq[il];
        sumrootavln += fracnuptake[il];
      }
    }
  }
""")
sub("src/Vegetation_Bgc.cpp", "void Vegetation_Bgc::setCohortLookup(CohortLookup* chtlup) {", """void Vegetation_Bgc::roottfGate(bool gate[]) const {   // ROOTTF (section 74), see Vegetation_Bgc.h
  const int nl = (cd->m_soil.numsl < MAX_SOI_LAY) ? cd->m_soil.numsl : MAX_SOI_LAY;
  for (int il = 0; il < MAX_SOI_LAY; il++) { gate[il] = false; }
  if (!(roottf_access > 0.0) || cd->m_veg.nonvascular[ipft] != 0 || ipft < 0 || ipft > 9 || !((roottf_pft_mask >> ipft) & 1)) { return; }
  int lastroot = -1;
  for (int il = 0; il < nl; il++) { if (cd->m_soil.frootfrac[il][ipft] > 0.0) { lastroot = il; } }
  if (lastroot < 0) { return; }
  bool ok[MAX_SOI_LAY];
  int front = -1;
  for (int il = 0; il < nl; il++) {
    ok[il] = false;
    if (il <= lastroot || cd->m_soil.type[il] <= 0) { continue; }
    const double f = Soil_Bgc::thawFraction(ed->m_sois.frozenfrac[il], ed->m_sois.ts[il]);
    ok[il] = (f >= roottf_fthaw_min) && (ed->m_sois.liq[il] >= roottf_liq_min);
    if (ok[il]) { front = il; }
  }
  if (front < 0) { return; }
  for (int il = front - 1; il <= front; il++) { if (il > lastroot && ok[il]) { gate[il] = true; } }
}

void Vegetation_Bgc::setCohortLookup(CohortLookup* chtlup) {""")
# ---- Cohort.cpp: settings and diagnostic
sub("src/Cohort.cpp", "  Vegetation_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;  // NEXTRACT (c)\n",
"""  Vegetation_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;  // NEXTRACT (c)
  Vegetation_Bgc::roottf_access = modeldatapointer->roottf_access;               // ROOTTF (0 = off)
  Vegetation_Bgc::roottf_pft_mask = modeldatapointer->roottf_pft_mask;
  Vegetation_Bgc::roottf_fthaw_min = modeldatapointer->roottf_fthaw_min;
  Vegetation_Bgc::roottf_liq_min = modeldatapointer->roottf_liq_min;
""")
sub("src/Cohort.cpp", 'kdsomcr,ltrfcn_q_mean,ltrfcn_q_n,nextract,nextract_org\\n";', 'kdsomcr,ltrfcn_q_mean,ltrfcn_q_n,nextract,nextract_org,nextract_rtf,fthaw\\n";')
sub("src/Cohort.cpp", "    double fr = 0.0, nex = 0.0, nexo = 0.0;\n", "    double fr = 0.0, nex = 0.0, nexo = 0.0, nexr = 0.0;\n")
sub("src/Cohort.cpp", "      if (cd.m_veg.vegcov[ip] > 0.) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; }\n",
"      if (cd.m_veg.vegcov[ip] > 0.) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; if (vegbgc[ip].rtf_gate[il]) { nexr += bd[ip].m_soi2v.nextract[il]; } }\n")
sub("src/Cohort.cpp", "%d,%.9g,%.9g\\n\",\n             yrcnt,", "%d,%.9g,%.9g,%.9g,%.6g\\n\",\n             yrcnt,")
sub("src/Cohort.cpp", "soilbgc.bgcpar.kdsomcr[il], qm, qn, nex, nexo);", "soilbgc.bgcpar.kdsomcr[il], qm, qn, nex, nexo, nexr, Soil_Bgc::thawFraction(edall->m_sois.frozenfrac[il], edall->m_sois.ts[il]));")
print("patched", R)
