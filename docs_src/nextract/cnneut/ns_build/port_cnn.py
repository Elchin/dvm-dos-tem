#!/usr/bin/env python3
"""Section 52: n_cut_cn_neutral (default 0 = off, bit-identical). Applies the same patch to a dvmdostem tree that
already has the section 50 veg_rm_n_release patch (usage: port_cnn.py TREE). Anchors asserted unique; refuses to
run twice."""
import sys
from pathlib import Path
R = Path(sys.argv[1])
assert "n_cut_cn_neutral" not in (R / "include/ModelData.h").read_text(), "already patched"
assert "veg_rm_n_release" in (R / "include/ModelData.h").read_text(), "needs the section 50 patch"
def sub(f, old, new, count=1):
    p = R / f; t = p.read_text(); assert t.count(old) == count, (f, old[:60], t.count(old))
    p.write_text(t.replace(old, new))
DOC = """// n_cut_cn_neutral (section 52, WORK_NOTES_hg_t2; default 0 = off, legacy, bit-identical): under
// n_uptake_shared_cap >= 2 the per-layer budget is applied after the vegetation integration and each PFT's excess
// extraction is debited from its N pools (applyUptakeCut -> nushare::debitUptake / debitBounded): labile uptake
// first, then STRUCTURAL N pro rata, with no change to C. That leaves tissue N-poor (CMT06 Sphag leaf C:N 1.55 x
// demand, section 51). With 1, every structural-N amount dN_i the debit takes from part i also removes the growth
// C that N would have built, dC_i = dN_i x c2neven_i, capped at the part's positive NPP this month and at its C
// pool (so no pool or NPP goes negative). The removed C is booked as growth that did not happen, the same way the
// in-month N limitation does it (Vegetation_Bgc::deltanfeed, npp = innpp x reduction): npp_i -= dC_i, growth
// respiration rg_i -= min(rg_i, frg x dC_i), gpp_i -= dC_i + that rg reduction, C_i -= dC_i. So GPP - RM - RG = NPP
// and dC_veg = NPP - litterfall still hold, the C never enters the vegetation (less GPP), and N is unchanged
// (the debit itself is untouched). The labile-pool part of the debit and the NSTARVE debt repayment remove no C.
// Refs: none for this rule (model bookkeeping choice, section 51 diagnosis); the N-limited NPP reduction it mirrors
// is the TEM scheme (McGuire et al. 1992, doi:10.1029/92GB00219)."""
sub("include/ModelData.h", "  int veg_rm_n_release = 0;   // 0 (default, legacy) or 1\n",
    "  int veg_rm_n_release = 0;   // 0 (default, legacy) or 1\n" + "\n".join("  " + l for l in DOC.splitlines()) + "\n  int n_cut_cn_neutral = 0;   // 0 (default, legacy) or 1\n")
sub("src/ModelData.cpp", """    std::cerr << "FATAL: model_settings veg_rm_n_release must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
""", """    std::cerr << "FATAL: model_settings veg_rm_n_release must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  // n_cut_cn_neutral (section 52), default 0 = off (legacy). See ModelData.h / Vegetation_Bgc.h.
  n_cut_cn_neutral = controldata["model_settings"].get("n_cut_cn_neutral", 0).asInt();
  if (n_cut_cn_neutral < 0 || n_cut_cn_neutral > 1) {
    std::cerr << "FATAL: model_settings n_cut_cn_neutral must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
""")
sub("include/Vegetation_Bgc.h", "                           double nresorb[], int n);\n", "                           double nresorb[], int n);\n" + "\n".join("  " + l for l in DOC.splitlines()) + """
  static int n_cut_cn_neutral;
  static bool cnn_diag;   // env CNN_DIAG: yearly CNN stderr lines also with the switch off (diagnostic only)
  // Pure helper (unit-tested): for sw == 1 and every part with s0[i] - s1[i] > 0 (structural N the cut removed)
  // and c2n[i] > 0: dC = min((s0-s1) x c2n, max(0, npp), max(0, c)); c -= dC; npp -= dC; drg = min(max(0, rg),
  // frg x dC); rg -= drg; gpp -= dC + drg; nneut[i] = dC / c2n (the N whose growth C was removed). Returns the
  // total C removed; sw != 1: no-op, 0.
  static double cutCNNeutral(int sw, const double s0[], const double s1[], const double c2n[], double frg, int n,
                             double c[], double npp[], double gpp[], double rg[], double nneut[]);
  double cnn_strn_yr = 0.0, cnn_nneut_yr = 0.0, cnn_crem_yr = 0.0, cnn_call0 = 0.0;   // section 52 diag
  bool cnn_have0 = false;
  void cnnYearEnd(int ip);
""")
sub("src/Vegetation_Bgc.cpp", "int Vegetation_Bgc::veg_rm_n_release = 0;      // section 50, default off (legacy)\n",
    """int Vegetation_Bgc::veg_rm_n_release = 0;      // section 50, default off (legacy)
int Vegetation_Bgc::n_cut_cn_neutral = 0;      // section 52, default off (legacy)
bool Vegetation_Bgc::cnn_diag = false;
double Vegetation_Bgc::cutCNNeutral(int sw, const double s0[], const double s1[], const double c2n[], double frg, int n,
                                    double c[], double npp[], double gpp[], double rg[], double nneut[]) {   // see .h
  if (sw != 1) { return 0.0; }
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    nneut[i] = 0.0;
    const double dn = s0[i] - s1[i];
    if (!(dn > 0.0) || !(c2n[i] > 0.0)) { continue; }
    double dc = dn * c2n[i];
    if (dc > npp[i]) { dc = (npp[i] > 0.0) ? npp[i] : 0.0; }
    if (dc > c[i]) { dc = (c[i] > 0.0) ? c[i] : 0.0; }
    if (!(dc > 0.0)) { continue; }
    double drg = frg * dc;
    if (drg > rg[i]) { drg = (rg[i] > 0.0) ? rg[i] : 0.0; }
    c[i] -= dc; npp[i] -= dc; rg[i] -= drg; gpp[i] -= dc + drg;
    nneut[i] = dc / c2n[i]; tot += dc;
  }
  return tot;
}
void Vegetation_Bgc::cnnYearEnd(int ip) {   // section 52 yearly stderr line (switch on, or env CNN_DIAG)
  const double cflux = bd->y_a2v.nppall - bd->y_v2soi.ltrfalcall - bd->y_v2soi.mossdeathc;
  const double cres = cnn_have0 ? (bd->y_vegs.call - cnn_call0) - cflux : 0.0;
  const double gres = bd->y_a2v.gppall - bd->y_v2a.rmall - bd->y_v2a.rgall - bd->y_a2v.nppall;
  fprintf(stderr, "CNN y=%ld ip=%d strncut=%.9g nneut=%.9g crem=%.9g cres=%.9g gres=%.9g have0=%d\\n", ndebt_year, ip,
          cnn_strn_yr, cnn_nneut_yr, cnn_crem_yr, cres, gres, cnn_have0 ? 1 : 0);
  cnn_call0 = bd->y_vegs.call; cnn_have0 = true; cnn_strn_yr = 0.0; cnn_nneut_yr = 0.0; cnn_crem_yr = 0.0;
}
""")
sub("src/Vegetation_Bgc.cpp", """  if (!(cut > 0.0)) { return; }
  if (n_uptake_shared_cap == 3) {   // NSTARVE: bounded debit, unpaid rest -> N debt""", """  if (!(cut > 0.0)) { return; }
  const bool cnn = (n_cut_cn_neutral == 1 || cnn_diag);   // section 52
  double cnn_s0[NUM_PFT_PART];
  if (cnn) { for (int i = 0; i < NUM_PFT_PART; i++) { cnn_s0[i] = bd->m_vegs.strn[i]; } }
  if (n_uptake_shared_cap == 3) {   // NSTARVE: bounded debit, unpaid rest -> N debt""")
sub("src/Vegetation_Bgc.cpp", """  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);
  }
""", """  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);
  }
  if (cnn) {   // section 52: n_cut_cn_neutral (diag accumulation also with the switch off under CNN_DIAG)
    double nneut[NUM_PFT_PART] = {0.0};
    for (int i = 0; i < NUM_PFT_PART; i++) { const double d = cnn_s0[i] - bd->m_vegs.strn[i]; if (d > 0.0) { cnn_strn_yr += d; } }
    if (n_cut_cn_neutral == 1) {
      const double crem = cutCNNeutral(1, cnn_s0, bd->m_vegs.strn, bgcpar.c2neven, calpar.frg, NUM_PFT_PART,
                                       bd->m_vegs.c, bd->m_a2v.npp, bd->m_a2v.gpp, bd->m_v2a.rg, nneut);
      if (crem > 0.0) {
        cnn_crem_yr += crem;
        bd->m_vegs.call = 0.; bd->m_a2v.nppall = 0.; bd->m_a2v.gppall = 0.; bd->m_v2a.rgall = 0.;
        for (int i = 0; i < NUM_PFT_PART; i++) {
          cnn_nneut_yr += nneut[i];
          bd->m_vegs.call += bd->m_vegs.c[i]; bd->m_a2v.nppall += bd->m_a2v.npp[i];
          bd->m_a2v.gppall += bd->m_a2v.gpp[i]; bd->m_v2a.rgall += bd->m_v2a.rg[i];
        }
      }
    }
  }
""")
sub("src/Cohort.cpp", "  Vegetation_Bgc::veg_rm_n_release = modeldatapointer->veg_rm_n_release;   // section 50 (default 0)\n",
    "  Vegetation_Bgc::veg_rm_n_release = modeldatapointer->veg_rm_n_release;   // section 50 (default 0)\n"
    "  Vegetation_Bgc::n_cut_cn_neutral = modeldatapointer->n_cut_cn_neutral;   // section 52 (default 0)\n"
    "  Vegetation_Bgc::cnn_diag = (getenv(\"CNN_DIAG\") != NULL);   // section 52 diag (stderr only)\n")
sub("src/Cohort.cpp", "          if (Vegetation_Bgc::n_uptake_shared_cap == 3) { vegbgc[ip].debtYearEnd(ip); }   // NSTARVE\n",
    "          if (Vegetation_Bgc::n_uptake_shared_cap == 3) { vegbgc[ip].debtYearEnd(ip); }   // NSTARVE\n"
    "          if (Vegetation_Bgc::n_cut_cn_neutral == 1 || Vegetation_Bgc::cnn_diag) { vegbgc[ip].cnnYearEnd(ip); }   // section 52\n")
print("patched", R)
