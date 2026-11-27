#!/usr/bin/env python3
"""NEXTRACT (c) patch: model_settings.n_uptake_shared_cap (0 = off, default, bit-identical). usage: apply_sc.py WORKTREE
Applies to feat/hg-nextract (Hg branch) and to a 29f26b5d copy (anchors identical)."""
import sys, shutil
from pathlib import Path
W = Path(sys.argv[1]); P = Path(__file__).parent
def sub(p, old, new, cnt=1):
    f = W / p; s = f.read_text()
    assert s.count(old) == cnt, (p, old[:70], s.count(old)); f.write_text(s.replace(old, new))
shutil.copy(P / "NUptakeShare.h", W / "include/NUptakeShare.h")
# ---- ModelData
sub("include/ModelData.h", "  int n_extract_limiter, soil_giveup_retry, soil_giveup_diag;\n",
"""  int n_extract_limiter, soil_giveup_retry, soil_giveup_diag;
  // NEXTRACT (c): model_settings.n_uptake_shared_cap (0 = legacy, default; 1 = one 0.95 x AVLN budget per soil layer
  // shared pro rata by all PFTs + layer-limited soil-side extraction). See NUptakeShare.h.
  int n_uptake_shared_cap;
""")
sub("src/ModelData.cpp", """  soil_giveup_diag  = controldata["model_settings"].get("soil_giveup_diag", 0).asInt();\n""",
"""  soil_giveup_diag  = controldata["model_settings"].get("soil_giveup_diag", 0).asInt();
  // NEXTRACT (c): n_uptake_shared_cap, 0 = off (legacy, default). Refs: see NUptakeShare.h.
  n_uptake_shared_cap = controldata["model_settings"].get("n_uptake_shared_cap", 0).asInt();
  if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 1) {
    std::cerr << "FATAL: model_settings n_uptake_shared_cap must be 0 (legacy) or 1 (shared per-layer uptake budget)" << std::endl;
    exit(EXIT_FAILURE);
  }
""")
sub("src/ModelData.cpp", "n_extract_limiter = 0; soil_giveup_retry = 0; soil_giveup_diag = 0; n_extract_tau = 0.2; n_netnmin_rescale_guard = 0; // v5n (off)\n",
    "n_extract_limiter = 0; soil_giveup_retry = 0; soil_giveup_diag = 0; n_extract_tau = 0.2; n_netnmin_rescale_guard = 0; // v5n (off)\n  n_uptake_shared_cap = 0; // NEXTRACT (c) (off)\n")
# ---- Vegetation_Bgc
sub("include/Vegetation_Bgc.h", "  int n_nonvasc_extract = 1;   // v5o default (was 0)\n",
"""  int n_nonvasc_extract = 1;   // v5o default (was 0)
  // NEXTRACT (c): model_settings.n_uptake_shared_cap (0 = legacy, default). See NUptakeShare.h. With 1, Cohort
  // computes each PFT's share of the per-layer budget before the vegetation integration (sharedCapDemand +
  // nushare::allocate) and sets sc_active / sc_cap (g/m2/month) / sc_frac[] (layer split of the extraction);
  // deltanfeed then uses sc_cap instead of the PFT's own 0.95 x AVLN cap and keeps the total soil uptake rate
  // (snuptake + lnuptake) <= sc_cap, and afterIntegration splits the extraction by sc_frac.
  static int n_uptake_shared_cap;
  static long long sc_months, sc_bound_months;   // diagnostics (stderr summary only)
  static double sc_demand_total, sc_alloc_total;  // diagnostics: sum of PFT demands / allocations (g/m2)
  bool sc_active = false;
  double sc_cap = 0.0;
  double sc_frac[MAX_SOI_LAY] = {0.0};
  // month-start uncapped uptake demand (g/m2/month) and legacy extraction weights w[il] of this PFT;
  // returns -1 if the PFT does not take part (non-vascular with n_nonvasc_extract 0). No state change
  // (fracnuptake is recomputed with the same inputs by deltanfeed).
  double sharedCapDemand(double w[]);
""")
sub("src/Vegetation_Bgc.cpp", "Vegetation_Bgc::Vegetation_Bgc() {\n",
"""int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)
long long Vegetation_Bgc::sc_months = 0, Vegetation_Bgc::sc_bound_months = 0;
double Vegetation_Bgc::sc_demand_total = 0.0, Vegetation_Bgc::sc_alloc_total = 0.0;

// NEXTRACT (c): see Vegetation_Bgc.h / NUptakeShare.h.
double Vegetation_Bgc::sharedCapDemand(double w[]) {
  for (int il = 0; il < MAX_SOI_LAY; il++) { w[il] = 0.0; }
  double d = 0.0;
  if (cd->m_veg.nonvascular[ipft] == 0) {
    d = getNuptake(cd->m_vegd.ffoliage[ipft], getRaq10(ed->m_atms.ta), bgcpar.knuptake, calpar.nmax);
    for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) { w[il] = fracnuptake[il]; }
  } else {
    if (n_nonvasc_extract != 1) { return -1.0; }
    d = calpar.nmax * cd->m_vegd.ffoliage[ipft];
    double ws = 0.0;
    for (int pass = 0; pass < 2 && ws <= 0.; pass++) {
      for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) {
        w[il] = 0.;
        if ((pass == 1 || cd->m_soil.type[il] <= 1) && bd->m_sois.avln[il] > 0. && ed->m_sois.liq[il] > 0.) {
          w[il] = bd->m_sois.avln[il] * ed->m_sois.liq[il];
        }
        ws += w[il];
      }
    }
  }
  return (d > 0.0) ? d : 0.0;
}

Vegetation_Bgc::Vegetation_Bgc() {
""")
sub("src/Vegetation_Bgc.cpp", "    // Adjust innuptake based on the soil available N.\n    if (cd->m_veg.nonvascular[ipft] == 0) {\n",
"""    // Adjust innuptake based on the soil available N.
    if (sc_active) {
      // NEXTRACT (c): this PFT's share of the per-layer budget replaces its own 0.95 x AVLN cap.
      if (del_soi2v.innuptake > sc_cap) {
        del_soi2v.innuptake = sc_cap;
      }
    } else if (cd->m_veg.nonvascular[ipft] == 0) {
""")
sub("src/Vegetation_Bgc.cpp", "    // end of nfeed\n",
"""    if (sc_active) {
      // NEXTRACT (c): total soil uptake rate (structural + labile) <= sc_cap (the N-unlimited branch can set
      // snuptake from NPP/C:N above the capped innuptake); labile first, then structural pro rata.
      double s = 0.0;
      for (int i = 0; i < NUM_PFT_PART; i++) { s += del_soi2v.snuptake[i]; }
      if (s + del_soi2v.lnuptake > sc_cap) {
        if (s <= sc_cap) {
          del_soi2v.lnuptake = sc_cap - s;
        } else {
          const double f = (s > 0.0) ? sc_cap / s : 0.0;
          for (int i = 0; i < NUM_PFT_PART; i++) { del_soi2v.snuptake[i] *= f; }
          del_soi2v.lnuptake = 0.0;
        }
      }
    }
    // end of nfeed
""")
sub("src/Vegetation_Bgc.cpp", """      if (ws > 0.) {
        for (int il=0; il<cd->m_soil.numsl; il++) { bd->m_soi2v.nextract[il] = tempnuptake * w[il] / ws; }
      }
    }
""", """      if (ws > 0.) {
        for (int il=0; il<cd->m_soil.numsl; il++) { bd->m_soi2v.nextract[il] = tempnuptake * w[il] / ws; }
      }
    }
    if (sc_active) {  // NEXTRACT (c): split by this PFT's per-layer allocation (sum over PFTs <= 0.95 x AVLN_l)
      for (int il=0; il<cd->m_soil.numsl && il<MAX_SOI_LAY; il++) { bd->m_soi2v.nextract[il] = tempnuptake * sc_frac[il]; }
    }
""")
# ---- Soil_Bgc
sub("include/Soil_Bgc.h", "  static int n_extract_limiter;\n",
    "  static int n_extract_limiter;\n  // NEXTRACT (c): model_settings.n_uptake_shared_cap (0 = legacy). 1 = layer-limited extraction (nushare::distribute)\n  // instead of the raw per-layer extraction when the total exceeds the column AVLN. See NUptakeShare.h.\n  static int n_uptake_shared_cap;\n")
sub("src/Soil_Bgc.cpp", "int Soil_Bgc::n_extract_limiter = 0;",
    "int Soil_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)\nint Soil_Bgc::n_extract_limiter = 0;")
sub("src/Soil_Bgc.cpp", '#include "../include/Soil_Bgc.h"\n', '#include "../include/Soil_Bgc.h"\n#include "../include/NUptakeShare.h"   // NEXTRACT (c)\n')
sub("src/Soil_Bgc.cpp", """        } else {
          for (int i=0; i<cd->m_soil.numsl; i++) {
            rtnextract[i] = bd->m_soi2v.nextract[i];
          }
        }
""", """        } else if (n_uptake_shared_cap == 1) {
          // NEXTRACT (c): keep a per-layer limit (fill every layer to its AVLN, spread only the rest). See NUptakeShare.h.
          double exl[MAX_SOI_LAY], avl[MAX_SOI_LAY];
          const int nn = (cd->m_soil.numsl < MAX_SOI_LAY) ? cd->m_soil.numsl : MAX_SOI_LAY;
          for (int i=0; i<nn; i++) { exl[i] = bd->m_soi2v.nextract[i]; avl[i] = bd->m_sois.avln[i]; }
          nushare::distribute(nn, exl, avl, rtnextract);
        } else {
          for (int i=0; i<cd->m_soil.numsl; i++) {
            rtnextract[i] = bd->m_soi2v.nextract[i];
          }
        }
""")
# ---- Cohort
sub("src/Cohort.cpp", "  Integrator::soil_negpool_fix = modeldatapointer->soil_negpool_fix;   // Fix NP (v5q-negpool)\n",
"""  Integrator::soil_negpool_fix = modeldatapointer->soil_negpool_fix;   // Fix NP (v5q-negpool)
  Vegetation_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;  // NEXTRACT (c)
  Soil_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;        // NEXTRACT (c)
""")
s = (W / "src/Cohort.cpp").read_text()
first_inc = s.index("#include")
(W / "src/Cohort.cpp").write_text(s[:first_inc] + '#include "../include/NUptakeShare.h"   // NEXTRACT (c)\n' + s[first_inc:])
sub("src/Cohort.cpp", "  // vegetation BGC module calling\n  for (int ip=0; ip<NUM_PFT; ip++) {\n",
"""  // NEXTRACT (c) n_uptake_shared_cap 1: share one 0.95 x month-start AVLN budget per layer among all PFTs before
  // any PFT is integrated (the soil state does not change during the PFT loop). See NUptakeShare.h.
  if (Vegetation_Bgc::n_uptake_shared_cap == 1) {
    for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].sc_active = false; }
    if (md->get_nfeed()) {
      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
      double scd[NUM_PFT], scw[NUM_PFT * MAX_SOI_LAY], sca[NUM_PFT * MAX_SOI_LAY], scb[MAX_SOI_LAY];
      bool part[NUM_PFT];
      for (int il = 0; il < nl; il++) { scb[il] = 0.95 * std::max(0.0, (double)bdall->m_sois.avln[il]); }
      double dsum = 0.0;
      for (int ip = 0; ip < NUM_PFT; ip++) {
        part[ip] = false; scd[ip] = 0.0;
        for (int il = 0; il < nl; il++) { scw[ip * nl + il] = 0.0; }
        if (cd.m_veg.vegcov[ip] > 0.) {
          double wl[MAX_SOI_LAY];
          const double dd = vegbgc[ip].sharedCapDemand(wl);
          if (dd >= 0.0) {
            part[ip] = true; scd[ip] = dd; dsum += dd;
            for (int il = 0; il < nl; il++) { scw[ip * nl + il] = wl[il]; }
          }
        }
      }
      const double asum = nushare::allocate(NUM_PFT, nl, scd, scw, scb, sca);
      for (int ip = 0; ip < NUM_PFT; ip++) {
        if (!part[ip]) { continue; }
        double cap = 0.0;
        for (int il = 0; il < nl; il++) { cap += sca[ip * nl + il]; }
        vegbgc[ip].sc_active = true;
        vegbgc[ip].sc_cap = cap;
        for (int il = 0; il < MAX_SOI_LAY; il++) {
          vegbgc[ip].sc_frac[il] = (il < nl && cap > 0.0) ? sca[ip * nl + il] / cap : 0.0;
        }
      }
      ++Vegetation_Bgc::sc_months;
      if (asum < dsum * (1.0 - 1.0e-12)) { ++Vegetation_Bgc::sc_bound_months; }
      Vegetation_Bgc::sc_demand_total += dsum;
      Vegetation_Bgc::sc_alloc_total += asum;
    }
  }

  // vegetation BGC module calling
  for (int ip=0; ip<NUM_PFT; ip++) {
""")
# ---- Runner summary (stderr only)
sub("src/Runner.cpp", "  if (Integrator::soil_giveup_retry == 1 || Integrator::soil_giveup_diag == 1) {  // v5n\n",
"""  if (Vegetation_Bgc::n_uptake_shared_cap == 1) {  // NEXTRACT (c), stderr only (cumulative over the run)
    std::cerr << "NEXTRACT shared-cap summary: stage=" << stage << " months=" << Vegetation_Bgc::sc_months
              << " bound_months=" << Vegetation_Bgc::sc_bound_months
              << " demand_gm2=" << Vegetation_Bgc::sc_demand_total
              << " allocated_gm2=" << Vegetation_Bgc::sc_alloc_total << std::endl;
  }
  if (Integrator::soil_giveup_retry == 1 || Integrator::soil_giveup_diag == 1) {  // v5n
""")
print("applied", W)
