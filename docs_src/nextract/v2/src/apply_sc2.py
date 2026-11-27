#!/usr/bin/env python3
"""NEXTRACT2: add n_uptake_shared_cap = 2 (split by ACTUAL uptake, post-hoc per-layer scaling) on top of the v1 patch.
usage: apply_sc2.py WORKTREE   (anchor based; each anchor must match exactly once)"""
import sys
from pathlib import Path
W = Path(sys.argv[1])
def sub(rel, old, new, count=1):
    p = W / rel; t = p.read_text(); n = t.count(old)
    assert n == count, f"{rel}: anchor found {n}x: {old[:70]!r}"
    p.write_text(t.replace(old, new))

# ---------- NUptakeShare.h ----------
sub("include/NUptakeShare.h",
"// NEXTRACT option (c): model_settings.n_uptake_shared_cap (0 = legacy, default, bit-identical; 1 = on).",
"""// NEXTRACT option (c): model_settings.n_uptake_shared_cap (0 = legacy, default, bit-identical; 1 = v1 claim-based
// pre-allocation (NOT for use: starves vascular PFTs, WORK_NOTES 35); 2 = v2 split by ACTUAL uptake, see below).
// v2 (NEXTRACT2): every PFT is integrated with its legacy uptake (own 0.95 x AVLN cap, own N-demand limits). Then,
// per soil layer l, if the summed actual extraction E_l = sum_p ex_pl exceeds B_l = 0.95 x month-start AVLN_l, every
// PFT's extraction on that layer is scaled by B_l / E_l (scaleLayers) and each PFT's monthly N uptake, and its
// vegetation N, are reduced by exactly the amount removed from its extraction (debitUptake: labile uptake first,
// then structural uptake pro rata; pools: labile N first up to what is there, then structural N pro rata). Layers
// within budget are untouched; plant uptake = soil extraction, N conserved. The soil side (B) is shared with v1.""")
sub("include/NUptakeShare.h", "}  // namespace nushare\n#endif",
"""// v2 (a): ex[p*nl + l] actual extraction (g/m2/month, negative treated as 0, scaled in place), B[l] budget.
// Adds what is removed from PFT p to cut[p] (cut must be zeroed by the caller). Returns the number of scaled layers.
inline int scaleLayers(const int np_in, const int nl_in, double ex[], const double B[], double cut[]) {
  const int np = (np_in < MAXP) ? np_in : MAXP;
  const int nl = (nl_in < MAXL) ? nl_in : MAXL;
  int ns = 0;
  for (int l = 0; l < nl; l++) {
    double E = 0.0;
    for (int p = 0; p < np; p++) { if (ex[p * nl + l] > 0.0) { E += ex[p * nl + l]; } }
    const double b = (B[l] > 0.0) ? B[l] : 0.0;
    if (!(E > b)) { continue; }
    const double f = b / E; ++ns;
    for (int p = 0; p < np; p++) {
      const double x = ex[p * nl + l];
      if (x > 0.0) { const double y = x * f; cut[p] += x - y; ex[p * nl + l] = y; }
    }
  }
  return ns;
}

// v2 (b): remove `cut` (>= 0) of one PFT's monthly uptake. Fluxes: labile uptake lnup first, then the structural
// uptakes snup[0..n-1] pro rata (to at most their sum). Pools: labile N labn first up to max(0, labn) and to the
// labile flux cut, the rest from structural N strn[] pro rata to strn (positive parts), any remainder from labn.
// The pool debit always equals cut (N conserved). Returns the flux cut actually applied (<= cut).
inline double debitUptake(const double cut, double &labn, double &lnup, double strn[], double snup[], const int n) {
  if (!(cut > 0.0)) { return 0.0; }
  const double fl = fmin(cut, fmax(0.0, lnup));
  lnup -= fl;
  double rest = cut - fl, S = 0.0;
  for (int i = 0; i < n; i++) { if (snup[i] > 0.0) { S += snup[i]; } }
  double fs = 0.0;
  if (rest > 0.0 && S > 0.0) {
    const double g = (rest < S) ? rest / S : 1.0;
    for (int i = 0; i < n; i++) { if (snup[i] > 0.0) { fs += snup[i] * g; snup[i] -= snup[i] * g; } }
  }
  const double a = fmin(fl, fmax(0.0, labn));
  labn -= a;
  double r = cut - a, T = 0.0;
  for (int i = 0; i < n; i++) { if (strn[i] > 0.0) { T += strn[i]; } }
  if (r > 0.0 && T > 0.0) {
    const double g = (r < T) ? r / T : 1.0, take = T * g;
    for (int i = 0; i < n; i++) { if (strn[i] > 0.0) { strn[i] -= strn[i] * g; } }
    r -= take;
  }
  if (r > 0.0) { labn -= r; }
  return fl + fs;
}

}  // namespace nushare
#endif""")

# ---------- ModelData ----------
sub("src/ModelData.cpp", "  if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 1) {\n    std::cerr << \"FATAL: model_settings n_uptake_shared_cap must be 0 (legacy) or 1 (shared per-layer uptake budget)\" << std::endl;",
"  if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 2) {\n    std::cerr << \"FATAL: model_settings n_uptake_shared_cap must be 0 (legacy), 1 (v1 claim-based shared budget) or 2 (v2 post-hoc per-layer scaling of actual uptake)\" << std::endl;")

# ---------- Vegetation_Bgc ----------
sub("include/Vegetation_Bgc.h", "  double sharedCapDemand(double w[]);",
"""  double sharedCapDemand(double w[]);
  // NEXTRACT2 (v2, n_uptake_shared_cap 2): after the month's integration, remove `cut` g/m2 of this PFT's soil N
  // uptake (fluxes and vegetation N, nushare::debitUptake) and refresh strnall / nall / snuptakeall. The caller
  // (Cohort) has already reduced bd->m_soi2v.nextract[] by the same amount.
  void applyUptakeCut(double cut);""")
sub("src/Vegetation_Bgc.cpp", "Vegetation_Bgc::Vegetation_Bgc() {",
"""void Vegetation_Bgc::applyUptakeCut(double cut) {  // NEXTRACT2 (v2), see Vegetation_Bgc.h / NUptakeShare.h
  if (!(cut > 0.0)) { return; }
  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);
  bd->m_vegs.strnall = 0.;
  bd->m_soi2v.snuptakeall = 0.;
  for (int i = 0; i < NUM_PFT_PART; i++) {
    bd->m_vegs.strnall += bd->m_vegs.strn[i];
    bd->m_soi2v.snuptakeall += bd->m_soi2v.snuptake[i];
  }
  bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
}

Vegetation_Bgc::Vegetation_Bgc() {""")

# ---------- Soil_Bgc / Runner ----------
sub("src/Soil_Bgc.cpp", "        } else if (n_uptake_shared_cap == 1) {", "        } else if (n_uptake_shared_cap >= 1) {")
sub("src/Runner.cpp", "  if (Vegetation_Bgc::n_uptake_shared_cap == 1) {  // NEXTRACT (c), stderr only (cumulative over the run)\n    std::cerr << \"NEXTRACT shared-cap summary: stage=\" << stage",
"  if (Vegetation_Bgc::n_uptake_shared_cap >= 1) {  // NEXTRACT (c), stderr only (cumulative over the run)\n    std::cerr << \"NEXTRACT shared-cap summary: mode=\" << Vegetation_Bgc::n_uptake_shared_cap << \" stage=\" << stage")

# ---------- Cohort ----------
sub("src/Cohort.cpp", """      vegbgc[ip].afterIntegration();
      bd[ip].veg_endOfMonth(currmind); // yearly data accumulation

      if(currmind==11) {
        vegbgc[ip].adapt_c2n_ratio_with_co2(ed->y_l2a.eet, ed->y_l2a.pet, 0.0, ed->y_atms.co2);
        //const double & yreet, const double & yrpet, const double & initco2, const double & currentco2
        bd[ip].veg_endOfYear();
      }
    }
  }
""", """      vegbgc[ip].afterIntegration();
      if (Vegetation_Bgc::n_uptake_shared_cap != 2) {  // legacy / v1 order; v2 accumulates after the scaling below
      bd[ip].veg_endOfMonth(currmind); // yearly data accumulation

      if(currmind==11) {
        vegbgc[ip].adapt_c2n_ratio_with_co2(ed->y_l2a.eet, ed->y_l2a.pet, 0.0, ed->y_atms.co2);
        //const double & yreet, const double & yrpet, const double & initco2, const double & currentco2
        bd[ip].veg_endOfYear();
      }
      }
    }
  }
  if (Vegetation_Bgc::n_uptake_shared_cap == 2) {
    // NEXTRACT2 (v2): per-layer budget 0.95 x month-start AVLN applied to the ACTUAL extraction of all PFTs
    // (nushare::scaleLayers); each PFT's uptake and vegetation N are reduced by what was removed from its
    // extraction (Vegetation_Bgc::applyUptakeCut). Then the monthly / yearly accumulation as in the legacy loop.
    if (md->get_nfeed()) {
      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
      double ex2[NUM_PFT * MAX_SOI_LAY], b2[MAX_SOI_LAY], cut2[NUM_PFT];
      double e0 = 0.0, e1 = 0.0;
      for (int il = 0; il < nl; il++) { b2[il] = 0.95 * std::max(0.0, (double)bdall->m_sois.avln[il]); }
      for (int ip = 0; ip < NUM_PFT; ip++) {
        cut2[ip] = 0.0;
        for (int il = 0; il < nl; il++) {
          ex2[ip * nl + il] = (cd.m_veg.vegcov[ip] > 0.) ? bd[ip].m_soi2v.nextract[il] : 0.0;
          if (ex2[ip * nl + il] > 0.0) { e0 += ex2[ip * nl + il]; }
        }
      }
      const int ns = nushare::scaleLayers(NUM_PFT, nl, ex2, b2, cut2);
      for (int ip = 0; ip < NUM_PFT; ip++) {
        if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
        if (cut2[ip] > 0.0) {
          for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract[il] = ex2[ip * nl + il]; }
          vegbgc[ip].applyUptakeCut(cut2[ip]);
        }
        for (int il = 0; il < nl; il++) { if (ex2[ip * nl + il] > 0.0) { e1 += ex2[ip * nl + il]; } }
      }
      ++Vegetation_Bgc::sc_months;
      if (ns > 0) { ++Vegetation_Bgc::sc_bound_months; }
      Vegetation_Bgc::sc_demand_total += e0;   // v2: actual extraction before scaling
      Vegetation_Bgc::sc_alloc_total += e1;    // v2: after scaling
    }
    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip]>0.) {
        bd[ip].veg_endOfMonth(currmind); // yearly data accumulation
        if(currmind==11) {
          vegbgc[ip].adapt_c2n_ratio_with_co2(ed->y_l2a.eet, ed->y_l2a.pet, 0.0, ed->y_atms.co2);
          bd[ip].veg_endOfYear();
        }
      }
    }
  }
""")
print("applied v2 to", W)
