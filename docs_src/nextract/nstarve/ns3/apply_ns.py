#!/usr/bin/env python3
"""NSTARVE: n_uptake_shared_cap = 3 (WORK_NOTES_hg_t2 section 40, design docs_src/nextract/nstarve/NSTARVE_design.md option A).
usage: apply_ns.py TREE   (wt or prod_wt; all edits are asserted and written only if every anchor matched)."""
import sys
from pathlib import Path
T = Path(sys.argv[1]); E = {}
def rd(p): return E[p] if p in E else (T / p).read_text()
def rep(p, old, new, cnt=1):
    s = rd(p); n = s.count(old); assert n == cnt, (p, old[:70], n); E[p] = s.replace(old, new)
assert "NSTARVE" not in rd("include/NUptakeShare.h")
# ---------------- NUptakeShare.h: pure helpers ----------------
rep("include/NUptakeShare.h", "}  // namespace nushare\n#endif", r'''// NSTARVE (n_uptake_shared_cap 3, WORK_NOTES 40, NSTARVE_design.md option A): the v2 post-hoc debit is bounded by
// the N the PFT can give without pushing any pool below its floor (labile N >= eps = 0.001 g/m2, structural N of
// part i >= c_i / (3 c2neven_i)); the unpaid rest becomes a per-PFT N debt (a negative vegetation-N pool, so N is
// conserved exactly) that is repaid from N above the floors in later months before any new debit.
const double NS_LABN_FLOOR = 0.001;
inline double strnMinPart(const double c, const double c2n) { return (c > 0.0 && c2n > 0.0) ? c / (3.0 * c2n) : 0.0; }
// Fluxes are reduced exactly as in debitUptake (the soil kept the whole cut). Pools: the same steps and the same
// arithmetic as debitUptake as long as no floor binds (labile by the labile-uptake cut, structural pro rata of the
// whole pool, any rest from labile), so mode 3 equals mode 2 bit for bit when no PFT is N-starved. If a floor would
// bind: labile only down to eps, structural pro rata of the part above smin[i], rest from labile above eps, and the
// unpaid rest is returned (>= 0, to be added to the debt); pooltaken + return value == cut.
inline double debitBounded(const double cut, double &labn, double &lnup, double strn[], double snup[],
                           const double smin[], const int n, const double eps, double &pooltaken) {
  pooltaken = 0.0;
  if (!(cut > 0.0)) { return 0.0; }
  const double fl = fmin(cut, fmax(0.0, lnup));
  lnup -= fl;
  double rest = cut - fl, S = 0.0;
  for (int i = 0; i < n; i++) { if (snup[i] > 0.0) { S += snup[i]; } }
  if (rest > 0.0 && S > 0.0) {
    const double g = (rest < S) ? rest / S : 1.0;
    for (int i = 0; i < n; i++) { if (snup[i] > 0.0) { snup[i] -= snup[i] * g; } }
  }
  double a = fmin(fl, fmax(0.0, labn));
  if (labn - a < eps) { a = fmax(0.0, fmin(fl, labn - eps)); }
  labn -= a;
  double r = cut - a, T = 0.0;
  for (int i = 0; i < n; i++) { if (strn[i] > 0.0) { T += strn[i]; } }
  if (r > 0.0 && T > 0.0) {
    const double g = (r < T) ? r / T : 1.0;
    bool ok = true;
    for (int i = 0; i < n; i++) { if (strn[i] > 0.0 && strn[i] - strn[i] * g < smin[i]) { ok = false; } }
    if (ok) {   // no floor binds: debitUptake arithmetic
      for (int i = 0; i < n; i++) { if (strn[i] > 0.0) { strn[i] -= strn[i] * g; } }
      r -= T * g;
    } else {
      double X = 0.0;
      for (int i = 0; i < n; i++) { const double x = strn[i] - smin[i]; if (x > 0.0) { X += x; } }
      if (r < X) {
        const double h = r / X;
        for (int i = 0; i < n; i++) { const double x = strn[i] - smin[i]; if (x > 0.0) { strn[i] -= x * h; } }
        r = 0.0;
      } else {
        for (int i = 0; i < n; i++) { if (strn[i] - smin[i] > 0.0) { strn[i] = smin[i]; } }
        r -= X;
      }
    }
  }
  if (r > 0.0) { const double b = fmin(r, fmax(0.0, labn - eps)); labn -= b; r -= b; }
  if (r < 0.0) { r = 0.0; }
  pooltaken = cut - r;
  return r;
}
// Repay `debt` from labile N above eps, then structural N above smin[] pro rata. Returns the amount repaid.
inline double repayDebt(double &debt, double &labn, double strn[], const double smin[], const int n, const double eps) {
  if (!(debt > 0.0)) { return 0.0; }
  const double a = fmin(debt, fmax(0.0, labn - eps));
  labn -= a;
  double r = debt - a, T = 0.0;
  for (int i = 0; i < n; i++) { const double x = strn[i] - smin[i]; if (x > 0.0) { T += x; } }
  if (r > 0.0 && T > 0.0) {
    if (r < T) {
      const double g = r / T;
      for (int i = 0; i < n; i++) { const double x = strn[i] - smin[i]; if (x > 0.0) { strn[i] -= x * g; } }
      r = 0.0;
    } else {
      for (int i = 0; i < n; i++) { if (strn[i] - smin[i] > 0.0) { strn[i] = smin[i]; } }
      r -= T;
    }
  }
  const double paid = debt - r;
  debt = r;
  return paid;
}
// End-of-month floors on the integration array (mode 3 only, replaces the legacy labile floor): a negative labile
// or structural pool (forced integrator steps can leave one) is set to its floor and the N added goes into the
// debt, so N is conserved exactly (the float value actually stored is booked).
inline void labnFloorDebt(float &labn, double &debt) {
  if (labn < 0) { const float f = (float)NS_LABN_FLOOR; debt += (double)f - (double)labn; labn = f; }
}
inline void strnFloorDebt(float &strn, double &debt) {
  if (strn < 0) { debt -= (double)strn; strn = 0.0f; }
}
// Debt growth flag: called once a year; returns true the year the PFT becomes flagged (debt grew `nyears`
// consecutive years). Flagging is diagnostic only (no cap).
inline bool debtGrowthFlag(const double debt, double &lastdebt, int &growyears, int &flagged, const int nyears) {
  if (debt > lastdebt + 1.0e-12) { ++growyears; } else { growyears = 0; }
  lastdebt = debt;
  if (growyears >= nyears && !flagged) { flagged = 1; return true; }
  return false;
}

}  // namespace nushare
#endif''')
# ---------------- ModelData: allow 3 ----------------
rep("src/ModelData.cpp", "if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 2) {", "if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 3) {   // NSTARVE: 3")
rep("src/ModelData.cpp", "or 2 (v2 post-hoc per-layer scaling of actual uptake)", "2 (v2 post-hoc per-layer scaling of actual uptake) or 3 (v2 + bounded debit and N debt, NSTARVE)")
# ---------------- Vegetation_Bgc ----------------
rep("include/Vegetation_Bgc.h", "  void applyUptakeCut(double cut);\n", r'''  void applyUptakeCut(double cut);
  // NSTARVE (n_uptake_shared_cap 3, see NUptakeShare.h): per-PFT N debt (g N/m2; counts as negative vegetation N),
  // borrowed when the v2 cut or an end-of-month floor exceeds what the pools can give, repaid each month before
  // the cut (repayDebt). debtYearEnd prints the yearly trajectory and flags a debt that grows 10 years running.
  double ndebt = 0.0, ndebt_borrow_yr = 0.0, ndebt_repay_yr = 0.0, ndebt_lastyr = 0.0;
  int ndebt_grow_years = 0, ndebt_flagged = 0;
  long ndebt_year = 0;
  static long long ns_flag_count;
  void strnMin(double smin[]) const;
  void repayDebt();
  void debtYearEnd(int ip);
''')
rep("src/Vegetation_Bgc.cpp", "int Vegetation_Bgc::n_uptake_shared_cap = 0;", "long long Vegetation_Bgc::ns_flag_count = 0;   // NSTARVE diagnostics\nint Vegetation_Bgc::n_uptake_shared_cap = 0;")
rep("src/Vegetation_Bgc.cpp", "  if (!(cut > 0.0)) { return; }\n  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);\n",
    "  if (!(cut > 0.0)) { return; }\n  if (n_uptake_shared_cap == 3) {   // NSTARVE: bounded debit, unpaid rest -> N debt\n    double smin[NUM_PFT_PART], taken = 0.0;\n    strnMin(smin);\n    const double r = nushare::debitBounded(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, smin, NUM_PFT_PART, nushare::NS_LABN_FLOOR, taken);\n    ndebt += r; ndebt_borrow_yr += r;\n  } else {\n  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);\n  }\n")
rep("src/Vegetation_Bgc.cpp", "Vegetation_Bgc::Vegetation_Bgc() {", r'''void Vegetation_Bgc::strnMin(double smin[]) const {   // NSTARVE: structural-N floor c_i / (3 c2neven_i)
  for (int i = 0; i < NUM_PFT_PART; i++) { smin[i] = nushare::strnMinPart(bd->m_vegs.c[i], bgcpar.c2neven[i]); }
}
void Vegetation_Bgc::repayDebt() {   // NSTARVE: repay from N above the floors, before the month's cut
  if (!(ndebt > 0.0)) { return; }
  double smin[NUM_PFT_PART];
  strnMin(smin);
  ndebt_repay_yr += nushare::repayDebt(ndebt, bd->m_vegs.labn, bd->m_vegs.strn, smin, NUM_PFT_PART, nushare::NS_LABN_FLOOR);
  bd->m_vegs.strnall = 0.;
  for (int i = 0; i < NUM_PFT_PART; i++) { bd->m_vegs.strnall += bd->m_vegs.strn[i]; }
  bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
}
void Vegetation_Bgc::debtYearEnd(int ip) {   // NSTARVE: yearly trajectory (stderr) and the 10-year growth flag
  ++ndebt_year;
  if (nushare::debtGrowthFlag(ndebt, ndebt_lastyr, ndebt_grow_years, ndebt_flagged, 10)) {
    ++ns_flag_count;
    std::cerr << "NSTARVE WARNING: PFT " << ip << " N debt grew 10 consecutive years (year " << ndebt_year
              << ", ndebt=" << ndebt << " g/m2); flagged, not capped" << std::endl;
  }
  std::cerr << "NSTARVE y=" << ndebt_year << " ip=" << ip << " ndebt=" << ndebt << " borrow=" << ndebt_borrow_yr
            << " repay=" << ndebt_repay_yr << " grow_years=" << ndebt_grow_years << " flagged=" << ndebt_flagged << std::endl;
  ndebt_borrow_yr = 0.0; ndebt_repay_yr = 0.0;
}

Vegetation_Bgc::Vegetation_Bgc() {''')
rep("src/Vegetation_Bgc.cpp", '#include "../include/NUptakeShare.h"   // NEXTRACT2 (v2)\n', '#include "../include/NUptakeShare.h"   // NEXTRACT2 (v2)\n#include <iostream>   // NSTARVE yearly lines\n')
# ---------------- Integrator: end-of-month floors into the debt (mode 3) ----------------
rep("src/Integrator.cpp", "    nushare::labnFloorConserving(y[I_LABN], y[I_STRN]);\n  }\n",
    "    nushare::labnFloorConserving(y[I_LABN], y[I_STRN]);\n  } else if (Vegetation_Bgc::n_uptake_shared_cap == 3 && veg) {   // NSTARVE: floors into the N debt (conserving)\n    const double d0 = veg->ndebt;\n    nushare::labnFloorDebt(y[I_LABN], veg->ndebt);\n    for (int i = 0; i < NUM_PFT_PART; i++) { nushare::strnFloorDebt(y[I_STRN + i], veg->ndebt); }\n    veg->ndebt_borrow_yr += veg->ndebt - d0;\n  }\n")
# ---------------- Cohort ----------------
rep("src/Cohort.cpp", "      if (Vegetation_Bgc::n_uptake_shared_cap != 2) {  // legacy / v1 order; v2 accumulates after the scaling below",
    "      if (Vegetation_Bgc::n_uptake_shared_cap < 2) {  // legacy / v1 order; v2 (and NSTARVE mode 3) accumulate after the scaling below")
rep("src/Cohort.cpp", "  if (Vegetation_Bgc::n_uptake_shared_cap == 2) {\n    // NEXTRACT2 (v2)", "  if (Vegetation_Bgc::n_uptake_shared_cap >= 2) {   // 2 = v2, 3 = v2 + NSTARVE\n    // NEXTRACT2 (v2)")
rep("src/Cohort.cpp", "    if (md->get_nfeed()) {\n      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);\n      double ex2[",
    "    if (md->get_nfeed()) {\n      if (Vegetation_Bgc::n_uptake_shared_cap == 3) {   // NSTARVE: repay N debts before the month's cut\n        for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) { vegbgc[ip].repayDebt(); } }\n      }\n      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);\n      double ex2[")
s = rd("src/Cohort.cpp"); i = s.index("// NEXTRACT2 (v2): per-layer budget"); j = s.index("          bd[ip].veg_endOfYear();\n", i)
seg = "          bd[ip].veg_endOfYear();\n"
E["src/Cohort.cpp"] = s[:j] + seg + "          if (Vegetation_Bgc::n_uptake_shared_cap == 3) { vegbgc[ip].debtYearEnd(ip); }   // NSTARVE\n" + s[j + len(seg):]
rep("src/Cohort.cpp", "  Soil_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;        // NEXTRACT (c)\n",
    "  Soil_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;        // NEXTRACT (c)\n  RestartData::nstarve_sidecar = (modeldatapointer->n_uptake_shared_cap == 3) ? 1 : 0;   // NSTARVE debt in a restart sidecar\n")
rep("src/Cohort.cpp", "    vegbgc[ii].set_state_from_restartdata(this->restartdata);\n",
    "    vegbgc[ii].set_state_from_restartdata(this->restartdata);\n    if (RestartData::nstarve_sidecar) {   // NSTARVE\n      vegbgc[ii].ndebt = restartdata.ns_debt[ii]; vegbgc[ii].ndebt_lastyr = restartdata.ns_lastdebt[ii];\n      vegbgc[ii].ndebt_grow_years = restartdata.ns_grow[ii]; vegbgc[ii].ndebt_flagged = restartdata.ns_flag[ii];\n    }\n")
rep("src/Cohort.cpp", "  restartdata.reinitValue();\n",
    "  restartdata.reinitValue();\n  if (RestartData::nstarve_sidecar) {   // NSTARVE\n    for (int ip = 0; ip < NUM_PFT; ip++) {\n      restartdata.ns_debt[ip] = vegbgc[ip].ndebt; restartdata.ns_lastdebt[ip] = vegbgc[ip].ndebt_lastyr;\n      restartdata.ns_grow[ip] = vegbgc[ip].ndebt_grow_years; restartdata.ns_flag[ip] = vegbgc[ip].ndebt_flagged;\n    }\n  }\n")
rep("include/Cohort.h", "  int get_veg_blackhole_count() const {\n",
    "  int get_veg_blackhole_count_pft(int ip) const { return vegintegrator[ip].blackhole_count; }   // NSTARVE summary\n  double get_ndebt_pft(int ip) const { return vegbgc[ip].ndebt; }\n  int get_ndebt_flag_pft(int ip) const { return vegbgc[ip].ndebt_flagged; }\n  int get_veg_blackhole_count() const {\n")
# ---------------- Runner summary ----------------
rep("src/Runner.cpp", "              << \" allocated_gm2=\" << Vegetation_Bgc::sc_alloc_total << std::endl;\n  }\n",
    "              << \" allocated_gm2=\" << Vegetation_Bgc::sc_alloc_total << std::endl;\n  }\n  if (Vegetation_Bgc::n_uptake_shared_cap == 3) {   // NSTARVE, stderr only (per-PFT counts cumulative over the process)\n    std::cerr << \"NSTARVE summary: stage=\" << stage << \" veg_giveups_pft=\";\n    for (int ip = 0; ip < NUM_PFT; ip++) { std::cerr << (ip ? \",\" : \"\") << this->cohort.get_veg_blackhole_count_pft(ip); }\n    std::cerr << \" ndebt_pft=\";\n    for (int ip = 0; ip < NUM_PFT; ip++) { std::cerr << (ip ? \",\" : \"\") << this->cohort.get_ndebt_pft(ip); }\n    std::cerr << \" flagged_pft=\";\n    for (int ip = 0; ip < NUM_PFT; ip++) { std::cerr << (ip ? \",\" : \"\") << this->cohort.get_ndebt_flag_pft(ip); }\n    std::cerr << \" flags_total=\" << Vegetation_Bgc::ns_flag_count << std::endl;\n  }\n")
# ---------------- RestartData: sidecar (restart NetCDF format unchanged) ----------------
rep("include/RestartData.h", "  double labn[NUM_PFT];\n",
    "  double labn[NUM_PFT];\n  // NSTARVE (n_uptake_shared_cap 3 only): per-PFT N debt state, kept in a text sidecar next to the restart file\n  // (<restart>.nstarve_y<row>_x<col>.txt) so the NetCDF restart format is unchanged; absent sidecar -> zero debt.\n  static int nstarve_sidecar;\n  double ns_debt[NUM_PFT] = {0.0}, ns_lastdebt[NUM_PFT] = {0.0};\n  int ns_grow[NUM_PFT] = {0}, ns_flag[NUM_PFT] = {0};\n")
rep("src/RestartData.cpp", "RestartData::RestartData() {", r'''int RestartData::nstarve_sidecar = 0;   // NSTARVE
static std::string nstarve_sidecar_name(const std::string &f, int r, int c) {
  return f + ".nstarve_y" + std::to_string(r) + "_x" + std::to_string(c) + ".txt";
}

RestartData::RestartData() {''')
rep("src/RestartData.cpp", "  BOOST_LOG_SEV(glg, debug) << \"Done reading data from file into RestartData.\";\n",
    "  if (nstarve_sidecar) {   // NSTARVE: debt state from the sidecar, zero if absent (restart from a non-mode-3 run)\n    for (int ip = 0; ip < NUM_PFT; ip++) { ns_debt[ip] = 0.0; ns_lastdebt[ip] = 0.0; ns_grow[ip] = 0; ns_flag[ip] = 0; }\n    std::ifstream in(nstarve_sidecar_name(fname, rowidx, colidx).c_str());\n    int ip; double d, l; int g, fl; int nread = 0;\n    while (in >> ip >> d >> l >> g >> fl) { if (ip >= 0 && ip < NUM_PFT) { ns_debt[ip] = d; ns_lastdebt[ip] = l; ns_grow[ip] = g; ns_flag[ip] = fl; ++nread; } }\n    std::cerr << \"NSTARVE restart sidecar read: \" << nread << \" PFTs from \" << nstarve_sidecar_name(fname, rowidx, colidx) << std::endl;\n  }\n  BOOST_LOG_SEV(glg, debug) << \"Done reading data from file into RestartData.\";\n")
rep("src/RestartData.cpp", "  write_px_vars(fname, rowidx, colidx);\n",
    "  if (nstarve_sidecar) {   // NSTARVE sidecar (17 significant digits)\n    std::ofstream out(nstarve_sidecar_name(fname, rowidx, colidx).c_str());\n    out.precision(17);\n    for (int ip = 0; ip < NUM_PFT; ip++) { out << ip << \" \" << ns_debt[ip] << \" \" << ns_lastdebt[ip] << \" \" << ns_grow[ip] << \" \" << ns_flag[ip] << \"\\n\"; }\n  }\n  write_px_vars(fname, rowidx, colidx);\n")
s = rd("src/RestartData.cpp")
if "#include <fstream>" not in s: E["src/RestartData.cpp"] = s.replace('#include "../include/RestartData.h"', '#include <fstream>   // NSTARVE sidecar\n#include "../include/RestartData.h"', 1)
for p, s in E.items(): (T / p).write_text(s)
print("NSTARVE patched", T, sorted(E))
