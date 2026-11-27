#ifndef NUPTAKESHARE_H_
#define NUPTAKESHARE_H_
// NEXTRACT option (c): model_settings.n_uptake_shared_cap (0 = legacy, default, bit-identical; 1 = v1 claim-based
// pre-allocation (NOT for use: starves vascular PFTs, WORK_NOTES 35); 2 = v2 split by ACTUAL uptake, see below).
// v2 (NEXTRACT2): every PFT is integrated with its legacy uptake (own 0.95 x AVLN cap, own N-demand limits). Then,
// per soil layer l, if the summed actual extraction E_l = sum_p ex_pl exceeds B_l = 0.95 x month-start AVLN_l, every
// PFT's extraction on that layer is scaled by B_l / E_l (scaleLayers) and each PFT's monthly N uptake, and its
// vegetation N, are reduced by exactly the amount removed from its extraction (debitUptake: labile uptake first,
// then structural uptake pro rata; pools: labile N first up to what is there, then structural N pro rata). Layers
// within budget are untouched; plant uptake = soil extraction, N conserved. The soil side (B) is shared with v1.
// Legacy: every PFT caps its monthly soil N uptake at its OWN 0.95 x AVLN (vascular: its fine-root layers,
// Vegetation_Bgc::deltanfeed; non-vascular with n_nonvasc_extract 1: the moss/fibric layers), and all PFTs read
// the same month-start AVLN, so the column extraction can reach (number of PFTs) x 0.95 x AVLN. The fixed
// (zero-order) extraction then drives AVLN negative inside the soil month, adapt() gives up and the safety net
// books the rest of the uptake from ORGN (NEXTRACT_design.md section 1-2). Soil_Bgc::prepareIntegration also
// drops the per-layer limit completely when the total exceeds the column AVLN.
// 1 = (A) one budget B_l = 0.95 x month-start AVLN_l per soil layer, shared by all PFTs: each PFT's demand
//     (uncapped innuptake) is spread over its layers in proportion to its legacy extraction weights, claims on a
//     layer above B_l are scaled down pro rata among the PFTs, and the part a PFT could not place is re-spread over
//     its other layers with room (water filling). The PFT's uptake cap is the sum of its allocations and its soil
//     extraction is split in their proportion, so sum_p extraction_pl <= B_l in every layer.
//     With a single PFT whose weights cover its budgeted layers this equals the legacy cap min(d, 0.95 sum AVLN).
// (B) in prepareIntegration, if the total still exceeds the column AVLN (float only with (A)), every layer is
//     filled to its AVLN and only the remainder is spread in proportion to the raw extraction (total kept, N
//     conserved) instead of the raw per-layer extraction.
// Mass balance: no new pool or flux; plant uptake = soil extraction by construction.
// Refs: plant N uptake limited by, and competing for, soil mineral N in TEM-type models (Raich et al. 1991,
//   doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219); demand-based uptake down-regulated when the
//   soil cannot supply it (Thornton et al. 2007, doi:10.1029/2006GB002868); multi-PFT competition for one mineral
//   N pool in proportion to demand (Zhu et al. 2016, doi:10.5194/bg-13-341-2016); a zero-order sink drives a
//   non-negative ODE state below zero in finite time (Shampine et al. 2005, doi:10.1016/j.amc.2004.12.011).
//   The 0.95 factor and the pro-rata rule have no published source of their own (they keep the legacy cap).
#include <cmath>

namespace nushare {

const int MAXP = 16;
const int MAXL = 64;

// d[p] demand (>= 0, g/m2/month), w[p*nl + l] layer weights (>= 0, any scale), B[l] layer budget (>= 0).
// Fills a[p*nl + l] (allocation) and returns sum_p sum_l a. Entries with np > MAXP or nl > MAXL are ignored.
inline double allocate(const int np_in, const int nl_in, const double d[], const double w[],
                       const double B[], double a[]) {
  const int np = (np_in < MAXP) ? np_in : MAXP;
  const int nl = (nl_in < MAXL) ? nl_in : MAXL;
  double rem[MAXP], used[MAXL], c[MAXP * MAXL];
  bool open[MAXL];
  for (int l = 0; l < nl; l++) { used[l] = 0.0; open[l] = (B[l] > 0.0); }
  for (int p = 0; p < np; p++) {
    rem[p] = (d[p] > 0.0) ? d[p] : 0.0;
    for (int l = 0; l < nl; l++) { a[p * nl + l] = 0.0; }
  }
  for (int it = 0; it <= nl; it++) {
    bool any = false;
    double tot[MAXL];
    for (int l = 0; l < nl; l++) { tot[l] = 0.0; }
    for (int p = 0; p < np; p++) {
      double ws = 0.0;
      for (int l = 0; l < nl; l++) { if (open[l] && w[p * nl + l] > 0.0) { ws += w[p * nl + l]; } }
      for (int l = 0; l < nl; l++) {
        c[p * nl + l] = 0.0;
        if (rem[p] > 0.0 && ws > 0.0 && open[l] && w[p * nl + l] > 0.0) {
          c[p * nl + l] = rem[p] * w[p * nl + l] / ws; tot[l] += c[p * nl + l]; any = true;
        }
      }
    }
    if (!any) { break; }
    bool sat = false;
    double s[MAXL];
    for (int l = 0; l < nl; l++) {
      s[l] = 1.0;
      const double room = B[l] - used[l];
      if (open[l] && tot[l] > room) { s[l] = (room > 0.0) ? room / tot[l] : 0.0; sat = true; }
    }
    for (int p = 0; p < np; p++) {
      for (int l = 0; l < nl; l++) {
        const double x = c[p * nl + l] * s[l];
        if (x > 0.0) { a[p * nl + l] += x; used[l] += x; rem[p] -= x; }
      }
      if (rem[p] < 0.0) { rem[p] = 0.0; }
    }
    if (!sat) { break; }
    for (int l = 0; l < nl; l++) { if (open[l] && s[l] < 1.0) { open[l] = false; } }
  }
  double tsum = 0.0;
  for (int p = 0; p < np; p++) { for (int l = 0; l < nl; l++) { tsum += a[p * nl + l]; } }
  return tsum;
}

// (B) soil-side per-layer extraction with a proper layer limit; ex[] raw extraction (>= 0 used), av[] AVLN
// (negative treated as 0). out[] has the same total as sum max(0, ex). If total <= sum av: min(ex, av) per layer
// plus the excess moved to layers with headroom in proportion to the headroom; else every layer gets its AVLN and
// the remainder is spread in proportion to ex. Returns 0 (fits) or 1 (column over-drawn).
inline int distribute(const int n, const double ex[], const double av[], double out[]) {
  double totex = 0.0, totav = 0.0, excess = 0.0, head = 0.0;
  for (int i = 0; i < n; i++) {
    const double e = fmax(0., ex[i]), v = fmax(0., av[i]);
    totex += e; totav += v; out[i] = fmin(e, v); excess += e - out[i]; head += v - out[i];
  }
  if (!(excess > 0.0)) { return 0; }
  if (totex <= totav && head > 0.0) {
    for (int i = 0; i < n; i++) { const double v = fmax(0., av[i]); out[i] += excess * (v - out[i]) / head; }
    return 0;
  }
  const double rest = totex - totav;
  for (int i = 0; i < n; i++) {
    out[i] = fmax(0., av[i]) + ((totex > 0.0) ? rest * fmax(0., ex[i]) / totex : 0.0);
  }
  return 1;
}

// v2 (a): ex[p*nl + l] actual extraction (g/m2/month, negative treated as 0, scaled in place), B[l] budget.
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

// NEXTRACT2 fix (WORK_NOTES 37): legacy Integrator::y2cstate_veg copies structural N into the model state before
// its labile-N floor (labn < 0 -> labn = 0.001, strn[0] += labn - 0.001) runs on the integration array, so the floor
// creates 0.001 - labn of N. v2 drains labile N first (debitUptake), which makes the floor fire every few months
// (Toolik: +3..7e-3 g N/m2/yr). With n_uptake_shared_cap 2 the same floor (same float arithmetic) is applied BEFORE
// the copy, so the 0.001 - labn really comes out of strn[0]. Off and mode 1: legacy order (bit-identical).
inline void labnFloorConserving(float &labn, float &strn0) {
  if (labn < 0) {
    strn0 += labn - 0.001;
    labn = 0.001;
  }
}

// NSTARVE (n_uptake_shared_cap 3, WORK_NOTES 40, NSTARVE_design.md option A): the v2 post-hoc debit is bounded by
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
#endif
