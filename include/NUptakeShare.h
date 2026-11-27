#ifndef NUPTAKESHARE_H_
#define NUPTAKESHARE_H_
// NEXTRACT option (c): model_settings.n_uptake_shared_cap (0 = legacy, default, bit-identical; 1 = on).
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

}  // namespace nushare
#endif
