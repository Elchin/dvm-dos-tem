#ifndef AVLNPOOL_H_
#define AVLNPOOL_H_
/* AVLNPOOL (section 90, T2): default-off pooled immobilisation limit over the thawed organic horizon (needs n_rescale_mode 1).
 *
 * Problem (sec89.md): with n_rescale_mode 1 each immobilising layer is limited by its OWN AVLN; layer 3 (humic) is net-immobilising
 * in July every year while layers 1-2 mineralise more than they immobilise, and nothing moves N between them.
 *
 * Pool P (recomputed every derivative evaluation): the contiguous layers from the first organic layer below layer 0 (type 1 fibric or
 *   2 humic, index >= 1) downward while the layer is organic, unfrozen (ts > 0) and its top is above avln_pool_maxdepth (m). Layer 0
 *   (live moss) and mineral layers are never in P; the pool never extends across a frozen layer. Layers outside P keep the
 *   n_rescale_mode 1 own-AVLN limit.
 * Limit (PROVISIONAL design input of the Calibration-expert, section 90): I = sum_P immob_i, G = sum_P gross_i, A = sum_P AVLN_i (>= 0).
 *   Net demand on AVLN D = I - G; allowed = limitedExtraction(D, A, n_extract_tau) (the same G1 helper as mode 1); shortfall
 *   S = D - allowed >= 0 is removed from the immobilisation in proportion to each layer's demand:  net_i += S x immob_i / I.
 * AVLN draw: the pool's net change N = sum_P net_i is shared in proportion to each layer's AVLN, w_i = AVLN_i / A (equal shares if
 *   A = 0, then N = 0): the AVLN of layer i changes by N x w_i, i.e. a between-layer transfer x_i = N x w_i - net_i (sum_P x_i = 0)
 *   added in Soil_Bgc::deltastate; ORGN of each layer still changes by its own -net_i. Per layer: d(ORGN_i + AVLN_i) = x_i; column
 *   conserved. With one layer in P it reduces exactly to the mode-1 limit of that layer.
 * Refs: immobilisation limited by available mineral N (Thornton et al. 2007, doi:10.1029/2006GB002868; Schimel & Bennett 2004,
 *   doi:10.1890/03-8002); pooling over the organic horizon: no published source (design choice).
 * Process-wide inline variables set from ModelData(Json) only; xfer[] is written by deltan and read by deltastate of the same
 *   derivative evaluation (single-threaded per process, as bageq::cur). */
#include <string>
#include <cmath>
#include <json/json.h>
namespace avlnpool {
constexpr int NX = 64;               // >= MAX_SOI_LAY (static_assert in Soil_Bgc.cpp)
inline int mode = 0;                 // model_settings.n_avln_pool: 0 off (default), 1 thawed organic-horizon pool
inline double maxdepth = 1.0e30;     // model_settings.avln_pool_maxdepth (m)
inline double xfer[NX] = {0.0};      // between-layer AVLN transfer of the current evaluation (g N m-2 month-1)

// Pool membership; returns the number of pooled layers.
inline int poolMask(const int n, const int type[], const bool unfrozen[], const double ztop[], const double zmax, bool in[]) {
  for (int i = 0; i < n; i++) { in[i] = false; }
  int i = 1;
  while (i < n && !(type[i] == 1 || type[i] == 2)) {
    if (type[i] != 0) { return 0; }   // a mineral layer directly below layer 0: no organic horizon
    i++;
  }
  int c = 0;
  for (; i < n; i++) {
    if (!(type[i] == 1 || type[i] == 2) || !unfrozen[i] || !(ztop[i] < zmax)) { break; }
    in[i] = true; c++;
  }
  return c;
}
// Apply a given shortfall S (>= 0) and build the transfer x[] (0 outside the pool). net[] in/out.
inline void share(const int n, const bool in[], const double immob[], const double avln[], const double S, double net[], double x[]) {
  double I = 0.0, A = 0.0; int c = 0;
  for (int i = 0; i < n; i++) { x[i] = 0.0; if (in[i]) { I += (immob[i] > 0.0 ? immob[i] : 0.0); A += (avln[i] > 0.0 ? avln[i] : 0.0); c++; } }
  if (c == 0) { return; }
  if (S > 0.0 && I > 0.0) { for (int i = 0; i < n; i++) { if (in[i] && immob[i] > 0.0) { net[i] += S * immob[i] / I; } } }
  double N = 0.0; for (int i = 0; i < n; i++) { if (in[i]) { N += net[i]; } }
  for (int i = 0; i < n; i++) {
    if (!in[i]) { continue; }
    const double w = (A > 0.0) ? ((avln[i] > 0.0 ? avln[i] : 0.0) / A) : (1.0 / c);
    x[i] = N * w - net[i];
  }
}

inline bool valid_int(const Json::Value& v, const int lo, const int hi) {
  if (v.isBool() || !v.isNumeric()) { return false; }
  const double d = v.asDouble();
  return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi;
}
// Parse + validate (rescale_mode = the already parsed n_rescale_mode); returns "" or the FATAL text.
inline std::string parse(const Json::Value& ms, const int rescale_mode, int& m, double& zmax) {
  m = 0; zmax = 1.0e30;
  const Json::Value a = ms.get("n_avln_pool", 0), e = ms.get("avln_pool_maxdepth", 1.0e30);
  if (!valid_int(a, 0, 1)) { return "FATAL: model_settings.n_avln_pool must be 0 (off) or 1 (pooled limit over the thawed organic horizon)"; }
  if (a.asInt() == 0) { return ""; }
  if (rescale_mode != 1) { return "FATAL: model_settings.n_avln_pool 1 requires n_rescale_mode 1 (it replaces the own-AVLN limit inside the pool)"; }
  if (e.isBool() || !e.isNumeric() || !(e.asDouble() > 0.0)) { return "FATAL: model_settings.avln_pool_maxdepth must be a number > 0 (m)"; }
  m = 1; zmax = e.asDouble();
  return "";
}
}  // namespace avlnpool
#endif
