#ifndef SINKBUDGET_H_
#define SINKBUDGET_H_
/* SINKBUD (section 94, PLAN_coupling_fix_s93 option 2): default-off shared per-layer AVLN sink budget, model_settings.n_sink_budget.
 *
 * Problem (sec92/sec93): the root N extraction rtnextract is fixed for the month (0.95 x month-start AVLN, n_uptake_shared_cap 3) and is a
 * zero-order sink inside the soil integrator. With T1 (AVLN percolation out of the layer) and T2 (pooled AVLN draw N x w_i, which no longer
 * credits a pooled layer with its own mineralisation) a layer can run out of AVLN before the month ends; RKF45 then rejects every negative-pool
 * step down to dt_min and the safety net books N (114 events in 75 yr with T1 r=0.3 + T2; 0 with T1 or T2 alone, sec94).
 *
 * Budget (per layer i, every derivative evaluation): S_i = rx_i (root extraction taken from AVLN) + F_i (T1 outflow i -> i+1)
 *   + D_i (T2 draw = max(0, -(net_i + x_i)) for a pooled layer). Allowed S_max = max(AVLN_i, 0) / tau (tau = n_extract_tau, month fraction;
 *   the same form as the G1 limiter limitedExtraction, so a layer can never be drained faster than AVLN/tau and the drain -> 0 as AVLN -> 0).
 *   phi_i = 1 if S_i <= S_max, else S_max / S_i; EVERY sink of the layer is scaled by phi_i (shortfall shared in proportion to each sink).
 *   Mass: F_i is scaled on both sides (the inflow of layer i+1 is the scaled F_i, column sum still 0); the unpaid part of the extraction
 *   (1 - phi) rx_i and of the T2 draw (1 - phi) D_i stays in AVLN_i and is taken from ORGN_i of the same layer instead, so the vegetation
 *   uptake (already integrated) and every column N total are unchanged (d(ORGN_i + AVLN_i) unchanged per layer).
 *   Not in the budget (v1): leaching (n_leach_fix 1 distributes it by layer AVLN, first order), immobilisation outside the T2 pool (own-AVLN
 *   limit of n_rescale_mode 1). The column leaching cap in deltan still uses the unscaled extraction (totnextract).
 * Allowed only with n_avln_perc 1 or n_avln_pool 1 (else FATAL), so the CK configuration cannot reach it. The n_org_uptake + n_extract_limiter
 * FATAL is NOT relaxed (this switch is separate from n_extract_limiter). Default 0: no line of the legacy arithmetic changes.
 * Refs: flux limiting of a sink by the available pool (Thornton et al. 2007, doi:10.1029/2006GB002868, as for G1); proportional sharing of a
 *   shortfall among sinks: design choice (Calibration-expert, PROVISIONAL, section 93). */
#include <string>
#include <cmath>
#include <json/json.h>
namespace sinkbud {
inline int mode = 0;   // model_settings.n_sink_budget: 0 off (default), 1 shared per-layer AVLN sink budget

// Scale factor for a layer with total sink S (g N m-2 month-1, >= 0) and pool A (g N m-2).
inline double phiOne(const double S, const double A, const double tau) {
  if (!(S > 0.0)) { return 1.0; }
  const double smax = ((A > 0.0) ? A : 0.0) / tau;
  return (S <= smax) ? 1.0 : smax / S;
}
// phi[i] for n layers from rx[] (extraction from AVLN), d2[] (T2 draw), fo[] (T1 outflow); fo[] is scaled in place by phi.
inline void budget(const int n, const double A[], const double rx[], const double d2[], double fo[], double phi[], const double tau) {
  for (int i = 0; i < n; i++) { phi[i] = phiOne(rx[i] + fo[i] + d2[i], A[i], tau); }
  for (int i = 0; i < n; i++) { fo[i] *= phi[i]; }
}
// Amount moved back from ORGN to AVLN of a layer (unpaid extraction + unpaid T2 draw).
inline double payback(const double phi, const double rx, const double d2) { return (phi < 1.0) ? (1.0 - phi) * (rx + d2) : 0.0; }

inline bool valid_int(const Json::Value& v, const int lo, const int hi) {
  if (v.isBool() || !v.isNumeric()) { return false; }
  const double d = v.asDouble();
  return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi;
}
// Parse + validate (perc_mode / pool_mode = already parsed n_avln_perc / n_avln_pool); returns "" or the FATAL text (m reset to 0 first).
inline std::string parse(const Json::Value& ms, const int perc_mode, const int pool_mode, int& m) {
  m = 0;
  const Json::Value a = ms.get("n_sink_budget", 0);
  if (!valid_int(a, 0, 1)) { return "FATAL: model_settings.n_sink_budget must be 0 (off) or 1 (shared per-layer AVLN sink budget)"; }
  if (a.asInt() == 0) { return ""; }
  if (perc_mode != 1 && pool_mode != 1) { return "FATAL: model_settings.n_sink_budget 1 requires n_avln_perc 1 or n_avln_pool 1 (it budgets the T1/T2 sinks; not allowed without them)"; }
  m = 1;
  return "";
}
}  // namespace sinkbud
#endif
