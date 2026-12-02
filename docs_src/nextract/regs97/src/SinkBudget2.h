#ifndef SINKBUDGET2_H_
#define SINKBUDGET2_H_
/* SINKBUD2 (section 97): two default-off extensions of n_sink_budget (include/SinkBudget.h, unchanged):
 *  (1) model_settings.sink_budget_tau (month fraction, (0, 1]): the time scale of the budget cap S_max = AVLN / tau, separate from
 *      n_extract_tau (which also sets the G1 limiter of n_rescale_mode 1 / winter immobilisation / the T2 pool shortfall). Absent = -1 =
 *      use n_extract_tau (bit-identical to section 94). Allowed only with n_sink_budget 1 or 2 (FATAL otherwise).
 *  (2) n_sink_budget 2 = option (a) "drop unpaid demand" (PLAN in sec96, Calibration-expert): same budget and phi as mode 1, but
 *      - unpaid root extraction (1 - phi) rx stays in AVLN (AVLN is debited phi rx only) and is NOT taken from ORGN; its month integral
 *        (sbdiag accumulator, RKF45 weights) is removed from the vegetation after the soil step through the existing
 *        Vegetation_Bgc::applyUptakeCut path (NEXTRACT2 cut; NSTARVE bounded debit + N debt under n_uptake_shared_cap 3),
 *        shared among PFTs by their extraction from that layer;
 *      - unpaid T2 draw reduces the layer's immobilisation credit to ORGN: min((1 - phi) d2, max(0, -netnmin)) moves back
 *        (AVLN +, ORGN -); the part above the layer's own immobilisation is not refunded (it stays an AVLN sink).
 *      Mode 1 is unchanged. n_sink_budget 2 has the same prerequisites as 1 (n_avln_perc 1 or n_avln_pool 1) and also needs
 *      n_uptake_shared_cap >= 2 (the applyUptakeCut path).
 * Refs: as SinkBudget.h; plant N limitation through the existing uptake cut: design choice (Calibration-expert, PROVISIONAL, sec96). */
#include <string>
#include <cmath>
#include <json/json.h>
namespace sinkbud2 {
inline double tau = -1.0;            // model_settings.sink_budget_tau; -1 = use n_extract_tau
inline double cut_total = 0.0;       // diag: vegetation N removed by mode 2 (whole run, g N m-2)
inline long skipped_bh = 0;          // diag: months with an integrator fallback (no cut)
inline double tauFor(const double n_extract_tau) { return (tau > 0.0) ? tau : n_extract_tau; }
inline double backD2(const double phi, const double d2, const double netnmin) {   // mode 2 T2 refund, capped at the layer's immobilisation
  if (!(phi < 1.0)) { return 0.0; }
  const double u = (1.0 - phi) * d2, imm = (netnmin < 0.0) ? -netnmin : 0.0;
  return (u < imm) ? u : imm;
}
inline double backRx(const double phi, const double rx) { return (phi < 1.0) ? (1.0 - phi) * rx : 0.0; }
inline bool vint(const Json::Value& v, int lo, int hi) { if (v.isBool() || !v.isNumeric()) return false; const double d = v.asDouble(); return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi; }
// n_sink_budget: returns "" or FATAL text; sets mode (0/1/2). Mode 0/1 validation identical in meaning to sinkbud::parse.
inline std::string parseMode(const Json::Value& ms, const int perc_mode, const int pool_mode, const int shared_cap, int& m) {
  m = 0; const Json::Value a = ms.get("n_sink_budget", 0);
  if (!vint(a, 0, 2)) { return "FATAL: model_settings.n_sink_budget must be 0 (off), 1 (budget, ORGN fallback) or 2 (budget, unpaid demand dropped)"; }
  const int v = a.asInt(); if (v == 0) { return ""; }
  if (perc_mode != 1 && pool_mode != 1) { return "FATAL: model_settings.n_sink_budget 1 or 2 requires n_avln_perc 1 or n_avln_pool 1 (it budgets the T1/T2 sinks; not allowed without them)"; }
  if (v == 2 && shared_cap < 2) { return "FATAL: model_settings.n_sink_budget 2 requires n_uptake_shared_cap >= 2 (unpaid extraction goes through Vegetation_Bgc::applyUptakeCut)"; }
  m = v; return "";
}
inline std::string parseTau(const Json::Value& ms, const int mode, double& t) {
  t = -1.0; if (!ms.isMember("sink_budget_tau")) { return ""; }
  const Json::Value v = ms["sink_budget_tau"];
  if (v.isBool() || !v.isNumeric() || !std::isfinite(v.asDouble()) || !(v.asDouble() > 0.0 && v.asDouble() <= 1.0)) { return "FATAL: model_settings.sink_budget_tau must be in (0, 1] (month fraction)"; }
  if (mode < 1) { return "FATAL: model_settings.sink_budget_tau requires n_sink_budget 1 or 2"; }
  t = v.asDouble(); return "";
}
}  // namespace sinkbud2
#endif
