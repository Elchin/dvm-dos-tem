#ifndef SINKBUDGETDIAG_H_
#define SINKBUDGETDIAG_H_
/* SBDIAG (section 96): default-off, output-only monthly counter of the N that the n_sink_budget fallback (include/SinkBudget.h) takes from ORGN
 * and returns to AVLN: per layer, split into the unpaid root extraction (1 - phi) rx and the unpaid T2 draw (1 - phi) d2.
 * Integrated over the month with the SAME RKF45 weights as the state (a1 f1 + a3 f3 + a4 f4 + a5 f5 of the accepted steps; rolled back with a
 * forced step, as BAGEQ / NLSPLIT), so it is the month's integral of the payback term that deltastate() adds to AVLN and removes from ORGN.
 * Written to <output_dir>/sink_budget_fallback.csv only when model_settings.sink_budget_diag = 1 (requires n_sink_budget 1, else FATAL).
 * Default 0: nothing computed, nothing written; every model output is bit-identical either way (nothing here is read by the model).
 * Columns: stage, yr (0-based stage year), m (0 = Jan), rx_col, d2_col (g N m-2 month-1, column sums), rx_L0..rx_L11, d2_L0..d2_L11, blackhole. */
#include <string>
#include <cmath>
#include <json/json.h>
#include "temconst.h"
namespace sbdiag {
constexpr int NL = MAX_SOI_LAY;
constexpr int NW = 12;               // layers written per row
inline int on = 0;                   // model_settings.sink_budget_diag
inline double cur[2][NL] = {{0}};    // instantaneous payback rates of the last deltastate() evaluation (0 = rx, 1 = T2)
inline double stage[5][2][NL] = {{{0}}}, acc[2][NL] = {{0}}, snap[2][NL] = {{0}}, last[2][NL] = {{0}};
inline int last_blackhole = 0;
inline void zero_cur() { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) cur[q][l] = 0.0; }
inline void reset() { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) acc[q][l] = 0.0; }
inline void snapshot() { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) snap[q][l] = acc[q][l]; }
inline void restore() { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) acc[q][l] = snap[q][l]; }
inline void save_stage(int k) { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) stage[k][q][l] = cur[q][l]; }
inline void accept(double dt, double w1, double w3, double w4, double w5) {
  for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) acc[q][l] += dt * (w1 * stage[0][q][l] + w3 * stage[2][q][l] + w4 * stage[3][q][l] + w5 * stage[4][q][l]);
}
inline void finish(int blackhole) { for (int q = 0; q < 2; q++) for (int l = 0; l < NL; l++) last[q][l] = acc[q][l]; last_blackhole = blackhole; }
inline double col(int q) { double s = 0.0; for (int l = 0; l < NL; l++) s += last[q][l]; return s; }
// Parse + validate (budget_mode = already parsed n_sink_budget); returns "" or the FATAL text (m = 0 then).
inline std::string parse(const Json::Value& ms, const int budget_mode, int& m) {
  m = 0; const Json::Value v = ms.get("sink_budget_diag", 0);
  if (v.isBool() || !v.isNumeric() || !std::isfinite(v.asDouble()) || v.asDouble() != std::floor(v.asDouble()) || v.asDouble() < 0 || v.asDouble() > 1) {
    return "FATAL: model_settings.sink_budget_diag must be 0 (off) or 1 (monthly n_sink_budget ORGN-fallback CSV, output only)";
  }
  if (v.asInt() == 1 && budget_mode != 1) { return "FATAL: model_settings.sink_budget_diag 1 requires n_sink_budget 1 (it counts the budget's ORGN fallback)"; }
  m = v.asInt(); return "";
}
}  // namespace sbdiag
#endif
