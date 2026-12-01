#ifndef NLEACHSPLIT_H_
#define NLEACHSPLIT_H_
/* NLSPLIT (section 91, T4 output): default-off, output-only monthly split of the inorganic N leaching (NLOST AVLN part) into the overland part
 * (layer 0, fnloss x fnloss_over_factor x AVLN0/liq0 x qover) and the drainage part (fnloss x fnloss_drain_factor x dzAVLN/totdzliq x qdrain),
 * after the supply cap (Soil_Bgc::leach_over / leach_drain, n_leach_fix 1; with n_leach_fix 0 everything is booked as drainage).
 * Integrated over the month with the SAME RKF45 weights as the state (a1 f1 + a3 f3 + a4 f4 + a5 f5 of the accepted steps; rolled back with a forced
 * step like BAGEQ), so over + drain = the month's integrated AVLN loss (up to float rounding of y). Written to <output_dir>/nleach_split.csv only
 * when model_settings.nleach_split_out = 1 (default 0: nothing computed, nothing written; all other outputs bit-identical either way).
 * Columns: stage, yr (stage year, 0-based), m (0 = Jan), over, drain, (g N m-2 month-1), avlnlost (bdall m_soi2l.avlnlost of the month, check),
 * orgnlost (DON of the month), blackhole (1 = forced step: split values are the pre-safety-net integrals). */
#include <string>
#include <cmath>
#include <json/json.h>
namespace nlsplit {
inline int on = 0;   // model_settings.nleach_split_out
inline double stage[5][2] = {{0}}, acc[2] = {0, 0}, snap[2] = {0, 0}, last[2] = {0, 0};
inline int last_blackhole = 0;
inline void reset() { acc[0] = acc[1] = 0.0; }
inline void snapshot() { snap[0] = acc[0]; snap[1] = acc[1]; }
inline void restore() { acc[0] = snap[0]; acc[1] = snap[1]; }
// after delta() of RKF45 stage k (0..4): instantaneous overland / drainage parts of the AVLN loss rate
inline void save_stage(int k, double over, double drain, int leach_fix, double total) {
  if (leach_fix == 1) { stage[k][0] = over; stage[k][1] = drain; } else { stage[k][0] = 0.0; stage[k][1] = total; }
}
inline void accept(double dt, double w1, double w3, double w4, double w5) {
  for (int q = 0; q < 2; q++) { acc[q] += dt * (w1 * stage[0][q] + w3 * stage[2][q] + w4 * stage[3][q] + w5 * stage[4][q]); }
}
inline void finish(int blackhole) { last[0] = acc[0]; last[1] = acc[1]; last_blackhole = blackhole; }
// Parse + validate; returns "" on success, else the FATAL text (m = 0 then).
inline std::string parse(const Json::Value& ms, int& m) {
  m = 0; const Json::Value v = ms.get("nleach_split_out", 0);
  if (v.isBool() || !v.isNumeric() || !std::isfinite(v.asDouble()) || v.asDouble() != std::floor(v.asDouble()) || v.asDouble() < 0 || v.asDouble() > 1) {
    return "FATAL: model_settings.nleach_split_out must be 0 (off) or 1 (monthly overland / drainage N leaching CSV, output only)";
  }
  m = v.asInt(); return "";
}
}  // namespace nlsplit
#endif
