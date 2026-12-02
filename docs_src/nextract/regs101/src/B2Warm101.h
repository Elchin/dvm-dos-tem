#ifndef B2WARM101_H_
#define B2WARM101_H_
/* Section 101 (S101): B2a warm start (PLAN_B2_warmstart_s95 §2, PLAN_B2a_warmstart_s100). Default off (n_b2_warm 0: no effect).
 *  n_b2_warm 1 = B2a: applied ONCE, when the restart is read (Cohort::set_state_from_restartdata), before the first month:
 *    per mineral soil layer (TYPEsoil 3) in the band, dN_i = max(0, C_i / cn_min_target - ORGN_i) added to ORGN_i (restart values); AVLN, C untouched.
 *    band: b2_band 1 = layer top < b2_maxald + b2_depth_below_ald (section 94 definition), 2 = active only (top < b2_maxald).
 *  n_b2_warm 2 (B2b) is not implemented (FATAL); anything else FATAL. cn_min_target required, 10..40. b2_maxald required (> 0; the restart has no ALD history).
 *  Bookkeeping: NOT NINPUT. output/b2_warm_record.json (per-layer C, ORGN before/after, dN); restart sidecar restart-eq.nc.b2warm.json next to the output
 *  restart. Guard: a restart that has the sidecar + n_b2_warm 1 is FATAL unless b2_allow_reapply 1.
 * Refs: Koyama et al. 2014 (mineral C:N 21, measured 18.9-22.5); design Calibration-expert, PROVISIONAL (s94/s95). */
#include <string>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <json/json.h>
namespace b2w {
inline int mode = 0, band = 1, allow_reapply = 0; inline double target = 0.0, depth = 0.5, maxald = 0.0; inline bool applied = false; inline double total = 0.0;
inline std::string parse(const Json::Value& ms) {
  mode = 0; band = 1; allow_reapply = 0; target = 0.0; depth = 0.5; maxald = 0.0; applied = false; total = 0.0;
  auto isint = [](const Json::Value& v) { return !v.isBool() && v.isNumeric() && v.asDouble() == std::floor(v.asDouble()); };
  const Json::Value m = ms.get("n_b2_warm", 0);
  if (!isint(m) || (m.asInt() != 0 && m.asInt() != 1 && m.asInt() != 2)) return "FATAL: model_settings.n_b2_warm must be 0 or 1 (2 = B2b, not implemented)";
  if (m.asInt() == 2) return "FATAL: model_settings.n_b2_warm 2 (B2b) is not implemented";
  if (m.asInt() == 0) return "";
  const Json::Value t = ms.get("cn_min_target", Json::Value()), b = ms.get("b2_band", 1), d = ms.get("b2_depth_below_ald", 0.5), a = ms.get("b2_maxald", Json::Value()), r = ms.get("b2_allow_reapply", 0);
  if (t.isNull() || t.isBool() || !t.isNumeric() || !(t.asDouble() >= 10.0 && t.asDouble() <= 40.0)) return "FATAL: n_b2_warm 1 requires model_settings.cn_min_target in 10..40";
  if (!isint(b) || (b.asInt() != 1 && b.asInt() != 2)) return "FATAL: model_settings.b2_band must be 1 or 2";
  if (d.isBool() || !d.isNumeric() || !(d.asDouble() >= 0.0)) return "FATAL: model_settings.b2_depth_below_ald must be >= 0";
  if (a.isNull() || a.isBool() || !a.isNumeric() || !(a.asDouble() > 0.0)) return "FATAL: n_b2_warm 1 requires model_settings.b2_maxald > 0 (m)";
  if (!isint(r) || (r.asInt() != 0 && r.asInt() != 1)) return "FATAL: model_settings.b2_allow_reapply must be 0 or 1";
  mode = 1; target = t.asDouble(); band = b.asInt(); depth = d.asDouble(); maxald = a.asDouble(); allow_reapply = r.asInt(); return "";
}
// increments; top of layer i = sum of dz above it (soil column incl. moss). Returns the sum; dN[i] = 0 outside the band.
inline double increments(const int nsl, const double* dz, const int* type, const double* C, const double* N, const double zmax, const int bnd, const double dep,
                         const double tgt, double* dN) {
  double top = 0.0, s = 0.0; const double lim = (bnd == 2) ? zmax : zmax + dep;
  for (int i = 0; i < nsl; i++) { dN[i] = 0.0; if (type[i] == 3 && top < lim) { dN[i] = std::fmax(0.0, C[i] / tgt - N[i]); s += dN[i]; } top += dz[i]; }
  return s;
}
inline std::string sidecarName(const std::string& restart) { return restart + ".b2warm.json"; }
inline std::string guard(const std::string& restart_from, const int allow) {
  if (restart_from.empty()) return "FATAL: n_b2_warm 1 needs a restart (TEM_EQ_FROM_RESTART continuation)";
  std::ifstream f(sidecarName(restart_from).c_str());
  if (f.good() && allow != 1) return "FATAL: restart '" + restart_from + "' already carries a B2 warm start (" + sidecarName(restart_from) + "); set b2_allow_reapply 1 to apply again";
  return "";
}
}  // namespace b2w
#endif
