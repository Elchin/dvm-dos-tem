#ifndef RESTART104_H_
#define RESTART104_H_
/* Section 104 (S104) F4: model_settings.restart_bgc_queue 0/1, default 0 (no effect, bit-identical).
 * When 1, after Soil_Bgc::set_state_from_restartdata, rebuild bdall->prvltrfcnque[il] from all 12
 * non-MISSING restartdata.prvltrfcnA[i][il] entries in written order (i = 0 first = deque front),
 * then copy the queue to bd[ip] for every PFT with restart vegcov > 0 (as assignSoilBd2pfts_monthly).
 * This fixes, behind the switch only, the upstream restore in Soil_Bgc (loop i < 10, and
 * prvltrfcnque[il].clear() *inside* the loop), which leaves at most the last of the first 10 entries.
 * Section 116: the switch is parsed by ModelData.cpp from model_settings (with the other switches; key, default
 * and validation unchanged). The former read of the run's config.js at restart load (Cohort) is removed. */
#include <string>
#include <deque>
#include <fstream>
#include <json/json.h>
namespace rst4 {
inline int bgc_queue = 0;
inline std::string parse(const Json::Value& ms) {
  bgc_queue = 0;
  auto isint01 = [](const Json::Value& v) { return !v.isBool() && v.isNumeric() && (v.asDouble() == 0.0 || v.asDouble() == 1.0); };
  const Json::Value a = ms.get("restart_bgc_queue", 0);
  if (!isint01(a)) return "FATAL: model_settings.restart_bgc_queue must be 0 or 1";
  bgc_queue = a.asInt(); return "";
}
// fill q from 12 written entries (index 0 = deque front); skip missing. Returns the new length.
inline int fillFrom12(std::deque<double>& q, const double* v, const double missing = -9999.) {
  q.clear();
  for (int i = 0; i < 12; i++) { if (v[i] != missing) q.push_back(v[i]); }
  return (int)q.size();
}
// the upstream restore (i < 10, clear inside the loop) — for the unit test only
inline int fillBuggy10(std::deque<double>& q, const double* v, const double missing = -9999.) {
  for (int i = 0; i < 10; i++) { q.clear(); if (v[i] != missing) q.push_back(v[i]); }
  return (int)q.size();
}
}  // namespace rst4
#endif
