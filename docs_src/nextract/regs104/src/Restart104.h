#ifndef RESTART104_H_
#define RESTART104_H_
/* Section 104 (S104) F4: model_settings.restart_bgc_queue 0/1, default 0 (no effect, bit-identical).
 * When 1, after Soil_Bgc::set_state_from_restartdata, rebuild bdall->prvltrfcnque[il] from all 12
 * non-MISSING restartdata.prvltrfcnA[i][il] entries in written order (i = 0 first = deque front),
 * then copy the queue to bd[ip] for every PFT with restart vegcov > 0 (as assignSoilBd2pfts_monthly).
 * This fixes, behind the switch only, the upstream restore in Soil_Bgc (loop i < 10, and
 * prvltrfcnque[il].clear() *inside* the loop), which leaves at most the last of the first 10 entries.
 * The switch is read from the run's config.js at restart load (Cohort); ModelData.cpp is not patched,
 * so ModelData.o does not need a recompile (item cap 0.004). */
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
inline std::string parseFromSite(const std::string& output_dir) {
  std::string fn = "config.js";
  { std::ifstream in(fn.c_str()); if (!in) {
      std::string d = output_dir; if (!d.empty() && d.back() == '/') d.pop_back();
      const std::string::size_type p = d.rfind('/');
      if (p != std::string::npos && d.substr(p + 1) == "output") fn = d.substr(0, p) + "/config.js";
      std::ifstream in2(fn.c_str()); if (!in2) return "FATAL: S104 cannot find config.js (cwd or parent of output_dir) for restart_bgc_queue";
    }
  }
  std::ifstream in(fn.c_str()); Json::Value root; if (!in || !(in >> root)) return "FATAL: S104 cannot parse " + fn + " for restart_bgc_queue";
  return parse(root["model_settings"]);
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
