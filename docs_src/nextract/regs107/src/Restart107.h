#ifndef RESTART107_H_
#define RESTART107_H_
/* Section 107 (S107) item 6c: model_settings.restart_debug_log 0/1, default 0.
 * Gates the restart diagnostic stderr lines added in S104/S105 (F4 restore/write queue lengths, F4 rebuild
 * message, F5 rtdpgdd seed line). Default 0 = silent. stderr only: model output is bit-identical either way.
 * Read from the run's config.js at restart load (Cohort), as F4/F5; ModelData.cpp is not patched. */
#include <string>
#include <fstream>
#include <json/json.h>
namespace rst7 {
inline int debug_log = 0;
inline std::string parse(const Json::Value& ms) {
  debug_log = 0;
  auto isint01 = [](const Json::Value& v) { return !v.isBool() && v.isNumeric() && (v.asDouble() == 0.0 || v.asDouble() == 1.0); };
  const Json::Value a = ms.get("restart_debug_log", 0);
  if (!isint01(a)) return "FATAL: model_settings.restart_debug_log must be 0 or 1";
  debug_log = a.asInt(); return "";
}
inline std::string parseFromSite(const std::string& output_dir) {
  std::string fn = "config.js";
  { std::ifstream in(fn.c_str()); if (!in) {
      std::string d = output_dir; if (!d.empty() && d.back() == '/') d.pop_back();
      const std::string::size_type p = d.rfind('/');
      if (p != std::string::npos && d.substr(p + 1) == "output") fn = d.substr(0, p) + "/config.js";
      std::ifstream in2(fn.c_str()); if (!in2) return "FATAL: S107 cannot find config.js (cwd or parent of output_dir) for restart_debug_log";
    }
  }
  std::ifstream in(fn.c_str()); Json::Value root; if (!in || !(in >> root)) return "FATAL: S107 cannot parse " + fn + " for restart_debug_log";
  return parse(root["model_settings"]);
}
inline bool on() { return debug_log == 1; }
}  // namespace rst7
#endif
