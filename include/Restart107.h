#ifndef RESTART107_H_
#define RESTART107_H_
/* Section 107 (S107) item 6c: model_settings.restart_debug_log 0/1, default 0.
 * Gates the restart diagnostic stderr lines added in S104/S105 (F4 restore/write queue lengths, F4 rebuild
 * message, F5 rtdpgdd seed line). Default 0 = silent. stderr only: model output is bit-identical either way.
 * Section 116: parsed by ModelData.cpp from model_settings, as F4/F5 (key, default and validation unchanged); the former read
 * of the run's config.js at restart load (Cohort) is removed. */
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
inline bool on() { return debug_log == 1; }
}  // namespace rst7
#endif
