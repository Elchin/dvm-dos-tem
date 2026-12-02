#ifndef RESTART102_H_
#define RESTART102_H_
/* Section 102 (S102): restart hand-over fixes from the section-101 diagnosis. Both default off (0 = no effect, bit-identical).
 *  F1 restart_thermal_memory 1: the thermal_solver 1 enthalpy memory travels with the eq restart in a sidecar <restart>.thermal.txt
 *     ("THERMAL1 have h_last"); when the sidecar is present at restart, Soil_Env's Option C re-projection onto the freezing curve is skipped
 *     (enth_init_pending = false) and enth_have_last / enth_h_last are restored. No sidecar -> Option C as before (+ warning).
 *  F2 restart_pft_frozen 1: after the restart load, copy edall's restored monthsfrozen / rtfrozendays / rtunfrozendays into every PFT ed[ip]
 *     with restart vegcov > 0 (as Cohort::assignGroundEd2pfts_daily does each day). Kept behind a switch: in-process stage transitions call the same
 *     load, and identity there is not proven.
 *  b2_top_min (B2a option, S102): only band layers with top >= b2_top_min receive dN (default 0 = no lower limit); requires n_b2_warm 1 when > 0. */
#include <string>
#include <cstdio>
#include <fstream>
#include <json/json.h>
namespace rst2 {
inline int thermal_memory = 0, pft_frozen = 0; inline double b2_top_min = 0.0;
inline std::string parse(const Json::Value& ms, const int n_b2_warm) {
  thermal_memory = 0; pft_frozen = 0; b2_top_min = 0.0;
  auto isint01 = [](const Json::Value& v) { return !v.isBool() && v.isNumeric() && (v.asDouble() == 0.0 || v.asDouble() == 1.0); };
  const Json::Value a = ms.get("restart_thermal_memory", 0), b = ms.get("restart_pft_frozen", 0), t = ms.get("b2_top_min", 0.0);
  if (!isint01(a)) return "FATAL: model_settings.restart_thermal_memory must be 0 or 1";
  if (!isint01(b)) return "FATAL: model_settings.restart_pft_frozen must be 0 or 1";
  if (t.isBool() || !t.isNumeric() || !(t.asDouble() >= 0.0)) return "FATAL: model_settings.b2_top_min must be >= 0 (m)";
  if (t.asDouble() > 0.0 && n_b2_warm != 1) return "FATAL: model_settings.b2_top_min > 0 requires n_b2_warm 1";
  thermal_memory = a.asInt(); pft_frozen = b.asInt(); b2_top_min = t.asDouble(); return "";
}
inline std::string thermalName(const std::string& restart) { return restart + ".thermal.txt"; }
inline bool writeThermal(const std::string& fn, const bool have, const double h) {
  FILE* f = std::fopen(fn.c_str(), "w"); if (!f) return false; std::fprintf(f, "THERMAL1 %d %.17g\n", have ? 1 : 0, h); return std::fclose(f) == 0;
}
inline bool readThermal(const std::string& fn, bool& have, double& h) {
  std::ifstream in(fn.c_str()); if (!in) return false; std::string tag; int hv = 0; double x = 0.0; in >> tag >> hv >> x;
  if (!in || tag != "THERMAL1" || (hv != 0 && hv != 1)) return false; have = (hv == 1); h = x; return true;
}
// zero dN for layers whose top < top_min; returns the new total
inline double topMask(const int nsl, const double* dz, double* dN, const double top_min) {
  double top = 0.0, s = 0.0; for (int i = 0; i < nsl; i++) { if (top < top_min) dN[i] = 0.0; s += dN[i]; top += dz[i]; } return s;
}
}  // namespace rst2
#endif
