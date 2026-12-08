#ifndef RESTART108_H_
#define RESTART108_H_
/* S108 d2m_transfer_cn (default 0 = off, bit-identical): humification of the deep-C (d2m, gates 1/3) transfer.
 * N moved with mobile C = C/CN_src + alpha*max(0, C/CN_tgt - C/CN_src). The extra N is drawn from the donor layer's
 * organic N (capped at half of what the donor keeps), so column N is conserved (receivers get w*mn, sum w = 1).
 * AVLN-first was not implemented: del_sois.avln is assigned later in the step, and donor AVLN is ~0.003-0.014 g/m2
 * vs ORGN ~10-200 g/m2 (S107), so it is immaterial; AVLN-only remains an open choice.
 * Section 117: parsed by ModelData.cpp from model_settings (keys, defaults and validation unchanged); the former lazy read of
 * ./config.js at the first transfer (no config.js in the cwd -> silently off) is removed. Paths come from the IO block (setPaths). */
#include <string>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <json/json.h>
namespace d2mcn {
inline int on = 0; inline double alpha = 0.0, cn_tgt = 25.0; inline bool parsed = false;
inline std::string out_dir = "output/", restart_from = "";   // S117: set by ModelData from IO.output_dir / IO.restart_from
inline void setPaths(const std::string& od, const std::string& rf) { out_dir = od; if (!out_dir.empty() && out_dir.back() != '/') out_dir += "/"; restart_from = rf; }
inline std::string sidecar() { return out_dir + "restart-eq.nc.d2mcn.txt"; }   // S109 refs sidecar (was cwd-relative output/...)
inline std::string parse(const Json::Value& ms) {
  on = 0; alpha = 0.0; cn_tgt = 25.0;
  const Json::Value a = ms.get("d2m_transfer_cn", 0), b = ms.get("d2m_transfer_cn_alpha", 0.0), c = ms.get("d2m_transfer_cn_target", 25.0);
  if (a.isBool() || !a.isNumeric() || (a.asDouble() != 0.0 && a.asDouble() != 1.0)) return "FATAL: model_settings.d2m_transfer_cn must be 0 or 1";
  if (b.isBool() || !b.isNumeric() || !(b.asDouble() >= 0.0 && b.asDouble() <= 1.0)) return "FATAL: d2m_transfer_cn_alpha must be in [0,1]";
  if (c.isBool() || !c.isNumeric() || !(c.asDouble() > 0.0)) return "FATAL: d2m_transfer_cn_target must be > 0";
  on = a.asInt(); alpha = b.asDouble(); cn_tgt = c.asDouble(); return "";
}
inline void parseOnce() {
  if (parsed) { return; }
  parsed = true;   // S117: values already parsed by ModelData (no config.js read)
}
// extra N moved with mobile C cmob from a donor whose own share is dn (= cmob/CN_src) and organic N orgn
inline double extraN(double cmob, double dn, double orgn, double a, double cnt) {
  if (!(a > 0.0) || !(cmob > 0.0) || !(cnt > 0.0)) return 0.0;
  const double want = a * std::fmax(0.0, cmob / cnt - dn);
  return std::fmin(want, 0.5 * std::fmax(0.0, orgn - dn));
}
}  // namespace d2mcn
#endif
