#ifndef RESTART105_H_
#define RESTART105_H_
/* Section 105 (S105) F5: model_settings.restart_growingttime 0/1, default 0 (no effect, bit-identical).
 * Diagnosis (code read, §105): Soil_Env::set_state_from_restartdata seeds the root-zone growing degree-day
 * accumulator from the restart's annual phenology maximum: ed->d_soid.rtdpgdd = rdata.growingttime[0].
 * In a continuous run rtdpgdd is reset to 0 when the growing season ends (EnvData::grnd_endOfDay:
 * rtfrozendays >= 5 after a grow start) and only accumulates between grow start and grow end, so at the
 * end of a year (after grow end) it is 0. After a restart it is 279.1 (yr-2 maximum) until next spring's
 * grow start. Vegetation::phenology at currmind == 0 sets growingttime = ed[ip]->m_soid.rtdpgdd (279.1)
 * and later months keep the running max, so the yr-3 maximum (255.2) never replaces it: the stale value is
 * written and pushed into prvgrowingttimeque.
 * Fix behind the switch only: after the module restores, if the restored root-zone frozen-day count is
 * >= 5 (the grow-end condition, i.e. the season is over), set rtdpgdd = 0 in edall and every ed[ip]
 * (d_ and m_), as in the continuous run. Otherwise keep the upstream seed (cannot be known from the restart).
 * Section 116: the switch is parsed by ModelData.cpp from model_settings, as F4 (key, default and validation
 * unchanged). The former read of the run's config.js at restart load (Cohort) is removed. */
#include <string>
#include <fstream>
#include <json/json.h>
namespace rst5 {
inline int growingttime = 0;
inline std::string parse(const Json::Value& ms) {
  growingttime = 0;
  auto isint01 = [](const Json::Value& v) { return !v.isBool() && v.isNumeric() && (v.asDouble() == 0.0 || v.asDouble() == 1.0); };
  const Json::Value a = ms.get("restart_growingttime", 0);
  if (!isint01(a)) return "FATAL: model_settings.restart_growingttime must be 0 or 1";
  growingttime = a.asInt(); return "";
}
// the rtdpgdd value to use at restart load: 0 when on and the season is over (rtfrozendays >= 5), else the upstream seed
inline double seedRtdpgdd(const double upstream, const int rtfrozendays, const int on) {
  return (on == 1 && rtfrozendays >= 5) ? 0.0 : upstream;
}
}  // namespace rst5
#endif
