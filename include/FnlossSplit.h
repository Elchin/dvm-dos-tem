#ifndef FNLOSSSPLIT_H_
#define FNLOSSSPLIT_H_
/* FNSPLIT (section 90, T4): default-neutral split of the AVLN leaching coefficient fnloss into an overland and a drainage factor.
 *
 * Soil_Bgc::deltan books  lost = fnloss x dzAVLN / totdzliq x qdrain  +  fnloss x AVLN0 / liq0 x qover  (then the supply cap and the
 * n_leach_fix layer split).  With this header the two terms read
 *   drainage:  fnloss x fnls::drain x dzAVLN / totdzliq x qdrain        overland:  fnloss x fnls::over x AVLN0 / liq0 x qover
 * model_settings.fnloss_over_factor and fnloss_drain_factor: finite numbers >= 0, default 1.0 (key absent). With both at 1.0 the result
 * is bit-identical: x * 1.0 == x exactly in IEEE-754 and the factor is applied right after fnloss, so the evaluation order of the rest
 * of each product is unchanged. Section 89 showed the overland term is ~99.9% of the predicted AVLN loss (qover 220 vs qdrain 15
 * mm/yr), so the B1 "fnloss factor" acted on the layer-0 overland flush; this split lets the two be set and reported separately.
 * No published source for either factor (calibration handles, no default other than 1). Process-wide inline variables set from
 * ModelData(Json) only (key absent resets to 1.0), as resc::mode / winn::mode. */
#include <string>
#include <cmath>
#include <json/json.h>
namespace fnls {
inline double over = 1.0;    // model_settings.fnloss_over_factor
inline double drain = 1.0;   // model_settings.fnloss_drain_factor

inline bool valid_factor(const Json::Value& v) {
  if (v.isBool() || !v.isNumeric()) { return false; }
  const double d = v.asDouble();
  return std::isfinite(d) && d >= 0.0;
}
// Parse + validate; returns "" on success (sets o, d), else the FATAL text (o = d = 1 then).
inline std::string parse(const Json::Value& ms, double& o, double& d) {
  o = 1.0; d = 1.0;
  const Json::Value a = ms.get("fnloss_over_factor", 1.0), b = ms.get("fnloss_drain_factor", 1.0);
  if (!valid_factor(a)) { return "FATAL: model_settings.fnloss_over_factor must be a finite number >= 0 (default 1.0 = legacy)"; }
  if (!valid_factor(b)) { return "FATAL: model_settings.fnloss_drain_factor must be a finite number >= 0 (default 1.0 = legacy)"; }
  o = a.asDouble(); d = b.asDouble();
  return "";
}
// One-line report of the two factors (logged once by ModelData when either differs from 1).
inline std::string report(const double o, const double d) {
  return "FNSPLIT (section 90): fnloss_over_factor = " + std::to_string(o) + ", fnloss_drain_factor = " + std::to_string(d);
}
}  // namespace fnls
#endif
