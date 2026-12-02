#ifndef FROZENGATE98_H_
#define FROZENGATE98_H_
/* Section 98, three default-off switches (helpers only; the model code is in Soil_Bgc.cpp / ModelData.cpp / Cohort.cpp, tag S98):
 *  (1) d2m_transfer_gate 3 (GATE3): deep(humic)->mineral SOM transfer with the FULL gate-0 donor amount, but only when some
 *      top-mineral receiver thickness is thawed (f > 0), deposited by the gate-1 thawed-thickness weights (frozen receivers get
 *      nothing). C and N leave together at the donor C:N, or not at all (as gate 1). PLAN_gate_variant_s97.md.
 *  (2) rh_deep_frozen_mode 1 (FRZRH option i): no frozen respiration in the part of a layer below the permafrost table
 *      (table = rhFrozenTableDepth, as rh_frozen_mode 1 / d2m gate). Only the legacy frozen term (1-f)(1-w) rhmoistfrozen
 *      Q10^(min(ts,0)/10) is removed; the thawed term and the above-table frozen term are unchanged; the thawed share is
 *      rescaled so the thawed-part RH (N mineralisation gate) is unchanged. Value 2 (steeper sub-zero dependence) is NOT
 *      implemented: no verified source value (FATAL). Requires thawfrac_decomp 1.
 *  (3) rh_frozen_nrelease 1 (FRZRH option ii): monthly, after the soil step, the frozen-part RH above the table
 *      (RH x (1 - thawed share) x above-table weight) releases N at the layer pool N:C from ORGN into a held pool;
 *      the held N goes to the layer AVLN in the first month the layer has ts > 0 (winter_nmin mode-2 idea, held until thaw).
 *      The held pool is NOT in the restart (continuous runs only; documented limitation). Requires thawfrac_decomp 1.
 * Refs: Koven et al. 2013 doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019 doi:10.1029/2018MS001583 (transport only within
 *   the active layer); frozen-soil respiration and N: design choices (Calibration-expert, PROVISIONAL, s97). */
#include <string>
#include <cmath>
#include <json/json.h>
namespace frzrh {
constexpr int NL = 64;
inline int deep_mode = 0;            // model_settings.rh_deep_frozen_mode
inline int nrel = 0;                 // model_settings.rh_frozen_nrelease
inline double hold[NL] = {0.0};      // option ii: held N by layer (g N m-2)
inline double yin = 0.0, yout = 0.0; // option ii: N moved into / out of the held pool this year
inline long yrs = 0;                 // option ii: years reported
inline bool vint(const Json::Value& v, int lo, int hi) { if (v.isBool() || !v.isNumeric()) return false; const double d = v.asDouble(); return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi; }
inline bool validGate(const Json::Value& v) { return vint(v, 0, 3); }
inline double donorFactor(const int gate, const double f) { return (gate == 3 && f > 0.0) ? 1.0 : f; }
inline std::string parse(const Json::Value& ms, const int thawfrac_decomp, int& d, int& n) {
  d = 0; n = 0;
  const Json::Value a = ms.get("rh_deep_frozen_mode", 0), b = ms.get("rh_frozen_nrelease", 0);
  if (!vint(a, 0, 1)) { return "FATAL: model_settings.rh_deep_frozen_mode must be 0 (legacy) or 1 (no frozen respiration below the permafrost table); 2 (steeper sub-zero dependence) is not implemented (no verified source value)"; }
  if (!vint(b, 0, 1)) { return "FATAL: model_settings.rh_frozen_nrelease must be 0 (legacy) or 1 (frozen-part N released at the pool N:C into a held pool, to AVLN at thaw)"; }
  if ((a.asInt() == 1 || b.asInt() == 1) && thawfrac_decomp != 1) { return "FATAL: model_settings.rh_deep_frozen_mode 1 / rh_frozen_nrelease 1 require thawfrac_decomp = 1"; }
  d = a.asInt(); n = b.asInt(); return "";
}
// option i: remove the legacy below-table frozen term from E; thawshare rescaled so thawshare*E (thawed part) is unchanged
inline double stopBelow(const double E, const double fthaw, const double w_above, const double efr_leg, double& thawshare) {
  const double f = std::fmin(1.0, std::fmax(0.0, fthaw)), w = std::fmin(1.0, std::fmax(0.0, w_above));
  const double below = (1.0 - f) * (1.0 - w) * efr_leg;
  if (!(below > 0.0)) { return E; }
  const double En = std::fmax(0.0, E - below);
  const double th = thawshare * E;
  thawshare = (En > 0.0) ? std::fmin(1.0, th / En) : 0.0;
  return En;
}
// option ii: one layer, one month. rh = month RH (all pools), thawshare = thawed share, w_above = above-table weight,
// c = layer SOM C, orgn/avln/hold in-out, thawed = ts > 0 this month. Returns N moved into hold (>= 0).
inline double nrelLayer(const double rh, const double thawshare, const double w_above, const double c, double& orgn, double& h, double& avln, const bool thawed) {
  double dn = 0.0;
  if (thawed) { avln += h; yout += h; h = 0.0; return 0.0; }
  const double fz = rh * (1.0 - std::fmin(1.0, std::fmax(0.0, thawshare))) * std::fmin(1.0, std::fmax(0.0, w_above));
  if (fz > 0.0 && c > 0.0 && orgn > 0.0) { dn = std::fmin(orgn, fz * orgn / c); orgn -= dn; h += dn; yin += dn; }
  return dn;
}
inline double holdTotal() { double s = 0.0; for (int i = 0; i < NL; i++) s += hold[i]; return s; }
}  // namespace frzrh
#endif
