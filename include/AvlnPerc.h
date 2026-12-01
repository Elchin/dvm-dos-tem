#ifndef AVLNPERC_H_
#define AVLNPERC_H_
/* AVLNPERC (section 90, T1): default-off downward advection of AVLN between soil layers with the infiltrating water.
 *
 * Problem (sec89.md): all inorganic N input enters layer 0 (tk_ninput_layer), the model has no vertical AVLN transport ("internal N
 * transport not estimated", Soil_Bgc::deltastate), layer 0 has no roots and no mineralisation, so 83-92% of the AVLN of layers 0-4
 * sits in the 1-cm moss layer while the rooted organic layers starve (layer 3 in July).
 *
 * Form (bounded advection, PROVISIONAL design input of the Calibration-expert, section 90), per month, interface i -> i+1:
 *   F_i = r x AVLN_i x Q / (liq_i + Q [+ Qover for i = 0])            (g N m-2 month-1)
 *   with Q = monthly infiltration water qinfl (mm month-1, m_soi2l.qinfl), liq_i = layer liquid water (mm; theta_liq x dz),
 *   r = mobility factor in [0, 1] (model_settings.avln_perc_r; no value chosen, required when on).
 *   For layer 0 the denominator also holds the overland water of the same month, so the layer-0 outflow is shared between overland
 *   and percolation in proportion to their water fluxes; the legacy overland leaching term (fnloss x fnls::over) is NOT changed,
 *   which keeps r = 0 identical to off.
 *   F_i = 0 unless BOTH layer i and layer i+1 are unfrozen (ts > 0) and the top of layer i+1 is above avln_perc_maxdepth (m).
 *   No flux leaves the bottom unfrozen layer: that N leaves only through the existing drainage leaching (nothing new leaves the column).
 *   Mass: d AVLN_i += F_(i-1) - F_i, sum over layers = 0 (pure between-layer transfer). F_i <= r x AVLN_i (bounded per month).
 * Water flux choice (avln_perc_qmode): 1 = qinfl at every unfrozen interface (an upper bound: infiltrated water assumed to pass all
 *   thawed layers in the month). A per-interface Richards flux would need new storage in EnvData (full rebuild); not done (section 90).
 * Refs: none for the bounded form or r (calibration handle); advection of soluble N with percolating water is standard (e.g. DayCent
 *   N leaching between layers: Parton et al. 1996, doi:10.1029/96GB01455, not re-read for this form).
 * Process-wide inline variables set from ModelData(Json) only (key absent resets them), as resc::mode. */
#include <string>
#include <cmath>
#include <json/json.h>
namespace avlnperc {
inline int mode = 0;            // model_settings.n_avln_perc: 0 off (default), 1 on
inline double r = 0.0;          // model_settings.avln_perc_r: mobility factor [0, 1], required when on
inline int qmode = 1;           // model_settings.avln_perc_qmode: 1 = monthly qinfl at every unfrozen interface
inline double maxdepth = 1.0e30;   // model_settings.avln_perc_maxdepth (m): no transfer into a layer whose top is at or below this

// Fluxes F[i] (i -> i+1, i = 0..n-2; F[n-1] = 0). avln, liq per layer; unfrozen per layer; ztop = top depth of each layer (m).
inline void fluxes(const int n, const double avln[], const double liq[], const bool unfrozen[], const double ztop[],
                   const double q, const double qover0, const double rr, const double zmax, double F[]) {
  for (int i = 0; i < n; i++) { F[i] = 0.0; }
  if (!(rr > 0.0) || !(q > 0.0)) { return; }
  for (int i = 0; i + 1 < n; i++) {
    if (!unfrozen[i] || !unfrozen[i + 1]) { continue; }
    if (!(ztop[i + 1] < zmax)) { continue; }
    const double A = (avln[i] > 0.0) ? avln[i] : 0.0;
    const double den = ((liq[i] > 0.0) ? liq[i] : 0.0) + q + ((i == 0 && qover0 > 0.0) ? qover0 : 0.0);
    if (A > 0.0 && den > 0.0) { F[i] = rr * A * q / den; }
  }
}
// Net change per layer: d[i] = F[i-1] - F[i].
inline void layerDelta(const int n, const double F[], double d[]) {
  for (int i = 0; i < n; i++) { d[i] = ((i > 0) ? F[i - 1] : 0.0) - F[i]; }
}

inline bool valid_int(const Json::Value& v, const int lo, const int hi) {
  if (v.isBool() || !v.isNumeric()) { return false; }
  const double d = v.asDouble();
  return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi;
}
// Parse + validate; returns "" on success, else the FATAL text (then everything is reset to off).
inline std::string parse(const Json::Value& ms, int& m, double& rr, int& qm, double& zmax) {
  m = 0; rr = 0.0; qm = 1; zmax = 1.0e30;
  const Json::Value a = ms.get("n_avln_perc", 0);
  if (!valid_int(a, 0, 1)) { return "FATAL: model_settings.n_avln_perc must be 0 (off) or 1 (AVLN advection with infiltration water)"; }
  if (a.asInt() == 0) { return ""; }
  if (!ms.isMember("avln_perc_r")) { return "FATAL: model_settings.n_avln_perc 1 requires avln_perc_r (mobility factor in [0, 1]; no default is chosen)"; }
  const Json::Value b = ms["avln_perc_r"], c = ms.get("avln_perc_qmode", 1), e = ms.get("avln_perc_maxdepth", 1.0e30);
  if (b.isBool() || !b.isNumeric() || !std::isfinite(b.asDouble()) || b.asDouble() < 0.0 || b.asDouble() > 1.0) { return "FATAL: model_settings.avln_perc_r must be a number in [0, 1]"; }
  if (!valid_int(c, 1, 1)) { return "FATAL: model_settings.avln_perc_qmode must be 1 (monthly infiltration water at every unfrozen interface)"; }
  if (e.isBool() || !e.isNumeric() || !(e.asDouble() > 0.0)) { return "FATAL: model_settings.avln_perc_maxdepth must be a number > 0 (m)"; }
  m = 1; rr = b.asDouble(); qm = c.asInt(); zmax = e.asDouble();
  return "";
}
}  // namespace avlnperc
#endif
