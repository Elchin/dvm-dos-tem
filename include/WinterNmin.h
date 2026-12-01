#ifndef WINTERNMIN_H_
#define WINTERNMIN_H_
/* WINTERN (section 83): default-off winter (frozen-layer) N mineralisation, v1.
 *
 * Problem: Soil_Bgc::deltan evaluates the net N mineralisation of a layer only for the thawed part of the layer (getNetmin returns 0
 * unless ts > 0 and the rate is rhsum x thaw share), while deltac respires frozen C at rhmoistfrozen x Q10(min(ts,0)) (Natali et al.
 * 2019, doi:10.1038/s41558-019-0592-8). The N of that frozen-season decomposition therefore never reaches AVLN: the C is respired but
 * the matching mineralised N (and the immobilisation it would feed) is left out of the budget.
 *
 * v1 (this header + Soil_Bgc::deltan): model_settings.winter_nmin
 *   0 = off (default, key absent: bit-identical, every hook is one predicted-false branch);
 *   1 = frozen part of every layer (needs thawfrac_decomp 1);
 *   2 = frozen part of the seasonally frozen layers only: the layer weight is the fraction of the layer above the permafrost table
 *       (Soil_Bgc::rhFrozenTableDepth, the max of this year's and the previous year's ALD), so layers that never thaw get no winter N.
 * model_settings.winter_nimmob_mode: demand scalar of the frozen part
 *   0 = frozen microbial demand scalar equal to the frozen C scalar (bgcpar.rhmoistfrozen), water = liquid + ice (v1 default when on);
 *   1 = the as-is knmoist scalar with liquid water only, so a frozen layer (liq = 0) has no immobilisation: maximum release (a bound).
 * The frozen net term is  w x getNetmin(nimmob_fz, C, ORGN, rhsum x (1 - thaw share), nmincnsoil, decay, micbnup, ts_gate = 1)  added
 * to the layer netnmin: a pure ORGN -> AVLN transfer, so layer N is conserved by construction. The thawed-part term, getNetmin and
 * getNimmob are unchanged.  Refs: Natali et al. 2019 (frozen respiration); Schimel & Bennett 2004, doi:10.1890/03-8002 (N
 * mineralisation/immobilisation); the frozen demand scalar choice: no published source (stated assumption, see sec83.md).
 * The two switches are process-wide inline variables (as bageq::on) set from ModelData(Json) only; the default ModelData() does not reset them. */
#include <string>
#include <cmath>
#include <json/json.h>
namespace winn {
inline int mode = 0;          // model_settings.winter_nmin: 0 off, 1 all frozen layers, 2 seasonally frozen layers only
inline int nimmob_mode = 0;   // model_settings.winter_nimmob_mode: 0 frozen scalar = rhmoistfrozen (liq+ice), 1 as-is knmoist / liquid (max release)

// Weight of the frozen part of a layer: 0 off, 1 mode 1, fraction of the layer above the permafrost table for mode 2.
inline double layerWeight(const int m, const double frac_above_table) {
  if (m == 1) { return 1.0; }
  if (m == 2) { return frac_above_table < 0.0 ? 0.0 : (frac_above_table > 1.0 ? 1.0 : frac_above_table); }
  return 0.0;
}
// Soil moisture scalar of the frozen-part N demand (nm 0: the frozen C scalar rhmoistfrozen; nm 1: the layer's knmoist as is).
inline double nimmobKsoil(const int nm, const double knmoist, const double rhmoistfrozen) { return nm == 0 ? rhmoistfrozen : knmoist; }
// Water used in the frozen-part demand (nm 0: liquid + ice, a frozen layer holds no liquid; nm 1: liquid only, getNimmob then returns 0 at liq <= 0).
inline double nimmobWater(const int nm, const double liq, const double ice) { return nm == 0 ? (liq + ice) : liq; }

inline bool valid_int01(const Json::Value& v, const int lo, const int hi) {
  if (v.isBool() || !v.isNumeric()) { return false; }
  const double d = v.asDouble();
  return std::isfinite(d) && d == std::floor(d) && d >= lo && d <= hi;
}
// Parse + validate the two keys; returns "" on success (and sets m, nm), else the FATAL text.
inline std::string parse(const Json::Value& ms, const int thawfrac_decomp, const int nimmob_thawshare, int& m, int& nm) {
  m = 0; nm = 0;
  const Json::Value a = ms.get("winter_nmin", 0), b = ms.get("winter_nimmob_mode", 0);
  if (!valid_int01(a, 0, 2)) { return "FATAL: model_settings.winter_nmin must be 0 (off), 1 (frozen part of all layers) or 2 (seasonally frozen layers only)"; }
  if (!valid_int01(b, 0, 1)) { return "FATAL: model_settings.winter_nimmob_mode must be 0 (frozen demand scalar = rhmoistfrozen) or 1 (as-is knmoist/liquid: maximum release)"; }
  const int ai = a.asInt(), bi = b.asInt();
  if (ai != 0 && thawfrac_decomp != 1) { return "FATAL: model_settings.winter_nmin != 0 requires thawfrac_decomp = 1 (it uses the thawed share of that decomposition)"; }
  if (ai != 0 && bi == 0 && nimmob_thawshare == 2) { return "FATAL: model_settings.winter_nmin != 0 with winter_nimmob_mode 0 is incompatible with nimmob_thawshare 2 (demand scaled by the thawed share would double-count the frozen scalar)"; }
  m = ai; nm = bi;
  return "";
}
}  // namespace winn
#endif
