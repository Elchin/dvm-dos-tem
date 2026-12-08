#ifndef FROZENREL100_H_
#define FROZENREL100_H_
/* Section 100 (S100): rh_frozen_nrelease 2 = hold-until-thaw v2 (PLAN_frz_nrelease_v2_s99.md). Default off; values 0/1 keep the §98 meaning
 * (include/FrozenGate98.h, unchanged; its parser still rejects 2, ModelData routes 2 here).
 *  - Monthly, after the soil step, per layer, frozen part above the permafrost table: rh_fz = RH x (1 - thawed share) x above-table weight.
 *  - Net N with the winter_nmin expressions (getNimmob with winn::nimmobWater / winn::nimmobKsoil, getNetmin with ts gate 1).
 *  - net > 0: ORGN -> hold (capped at ORGN). net < 0 (immobilisation): from the layer hold first, then from AVLN capped at the available
 *    AVLN (monthly amounts: a plain availability cap; the PLAN's per-step G1 limiter needs a per-step implementation), booked to ORGN.
 *  - ts > 0 in the month: hold -> AVLN (as v1).
 *  - Held pool in a restart sidecar: <restart>.frzhold.txt ("FRZHOLD2 n" then n values, %.17g). Missing file at start -> hold 0 + warning;
 *    layer count mismatch -> held N of the extra layers to the deepest AVLN at the first month (conserves) + warning.
 *  - FATAL with winter_nmin != 0 (both would book the frozen-part N); requires thawfrac_decomp 1.
 * Refs: as WinterNmin.h (section 83); design choices: Calibration-expert, PROVISIONAL (s99). */
#include <string>
#include <cmath>
#include <cstdio>
#include <vector>
#include <fstream>
#include <sstream>
#include <json/json.h>
namespace frz2 {
inline double imm_from_hold = 0.0, imm_from_avln = 0.0, imm_short = 0.0;   // diag (year)
inline std::string parse(const Json::Value& ms, const int thawfrac_decomp, const int winn_mode, bool& on) {
  on = false; const Json::Value v = ms.get("rh_frozen_nrelease", 0);
  if (v.isBool() || !v.isNumeric() || v.asDouble() != 2.0) { return ""; }   // not value 2: section-98 parser decides
  if (thawfrac_decomp != 1) { return "FATAL: model_settings.rh_frozen_nrelease 2 requires thawfrac_decomp = 1"; }
  if (winn_mode != 0) { return "FATAL: model_settings.rh_frozen_nrelease 2 is not allowed with winter_nmin != 0 (both book the frozen-part N)"; }
  on = true; return "";
}
// one layer, one month (net from getNetmin). Conserves orgn + h + avln exactly in exact arithmetic.
inline void applyNet(const double net, double& orgn, double& h, double& avln) {
  if (net > 0.0) { const double dn = std::fmin(net, std::fmax(orgn, 0.0)); orgn -= dn; h += dn; return; }
  if (net < 0.0) {
    double need = -net;
    const double a = std::fmin(need, std::fmax(h, 0.0)); h -= a; orgn += a; need -= a; imm_from_hold += a;
    const double b = std::fmin(need, std::fmax(avln, 0.0)); avln -= b; orgn += b; need -= b; imm_from_avln += b; imm_short += need;
  }
}
inline std::string sidecarName(const std::string& restart) { return restart + ".frzhold.txt"; }
inline bool writeSidecar(const std::string& fn, const double* h, const int n) {
  FILE* f = std::fopen(fn.c_str(), "w"); if (!f) return false;
  std::fprintf(f, "FRZHOLD2 %d\n", n); for (int i = 0; i < n; i++) std::fprintf(f, "%.17g\n", h[i]);
  return std::fclose(f) == 0;
}
// returns number of values read (-1: no file / bad header). Values beyond nmax are summed into *extra.
inline int readSidecar(const std::string& fn, double* h, const int nmax, double* extra) {
  std::ifstream in(fn.c_str()); if (!in) return -1;
  std::string tag; int n = 0; in >> tag >> n; if (tag != "FRZHOLD2" || n < 0) return -1;
  *extra = 0.0; for (int i = 0; i < nmax; i++) h[i] = 0.0;
  for (int i = 0; i < n; i++) { double v = 0.0; in >> v; if (!in) return -1; if (i < nmax) h[i] = v; else *extra += v; }
  return n;
}
}  // namespace frz2
#endif
