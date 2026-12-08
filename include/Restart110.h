#ifndef RESTART110_H_
#define RESTART110_H_
/* S110: organic re-init at restart load (default off). model_settings.org_reinit_cn (0/1), org_reinit_cn_target (default 55).
 * At Soil_Bgc::set_state_from_restartdata, organic layers (TYPEsoil 1 or 2) get orgN raised so C:N = target (never lowered).
 * N source: booked one-time EXTERNAL initial-state adjustment (not drawn from mineral layers: L7 is already C:N ~40 vs measured 19-23,
 * L4-L6 260-350, mineral AVLN ~0.03 g/m2). Logged to stderr and output/restart-eq.nc.orgreinit.txt (per-layer and total g N/m2);
 * only this step is exempt from the N closure check. Chain-safe: if <restart_from>.orgreinit.txt exists the adjustment is skipped and the record carried forward. */
#include <json/json.h>
#include <fstream>
#include <iostream>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <cmath>
namespace orgri {
inline int on = 0; inline double cn_tgt = 55.0; inline bool done = false; inline double added = 0.0;
inline std::string out_dir = "output/", restart_from = "";   // S117: set by ModelData from IO.output_dir / IO.restart_from
inline void setPaths(const std::string& od, const std::string& rf) { out_dir = od; if (!out_dir.empty() && out_dir.back() != '/') out_dir += "/"; restart_from = rf; }
inline std::string sidecar() { return out_dir + "restart-eq.nc.orgreinit.txt"; }   // S110 re-init record (was cwd-relative output/...)
inline std::string parse(const Json::Value& ms) {
  on = 0; cn_tgt = 55.0;
  const Json::Value o = ms.get("org_reinit_cn", 0), t = ms.get("org_reinit_cn_target", 55.0);
  if (o.isBool() || !o.isNumeric() || !(o.asDouble() == 0.0 || o.asDouble() == 1.0)) return "FATAL: org_reinit_cn must be 0 or 1";
  if (t.isBool() || !t.isNumeric() || !(t.asDouble() >= 10.0 && t.asDouble() <= 200.0)) return "FATAL: org_reinit_cn_target must be in [10, 200]";
  on = o.asInt(); cn_tgt = t.asDouble(); return "";
}
// raise organic-layer orgN so C:N = tgt (never removes N); returns total N added; add[i] per layer
inline double apply(const int* type, const double* c, double* orgn, int n, double tgt, double* add) {
  double s = 0.0;
  for (int i = 0; i < n; i++) {
    add[i] = 0.0;
    if ((type[i] == 1 || type[i] == 2) && c[i] > 0.0) {
      const double need = c[i] / tgt - std::fmax(orgn[i], 0.0);
      if (need > 0.0) { orgn[i] = std::fmax(orgn[i], 0.0) + need; add[i] = need; s += need; }
    }
  }
  return s;
}
inline void atRestart(const int* type, const double* rawc, const double* soma, const double* sompr, const double* somcr, double* orgn, int n) {
  if (done) { return; }
  done = true;   // S117: on / cn_tgt parsed by ModelData; paths from IO (setPaths)
  if (on != 1) { return; }
  const std::string rf = restart_from, mk = sidecar();
  std::ifstream prev(rf + ".orgreinit.txt");
  if (prev) { std::ofstream o(mk); o << prev.rdbuf(); std::cerr << "ORGREINIT skipped (applied upstream)" << std::endl; return; }
  double c[64], add[64]; const int m = n < 64 ? n : 64;
  for (int i = 0; i < m; i++) c[i] = rawc[i] + soma[i] + sompr[i] + somcr[i];
  added = apply(type, c, orgn, m, cn_tgt, add);
  std::FILE* f = std::fopen(mk.c_str(), "w");
  if (f) { std::fprintf(f, "EXTERNAL_INITIAL_N_ADJUSTMENT_gm2 %.17g target %.17g\n", added, cn_tgt); for (int i = 0; i < m; i++) { if (add[i] > 0.0) std::fprintf(f, "%d %.17g\n", i, add[i]); } std::fclose(f); }
  std::cerr << "ORGREINIT external N added g/m2 " << added << std::endl;
}
}  // namespace orgri
#endif
