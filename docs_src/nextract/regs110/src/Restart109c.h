#ifndef RESTART109_H_
#define RESTART109_H_
/* S109 additions to d2m_transfer_cn (Restart108.h): model_settings.d2m_transfer_cn_mode (default 0 = S108 behaviour).
 * mode 1 (G): S108 extra draw, but capped so the donor's C:N after the move stays <= guard x its reference C:N
 *   (d2m_transfer_cn_guard, default 1.20 since S110, t333u). Reference = donor layer C:N at its first transfer in the chain; kept in
 *   <restart>.d2mcn.txt (written to output/restart-eq.nc.d2mcn.txt, read from IO.restart_from + ".d2mcn.txt") so a
 *   restarted leg uses the same references (restart exactness). Organic-N non-negative/half cap kept.
 * mode 2 (R): no extra N. N moves at source C:N; the fraction f = max(0, 1 - CN_tgt/CN_src) of the moved C is respired
 *   (booked to the donor layer's per-pool Rh), so the matter arrives at CN_tgt. C closes via Rh; N exactly as legacy. */
#include "Restart108.h"
#include <cstdio>
namespace d2mcn {
inline int mode = 0; inline double guard = 1.20; inline double ref[64]; inline bool ref_init = false; inline int ref_dirty = 0;
inline void refInit() { if (!ref_init) { for (int i = 0; i < 64; i++) ref[i] = -1.0; ref_init = true; } }
inline std::string parse109(const Json::Value& ms) {
  mode = 0; guard = 1.20;
  const Json::Value m = ms.get("d2m_transfer_cn_mode", 0), g = ms.get("d2m_transfer_cn_guard", 1.20);
  if (m.isBool() || !m.isNumeric() || !(m.asDouble() == 0.0 || m.asDouble() == 1.0 || m.asDouble() == 2.0)) return "FATAL: d2m_transfer_cn_mode must be 0, 1 or 2";
  if (g.isBool() || !g.isNumeric() || !(g.asDouble() >= 1.0)) return "FATAL: d2m_transfer_cn_guard must be >= 1";
  mode = m.asInt(); guard = g.asDouble(); return "";
}
inline void loadRefs(const std::string& fn) {
  refInit(); std::FILE* f = std::fopen(fn.c_str(), "r"); if (!f) return;
  int i; double v; while (std::fscanf(f, "%d %lf", &i, &v) == 2) { if (i >= 0 && i < 64) { ref[i] = v; ref_dirty = 1; } }   // S109b: re-save on first use so chained legs keep the sidecar std::fclose(f);
}
inline void saveRefs(const std::string& fn) {
  std::FILE* f = std::fopen(fn.c_str(), "w"); if (!f) return;
  for (int i = 0; i < 64; i++) { if (ref[i] > 0.0) std::fprintf(f, "%d %.17g\n", i, ref[i]); } std::fclose(f); ref_dirty = 0;
}
inline void parseOnce109() {   // after Restart108 parseOnce; same config.js
  static bool done = false; if (done) { return; }
  done = true; refInit();
  std::ifstream in("config.js"); if (!in) { return; }
  Json::Value root; if (!(in >> root)) { return; }
  const std::string e = parse109(root["model_settings"]); if (!e.empty()) { std::cerr << e << std::endl; std::exit(EXIT_FAILURE); }
  const std::string rf = root["IO"].get("restart_from", "").asString(); if (on == 1 && mode == 1 && !rf.empty()) loadRefs(rf + ".d2mcn.txt");
}
// mode 1: capture the reference once, then cap the extra so donor C:N after the move <= guard*ref
inline double guardCap(int il, double totsomc, double cmob, double orgn, double dn, double ex) {
  refInit(); if (il < 0 || il >= 64 || !(orgn > 0.0) || !(totsomc > 0.0)) return 0.0;
  if (ref[il] <= 0.0) { ref[il] = totsomc / orgn; ref_dirty = 1; }
  const double nkeep_min = (totsomc - cmob) / (guard * ref[il]);   // N the donor must keep
  return std::fmax(0.0, std::fmin(ex, (orgn - dn) - nkeep_min));
}
// mode 2: respired fraction of the moved C
inline double respFrac(double totsomc, double orgn, double cnt) {
  if (!(orgn > 0.0) || !(totsomc > 0.0) || !(cnt > 0.0)) return 0.0;
  return std::fmax(0.0, 1.0 - cnt / (totsomc / orgn));
}
}  // namespace d2mcn
#endif
