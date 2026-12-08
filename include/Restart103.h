#ifndef RESTART103_H_
#define RESTART103_H_
/* Section 103 (S103) F3: extends F1 (model_settings.restart_thermal_memory 1, default 0 = no effect, bit-identical). With the switch on the restart
 * sidecar <restart>.thermal.txt is written as THERMAL2 and carries, besides the enthalpy memory (have, h_last):
 *  - the previous-day snow state that Snow_Env reads before it is refreshed: ed->d_snws.swesum (sublimation test on the first day), snowthick, extraswe
 *    (Snow_Env::set_state_from_restartdata zeroes swesum/snowthick; diagnosis S102, energy_daily day 0: the continuous run sublimates, the restart does not);
 *  - the between-step enthalpy bookings pending for the next thermal step (enth_bk_snow/water/layer/fire, enth_rm_snow/water, enth_wk_layer;
 *    diagnostics only: they move the day-0 snow change from 'unattr' back to 'bsnow'/'rsnow');
 *  - Soil_Env::seb_fc_last (SEB canopy fraction memory; used only with SEB on).
 * The reader accepts THERMAL1 (S102; enthalpy memory only) and THERMAL2. Values written with %.17g (exact round trip). */
#include <string>
#include <cstdio>
#include <fstream>
#include <sstream>
namespace rst3 {
struct ThermalMem {
  int ver = 0; bool have = false; double h = 0.0;
  double swesum = 0.0, snowthick = 0.0, extraswe = 0.0;
  double bk_snow = 0.0, bk_water = 0.0, bk_layer = 0.0, bk_fire = 0.0, rm_snow = 0.0, rm_water = 0.0, wk_layer = 0.0, fc_last = 0.0;
};
inline bool writeThermal2(const std::string& fn, const ThermalMem& m) {
  FILE* f = std::fopen(fn.c_str(), "w"); if (!f) return false;
  std::fprintf(f, "THERMAL2 %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", m.have ? 1 : 0, m.h, m.swesum, m.snowthick, m.extraswe,
               m.bk_snow, m.bk_water, m.bk_layer, m.bk_fire, m.rm_snow, m.rm_water, m.wk_layer, m.fc_last);
  return std::fclose(f) == 0;
}
// true and m filled (m.ver = 1 or 2) on a valid THERMAL1/THERMAL2 line; false otherwise (m untouched)
inline bool readThermalAny(const std::string& fn, ThermalMem& m) {
  std::ifstream in(fn.c_str()); if (!in) return false; std::string line; if (!std::getline(in, line)) return false;
  std::istringstream s(line); std::string tag; int hv = -1; ThermalMem t; s >> tag >> hv >> t.h;
  if (!s || (hv != 0 && hv != 1)) return false; t.have = (hv == 1);
  if (tag == "THERMAL1") { t.ver = 1; m = t; return true; }
  if (tag != "THERMAL2") return false;
  s >> t.swesum >> t.snowthick >> t.extraswe >> t.bk_snow >> t.bk_water >> t.bk_layer >> t.bk_fire >> t.rm_snow >> t.rm_water >> t.wk_layer >> t.fc_last;
  if (!s) return false; std::string extra; if (s >> extra) return false;
  t.ver = 2; m = t; return true;
}
}  // namespace rst3
#endif
