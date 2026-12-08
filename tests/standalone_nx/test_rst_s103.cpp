// S103 unit test (standalone, no model objects): THERMAL2 sidecar round trip (bit exact), THERMAL1 back-compatibility, rejects.
#include "Restart103.h"
#include <cstring>
#include <cstdio>
#include <cmath>
#include <string>
static int fails = 0, checks = 0;
#define CHECK(c) do { checks++; if (!(c)) { fails++; std::printf("FAIL line %d: %s\n", __LINE__, #c); } } while (0)
static bool same(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
static void put(const std::string& fn, const char* s) { FILE* f = std::fopen(fn.c_str(), "w"); std::fputs(s, f); std::fclose(f); }
int main(int argc, char** argv) {
  const std::string d = argc > 1 ? argv[1] : ".";
  // 1 round trip, awkward values
  rst3::ThermalMem a; a.have = true; a.h = -1012247037.0392761; a.swesum = 101.23456789012345; a.snowthick = 0.31415926535897931; a.extraswe = 1e-300;
  a.bk_snow = -6942578.2680000001; a.bk_water = -0.0; a.bk_layer = 3.3e-17; a.bk_fire = 0.0; a.rm_snow = 488392.89240000001; a.rm_water = -1.0 / 3.0; a.wk_layer = 2.0 / 3.0; a.fc_last = 0.9;
  const std::string f2 = d + "/rst_unit_s103.nc.thermal.txt";
  CHECK(rst3::writeThermal2(f2, a));
  rst3::ThermalMem b; CHECK(rst3::readThermalAny(f2, b)); CHECK(b.ver == 2); CHECK(b.have);
  const double* pa[] = {&a.h, &a.swesum, &a.snowthick, &a.extraswe, &a.bk_snow, &a.bk_water, &a.bk_layer, &a.bk_fire, &a.rm_snow, &a.rm_water, &a.wk_layer, &a.fc_last};
  const double* pb[] = {&b.h, &b.swesum, &b.snowthick, &b.extraswe, &b.bk_snow, &b.bk_water, &b.bk_layer, &b.bk_fire, &b.rm_snow, &b.rm_water, &b.wk_layer, &b.fc_last};
  for (int i = 0; i < 12; i++) CHECK(same(*pa[i], *pb[i]));
  // 2 THERMAL1 (S102 sidecar) still read: enthalpy memory only, snow fields stay default
  const std::string f1 = d + "/rst_unit_s103_v1.thermal.txt"; put(f1, "THERMAL1 1 -1012247037.0392761\n");
  rst3::ThermalMem c; CHECK(rst3::readThermalAny(f1, c)); CHECK(c.ver == 1); CHECK(c.have); CHECK(same(c.h, -1012247037.0392761)); CHECK(c.swesum == 0.0 && c.bk_snow == 0.0);
  // 3 rejects: bad tag, bad have flag, truncated THERMAL2, trailing junk, missing file; m untouched on failure
  const std::string fb = d + "/rst_unit_s103_bad.thermal.txt";
  rst3::ThermalMem e; e.h = 7.0;
  put(fb, "THERMAL3 1 2 3 4 5 6 7 8 9 10 11 12 13\n"); CHECK(!rst3::readThermalAny(fb, e)); CHECK(e.h == 7.0);
  const std::string fb2 = d + "/rst_unit_s103_bad2.thermal.txt"; put(fb2, "THERMAL2 2 1 2 3 4 5 6 7 8 9 10 11 12\n"); CHECK(!rst3::readThermalAny(fb2, e));
  const std::string fb3 = d + "/rst_unit_s103_bad3.thermal.txt"; put(fb3, "THERMAL2 1 1 2 3 4 5\n"); CHECK(!rst3::readThermalAny(fb3, e));
  const std::string fb4 = d + "/rst_unit_s103_bad4.thermal.txt"; put(fb4, "THERMAL2 1 1 2 3 4 5 6 7 8 9 10 11 12 13\n"); CHECK(!rst3::readThermalAny(fb4, e));
  CHECK(!rst3::readThermalAny(d + "/rst_unit_s103_missing.thermal.txt", e)); CHECK(e.h == 7.0);
  std::printf("rst_s103: %d checks, %d failed\n", checks, fails);
  return fails ? 1 : 0;
}
