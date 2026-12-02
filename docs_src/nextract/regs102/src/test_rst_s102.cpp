// S102: restart fixes F1/F2 + b2_top_min (include/Restart102.h): parse, ModelData routing, thermal sidecar, top mask.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/Restart102.h"
#include "../../include/B2Warm101.h"
#include <json/json.h>
#include <cstdio>
#ifndef S102_TESTDIR
#define S102_TESTDIR "."
#endif
TEST_SUITE("rst_s102") {
TEST_CASE("rst2::parse: defaults off; 0/1 only; b2_top_min >= 0 and needs n_b2_warm 1") {
  Json::Value ms(Json::objectValue); CHECK(rst2::parse(ms, 0).empty()); CHECK(rst2::thermal_memory == 0); CHECK(rst2::pft_frozen == 0); CHECK(rst2::b2_top_min == 0.0);
  ms["restart_thermal_memory"] = 1; ms["restart_pft_frozen"] = 1; CHECK(rst2::parse(ms, 0).empty()); CHECK(rst2::thermal_memory == 1); CHECK(rst2::pft_frozen == 1);
  ms["restart_thermal_memory"] = 2; CHECK(rst2::parse(ms, 0).find("FATAL") == 0); ms["restart_thermal_memory"] = true; CHECK(rst2::parse(ms, 0).find("FATAL") == 0); ms["restart_thermal_memory"] = 0;
  ms["restart_pft_frozen"] = 0.5; CHECK(rst2::parse(ms, 0).find("FATAL") == 0); ms["restart_pft_frozen"] = 0;
  ms["b2_top_min"] = 0.5; CHECK(rst2::parse(ms, 0).find("FATAL") == 0); CHECK(rst2::parse(ms, 1).empty()); CHECK(rst2::b2_top_min == 0.5);
  ms["b2_top_min"] = -0.1; CHECK(rst2::parse(ms, 1).find("FATAL") == 0);
}
TEST_CASE("ModelData routing") {
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; c["model_settings"]["restart_thermal_memory"] = 1;
  { ModelData m(c); CHECK(rst2::thermal_memory == 1); }
  Json::Value c2; c2["model_settings"]["thawfrac_decomp"] = 1; { ModelData m(c2); CHECK(rst2::thermal_memory == 0); CHECK(rst2::pft_frozen == 0); }
  Json::Value c3 = c2; c3["model_settings"]["b2_top_min"] = 0.5; CHECK(ut::exit_status_of([c3] { ModelData m(c3); }) == EXIT_FAILURE);
  Json::Value c4 = c2; c4["model_settings"]["n_b2_warm"] = 1; c4["model_settings"]["cn_min_target"] = 21; c4["model_settings"]["b2_maxald"] = 0.75; c4["model_settings"]["b2_top_min"] = 0.5;
  { ModelData m(c4); CHECK(rst2::b2_top_min == 0.5); CHECK(b2w::mode == 1); }
  { ModelData m(c2); CHECK(rst2::b2_top_min == 0.0); CHECK(b2w::mode == 0); }
}
TEST_CASE("thermal sidecar: round trip bitwise, missing / bad header false") {
  const std::string fn = std::string(S102_TESTDIR) + "/rst_unit_s102.nc.thermal.txt"; const double h = -1.2345678901234567e8;
  CHECK(rst2::writeThermal(fn, true, h)); bool hv = false; double x = 0; CHECK(rst2::readThermal(fn, hv, x)); CHECK(hv); CHECK(x == h);
  CHECK(!rst2::readThermal(std::string(S102_TESTDIR) + "/none.thermal.txt", hv, x));
  const std::string fb = std::string(S102_TESTDIR) + "/rst_unit_bad_s102.thermal.txt"; FILE* f = fopen(fb.c_str(), "w"); REQUIRE(f); fprintf(f, "XX 1 2\n"); fclose(f); CHECK(!rst2::readThermal(fb, hv, x));
  CHECK(rst2::thermalName("a/restart-eq.nc") == "a/restart-eq.nc.thermal.txt");
}
TEST_CASE("topMask: layers above top_min zeroed, total exact") {
  double dz[5] = {0.1, 0.2, 0.2, 0.1, 0.1}, dN[5] = {1, 2, 3, 4, 5};   // tops 0, .1, .3, .5, .6
  CHECK(rst2::topMask(5, dz, dN, 0.5) == 9.0); CHECK(dN[0] == 0.0); CHECK(dN[2] == 0.0); CHECK(dN[3] == 4.0);
  double dN2[5] = {1, 2, 3, 4, 5}; CHECK(rst2::topMask(5, dz, dN2, 0.0) == 15.0);
}
}
