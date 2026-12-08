// S101: B2a warm start (include/B2Warm101.h): parse, ModelData routing, increments, guard.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/B2Warm101.h"
#include <json/json.h>
#include <cstdio>
#ifndef S101_TESTDIR
#define S101_TESTDIR "."
#endif
namespace {
Json::Value b2ms(Json::Value m, Json::Value t, Json::Value b, Json::Value a) { Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; if (!m.isNull()) c["model_settings"]["n_b2_warm"] = m;
  if (!t.isNull()) c["model_settings"]["cn_min_target"] = t; if (!b.isNull()) c["model_settings"]["b2_band"] = b; if (!a.isNull()) c["model_settings"]["b2_maxald"] = a; return c; }
}
TEST_SUITE("b2w_s101") {
TEST_CASE("b2w::parse: default off; 1 needs target 10..40 and maxald > 0; band 1/2; 2 and others FATAL") {
  Json::Value ms(Json::objectValue); CHECK(b2w::parse(ms).empty()); CHECK(b2w::mode == 0);
  ms["n_b2_warm"] = 1; CHECK(b2w::parse(ms).find("FATAL") == 0);
  ms["cn_min_target"] = 21; CHECK(b2w::parse(ms).find("FATAL") == 0);   // no maxald
  ms["b2_maxald"] = 0.75; CHECK(b2w::parse(ms).empty()); CHECK(b2w::mode == 1); CHECK(b2w::band == 1); CHECK(b2w::depth == 0.5); CHECK(b2w::target == 21.0);
  ms["b2_band"] = 2; CHECK(b2w::parse(ms).empty()); CHECK(b2w::band == 2);
  ms["b2_band"] = 3; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["b2_band"] = 2;
  ms["cn_min_target"] = 9.9; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["cn_min_target"] = 40.1; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["cn_min_target"] = 18.9;
  ms["b2_maxald"] = 0.0; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["b2_maxald"] = 0.75;
  ms["b2_allow_reapply"] = 2; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["b2_allow_reapply"] = 1; CHECK(b2w::parse(ms).empty()); CHECK(b2w::allow_reapply == 1);
  ms["n_b2_warm"] = 2; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["n_b2_warm"] = 1.5; CHECK(b2w::parse(ms).find("FATAL") == 0); ms["n_b2_warm"] = true; CHECK(b2w::parse(ms).find("FATAL") == 0);
  ms["n_b2_warm"] = 0; CHECK(b2w::parse(ms).empty()); CHECK(b2w::mode == 0);
}
TEST_CASE("ModelData routing: on/off and FATALs") {
  { ModelData m(b2ms(1, 21, 2, 0.75)); CHECK(b2w::mode == 1); CHECK(b2w::band == 2); CHECK(!b2w::applied); }
  { ModelData m(b2ms(Json::Value(), Json::Value(), Json::Value(), Json::Value())); CHECK(b2w::mode == 0); }
  CHECK(ut::exit_status_of([] { ModelData m(b2ms(1, Json::Value(), 2, 0.75)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(b2ms(2, 21, 2, 0.75)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(b2ms(1, 21, 2, Json::Value())); }) == EXIT_FAILURE);
  { ModelData m(b2ms(0, Json::Value(), Json::Value(), Json::Value())); CHECK(b2w::mode == 0); }
}
TEST_CASE("increments: mineral layers in the band only, dN >= 0, sum exact, band 1 vs 2") {
  const int n = 8; double dz[n] = {0.02, 0.1, 0.13, 0.1, 0.1, 0.2, 0.2, 0.5}; int ty[n] = {0, 1, 2, 3, 3, 3, 3, 3};
  double C[n] = {100, 2000, 3000, 2100, 4200, 2100, 2100, 2100}, N[n] = {1, 10, 10, 50, 300, 50, 50, 50}, dN[n];
  // tops: 0, .02, .12, .25, .35, .45, .65, .85
  const double s2 = b2w::increments(n, dz, ty, C, N, 0.5, 2, 0.5, 21.0, dN);
  CHECK(dN[0] == 0.0); CHECK(dN[1] == 0.0); CHECK(dN[2] == 0.0); CHECK(dN[3] == doctest::Approx(50.0)); CHECK(dN[4] == 0.0); CHECK(dN[5] == doctest::Approx(50.0)); CHECK(dN[6] == 0.0); CHECK(dN[7] == 0.0);
  CHECK(s2 == dN[3] + dN[5]);
  const double s1 = b2w::increments(n, dz, ty, C, N, 0.5, 1, 0.5, 21.0, dN);
  CHECK(dN[6] == doctest::Approx(50.0)); CHECK(dN[7] == doctest::Approx(50.0)); CHECK(s1 == doctest::Approx(200.0));
  for (int i = 0; i < n; i++) { CHECK(dN[i] >= 0.0); }
}
TEST_CASE("guard: no restart FATAL; sidecar present FATAL unless allow_reapply") {
  CHECK(b2w::guard("", 0).find("FATAL") == 0);
  const std::string r = std::string(S101_TESTDIR) + "/b2w_unit_s101.nc"; CHECK(b2w::guard(r, 0).empty());
  FILE* f = fopen(b2w::sidecarName(r).c_str(), "w"); REQUIRE(f); fprintf(f, "{}\n"); fclose(f);
  CHECK(b2w::guard(r, 0).find("FATAL") == 0); CHECK(b2w::guard(r, 1).empty());
}
}
