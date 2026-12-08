// S100: rh_frozen_nrelease 2 (include/FrozenRel100.h): parse, ModelData routing, net application, restart sidecar.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/FrozenRel100.h"
#include "../../include/FrozenGate98.h"
#include <json/json.h>
#include <cstdio>
#ifndef S100_TESTDIR
#define S100_TESTDIR "."
#endif
namespace {
Json::Value ms100(int tf, Json::Value n, int wn) { Json::Value c; c["model_settings"]["thawfrac_decomp"] = tf; if (!n.isNull()) c["model_settings"]["rh_frozen_nrelease"] = n; if (wn) c["model_settings"]["winter_nmin"] = wn; return c; }
}
TEST_SUITE("frz100_s100") {
TEST_CASE("frz2::parse: only value 2 is handled; needs thawfrac_decomp 1 and winter_nmin 0") {
  bool on = true; Json::Value ms(Json::objectValue);
  CHECK(frz2::parse(ms, 1, 0, on).empty()); CHECK(!on);
  ms["rh_frozen_nrelease"] = 1; CHECK(frz2::parse(ms, 1, 0, on).empty()); CHECK(!on);
  ms["rh_frozen_nrelease"] = 2; CHECK(frz2::parse(ms, 1, 0, on).empty()); CHECK(on);
  CHECK(frz2::parse(ms, 0, 0, on).find("FATAL") == 0); CHECK(!on);
  CHECK(frz2::parse(ms, 1, 2, on).find("FATAL") == 0); CHECK(!on);
  int d = 0, n = 0; CHECK(frzrh::parse(ms, 1, d, n).find("FATAL") == 0);   // the section-98 parser alone still rejects 2
}
TEST_CASE("ModelData routing: 2 -> frzrh::nrel 2; 1 -> 1; absent -> 0; 2 with thawfrac_decomp 0 or winter_nmin 1 FATAL; 3 FATAL") {
  { ModelData m(ms100(1, 2, 0)); CHECK(frzrh::nrel == 2); }
  { ModelData m(ms100(1, 1, 0)); CHECK(frzrh::nrel == 1); }
  { ModelData m(ms100(1, Json::Value(), 0)); CHECK(frzrh::nrel == 0); }
  CHECK(ut::exit_status_of([] { ModelData m(ms100(0, 2, 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms100(1, 2, 1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms100(1, 3, 0)); }) == EXIT_FAILURE);
  { ModelData m(ms100(1, Json::Value(), 0)); CHECK(frzrh::nrel == 0); }
}
TEST_CASE("applyNet: net > 0 ORGN -> hold; net < 0 from hold, then AVLN, capped; conserved") {
  frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0;
  double o = 2.0, h = 0.0, a = 0.1;
  frz2::applyNet(0.05, o, h, a); CHECK(h == doctest::Approx(0.05)); CHECK(o == doctest::Approx(1.95)); CHECK(a == 0.1);
  frz2::applyNet(-0.03, o, h, a); CHECK(h == doctest::Approx(0.02)); CHECK(a == 0.1); CHECK(frz2::imm_from_hold == doctest::Approx(0.03));
  frz2::applyNet(-0.07, o, h, a); CHECK(h == 0.0); CHECK(a == doctest::Approx(0.05)); CHECK(frz2::imm_from_avln == doctest::Approx(0.05));
  frz2::applyNet(-1.0, o, h, a); CHECK(a == 0.0); CHECK(frz2::imm_short == doctest::Approx(0.95));
  CHECK(o + h + a == doctest::Approx(2.1).epsilon(1e-14));
  double o2 = 0.01, h2 = 0.0, a2 = 0.0; frz2::applyNet(5.0, o2, h2, a2); CHECK(o2 == 0.0); CHECK(h2 == doctest::Approx(0.01));   // capped at ORGN
}
TEST_CASE("sidecar: write/read round trip bitwise; missing file -1; values beyond nmax summed to extra") {
  double h[5] = {0.1, 1.0 / 3.0, 0.0, 2.5e-9, 7.123456789012345}; const std::string fn = std::string(S100_TESTDIR) + "/frzhold_unit_s100.nc.frzhold.txt";
  CHECK(frz2::writeSidecar(fn, h, 5));
  double r[5] = {9, 9, 9, 9, 9}, ex = 9; CHECK(frz2::readSidecar(fn, r, 5, &ex) == 5); CHECK(ex == 0.0);
  for (int i = 0; i < 5; i++) { CHECK(r[i] == h[i]); }
  double r3[3], ex3 = 0; CHECK(frz2::readSidecar(fn, r3, 3, &ex3) == 5); CHECK(r3[2] == 0.0); CHECK(ex3 == h[3] + h[4]);
  CHECK(frz2::readSidecar(std::string(S100_TESTDIR) + "/no_such_file.frzhold.txt", r, 5, &ex) == -1);
  CHECK(frz2::sidecarName("x/restart-eq.nc") == "x/restart-eq.nc.frzhold.txt");
}
}
