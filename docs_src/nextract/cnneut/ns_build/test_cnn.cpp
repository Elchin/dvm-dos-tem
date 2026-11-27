// n_cut_cn_neutral (section 52, default 0 = legacy): the structural N that the post-integration uptake cut
// (applyUptakeCut -> nushare::debitUptake / debitBounded) takes from part i also removes dC_i = dN_i x c2neven_i of
// this month's growth (npp, rg, gpp and the C pool), capped at the positive NPP and the C pool. See Vegetation_Bgc.h.
// Tests the pure helper Vegetation_Bgc::cutCNNeutral, its combination with the real debitBounded, and the parser.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/Vegetation_Bgc.h"
#include "../../include/NUptakeShare.h"
#include <json/json.h>
#include <cmath>
#include <cstring>

namespace {
Json::Value msjv2(const char *k, int v) { Json::Value c; c["model_settings"][k] = v; return c; }
const double FRG = 0.2;
}

TEST_SUITE("cnn") {

TEST_CASE("cnn: switch 0 (and any value != 1) is a no-op: all arrays bit-identical, returns 0") {
  const double s0[3] = {1.0, 0.0, 3.0}, s1[3] = {0.6, 0.0, 2.0}, d[3] = {76.5, 0.0, 58.1};
  double c[3] = {76.5, 0.0, 200.0}, npp[3] = {10.0, 0.0, 5.0}, gpp[3] = {20.0, 0.0, 9.0}, rg[3] = {2.0, 0.0, 1.0}, nn[3] = {0.7, 0.7, 0.7};
  double c0[3], n0[3], g0[3], r0[3], nn0[3];
  std::memcpy(c0, c, sizeof c); std::memcpy(n0, npp, sizeof npp); std::memcpy(g0, gpp, sizeof gpp); std::memcpy(r0, rg, sizeof rg); std::memcpy(nn0, nn, sizeof nn);
  for (int sw : {0, 2, -1}) {
    CHECK(Vegetation_Bgc::cutCNNeutral(sw, s0, s1, d, FRG, 3, c, npp, gpp, rg, nn) == 0.0);
    CHECK(std::memcmp(c0, c, sizeof c) == 0); CHECK(std::memcmp(n0, npp, sizeof npp) == 0);
    CHECK(std::memcmp(g0, gpp, sizeof gpp) == 0); CHECK(std::memcmp(r0, rg, sizeof rg) == 0); CHECK(std::memcmp(nn0, nn, sizeof nn) == 0);
  }
  CHECK(Vegetation_Bgc::n_cut_cn_neutral == 0);
}

TEST_CASE("cnn: a cut on tissue at demand C:N leaves it at demand (sphagnum-like leaf, real debitBounded)") {
  // one leaf part at demand 76.5, this month's growth 6.44 g C (July, section 51 A), structural uptake 0.084, labile 0.001
  const double d[3] = {76.5, 0.0, 0.0};
  double strn[3] = {0.1, 0.0, 0.0}, snup[3] = {0.084, 0.0, 0.0}, labn = 0.01, lnup = 0.001, smin[3];
  double c[3] = {7.65, 0.0, 0.0}, npp[3] = {6.44, 0.0, 0.0}, gpp[3] = {6.44 * 1.2 + 0.5, 0.0, 0.0}, rg[3] = {6.44 * 0.2, 0.0, 0.0}, nn[3];
  const double rm = 0.5;
  for (int i = 0; i < 3; ++i) { smin[i] = nushare::strnMinPart(c[i], d[i]); }
  double s0[3]; std::memcpy(s0, strn, sizeof strn); double taken = 0.0;
  const double r = nushare::debitBounded(0.037, labn, lnup, strn, snup, smin, 3, nushare::NS_LABN_FLOOR, taken);
  CHECK(r == 0.0);
  CHECK(strn[0] < s0[0]);
  const double crem = Vegetation_Bgc::cutCNNeutral(1, s0, strn, d, FRG, 3, c, npp, gpp, rg, nn);
  CHECK(crem == doctest::Approx((s0[0] - strn[0]) * 76.5).epsilon(1e-13));
  CHECK(c[0] / strn[0] == doctest::Approx(76.5).epsilon(1e-12));        // tissue C:N preserved
  CHECK(nn[0] == doctest::Approx(s0[0] - strn[0]).epsilon(1e-13));       // all of the structural cut neutralised
  CHECK(gpp[0] - rm - rg[0] == doctest::Approx(npp[0]).epsilon(1e-13));  // GPP - RM - RG = NPP still holds
}

TEST_CASE("cnn: C and N conservation: dC_pool = dNPP, GPP - RM - RG = NPP, N untouched, total = sum of parts") {
  const double d[3] = {50.0, 66.0, 58.0}, s0[3] = {2.0, 0.5, 3.0}, s1[3] = {1.9, 0.5, 2.95};
  double c[3] = {100.0, 33.0, 174.0}, npp[3] = {12.0, 1.0, 9.0}, rg[3] = {2.4, 0.2, 1.8}, rm[3] = {3.0, 0.4, 2.0}, gpp[3], nn[3];
  for (int i = 0; i < 3; ++i) { gpp[i] = npp[i] + rg[i] + rm[i]; }
  double c0[3], n0[3], s1c[3]; std::memcpy(c0, c, sizeof c); std::memcpy(n0, npp, sizeof npp); std::memcpy(s1c, s1, sizeof s1);
  const double tot = Vegetation_Bgc::cutCNNeutral(1, s0, s1, d, FRG, 3, c, npp, gpp, rg, nn);
  double sum = 0.0;
  for (int i = 0; i < 3; ++i) {
    CHECK(c0[i] - c[i] == doctest::Approx(n0[i] - npp[i]).epsilon(1e-14));
    CHECK(gpp[i] - rm[i] - rg[i] == doctest::Approx(npp[i]).epsilon(1e-13));
    CHECK(nn[i] * d[i] == doctest::Approx(c0[i] - c[i]).epsilon(1e-13));
    sum += c0[i] - c[i];
  }
  CHECK(std::memcmp(s1c, s1, sizeof s1) == 0);
  CHECK(tot == doctest::Approx(sum).epsilon(1e-14));
  CHECK(tot == doctest::Approx(0.1 * 50.0 + 0.05 * 58.0).epsilon(1e-13));
}

TEST_CASE("cnn: never drives C, NPP, RG or GPP negative (caps at positive NPP and C pool); negative-NPP parts unchanged") {
  const double d[4] = {76.5, 76.5, 76.5, 76.5}, s0[4] = {1.0, 1.0, 1.0, 1.0}, s1[4] = {0.5, 0.5, 0.5, 0.5};   // wants 38.25 g C each
  double c[4] = {100.0, 3.0, 100.0, 100.0}, npp[4] = {2.0, 10.0, -1.0, 50.0}, rg[4] = {0.4, 2.0, 0.0, 0.1}, rm[4] = {1.0, 1.0, 2.0, 1.0}, gpp[4], nn[4];
  for (int i = 0; i < 4; ++i) { gpp[i] = std::fmax(0.0, npp[i] + rg[i] + rm[i]); }
  Vegetation_Bgc::cutCNNeutral(1, s0, s1, d, FRG, 4, c, npp, gpp, rg, nn);
  CHECK(npp[0] == 0.0); CHECK(c[0] == doctest::Approx(98.0));                       // capped at this month's growth
  CHECK(c[1] == 0.0); CHECK(npp[1] == doctest::Approx(7.0));                        // capped at the C pool
  CHECK(npp[2] == -1.0); CHECK(c[2] == 100.0); CHECK(nn[2] == 0.0);                 // no growth -> nothing removed
  CHECK(npp[3] == doctest::Approx(50.0 - 38.25)); CHECK(rg[3] == 0.0);             // rg reduction capped at rg
  for (int i = 0; i < 4; ++i) { CHECK(c[i] >= 0.0); CHECK(rg[i] >= 0.0); CHECK(gpp[i] >= 0.0); CHECK(nn[i] >= 0.0); }
}

TEST_CASE("cnn: no structural cut means no change (s1 == s0, s1 > s0, or zero demand C:N)") {
  const double d[3] = {76.5, 0.0, 58.0}, s0[3] = {1.0, 1.0, 1.0}, s1[3] = {1.0, 0.5, 1.2};
  double c[3] = {76.5, 50.0, 58.0}, npp[3] = {5.0, 5.0, 5.0}, gpp[3] = {7.0, 7.0, 7.0}, rg[3] = {1.0, 1.0, 1.0}, nn[3];
  double c0[3], n0[3], g0[3], r0[3]; std::memcpy(c0, c, sizeof c); std::memcpy(n0, npp, sizeof npp); std::memcpy(g0, gpp, sizeof gpp); std::memcpy(r0, rg, sizeof rg);
  CHECK(Vegetation_Bgc::cutCNNeutral(1, s0, s1, d, FRG, 3, c, npp, gpp, rg, nn) == 0.0);
  CHECK(std::memcmp(c0, c, sizeof c) == 0); CHECK(std::memcmp(n0, npp, sizeof npp) == 0);
  CHECK(std::memcmp(g0, gpp, sizeof gpp) == 0); CHECK(std::memcmp(r0, rg, sizeof rg) == 0);
  for (int i = 0; i < 3; ++i) { CHECK(nn[i] == 0.0); }
}

TEST_CASE("cnn: a cut absorbed by labile uptake removes no C (only structural debits count)") {
  const double d[3] = {49.8, 0.0, 0.0};
  double strn[3] = {0.25, 0.0, 0.0}, snup[3] = {0.002, 0.0, 0.0}, labn = 0.05, lnup = 0.12, smin[3] = {0.0, 0.0, 0.0};
  double c[3] = {12.5, 0.0, 0.0}, npp[3] = {4.0, 0.0, 0.0}, gpp[3] = {6.0, 0.0, 0.0}, rg[3] = {0.8, 0.0, 0.0}, nn[3];
  double s0[3]; std::memcpy(s0, strn, sizeof strn); double taken = 0.0;
  nushare::debitBounded(0.01, labn, lnup, strn, snup, smin, 3, nushare::NS_LABN_FLOOR, taken);
  CHECK(strn[0] == s0[0]);
  CHECK(Vegetation_Bgc::cutCNNeutral(1, s0, strn, d, FRG, 3, c, npp, gpp, rg, nn) == 0.0);
  CHECK(c[0] == 12.5); CHECK(npp[0] == 4.0);
}

TEST_CASE("cnn: ModelData accepts 0/1 (default 0), rejects 2 and -1") {
  ModelData md; CHECK(md.n_cut_cn_neutral == 0);
  for (int v = 0; v <= 1; ++v) { ModelData m(msjv2("n_cut_cn_neutral", v)); CHECK(m.n_cut_cn_neutral == v); }
  CHECK(ut::exit_status_of([] { ModelData m(msjv2("n_cut_cn_neutral", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(msjv2("n_cut_cn_neutral", -1)); }) == EXIT_FAILURE);
}

} // TEST_SUITE cnn
