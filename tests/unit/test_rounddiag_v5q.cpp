// M1RND (section 75): unit tests of include/RoundDiag.h (default-off float32 rounding accumulator of the soil N pools).
#include "doctest.h"
#include "RoundDiag.h"
#include <cmath>
#include <cstring>

TEST_CASE("rounddiag: off by default, on for any value except unset, empty and 0") {
  CHECK_FALSE(rounddiag::enabled_from(NULL));
  CHECK_FALSE(rounddiag::enabled_from(""));
  CHECK_FALSE(rounddiag::enabled_from("0"));
  CHECK(rounddiag::enabled_from("1"));
  CHECK(rounddiag::enabled_from("/tmp/x.txt"));
  CHECK(rounddiag::enabled_from("00"));
}

TEST_CASE("rounddiag: err is exact, zero for float values, and (double)f + err == d bit for bit") {
  const double reps[] = {0.0, 1.0, 0.5, 1017.99646, 7600.0, 3.1e-3, -2.5, 1.0e-30};
  for (double d : reps) {
    const float f = (float)d;
    const double e = rounddiag::err(d, f);
    CHECK((double)f + e == d);
    CHECK(std::fabs(e) <= std::ldexp(std::fabs((double)f), -24) * 1.0000001 + 1e-45);
  }
  CHECK(rounddiag::err(0.5, 0.5f) == 0.0);
  CHECK(rounddiag::err(1024.0 + std::ldexp(1.0, -16), 1024.0f) == std::ldexp(1.0, -16));  // ulp(1024) = 2^-13: below half an ulp, rounds down
}

TEST_CASE("rounddiag: accumulation over pools and months matches an independent sum, split by where and class") {
  rounddiag::Acc a;
  double ref[2][3] = {{0, 0, 0}, {0, 0, 0}};
  double d1[3] = {1017.9964615534379, 295.4868727799097, 0.1234567890123};
  double d2[2] = {2.3282003402709961, 0.0017391219735145569};
  double d3[1] = {12.34567890123456};
  for (int m = 0; m < 24; m++) {
    float f1[3], f2[2], f3[1];
    for (int i = 0; i < 3; i++) { d1[i] += 0.0137 * (m + 1) + 1e-5 * i; f1[i] = (float)d1[i]; ref[1][0] += d1[i] - (double)f1[i]; }
    for (int i = 0; i < 2; i++) { d2[i] += 0.0031 * (m + 2); f2[i] = (float)d2[i]; ref[0][1] += d2[i] - (double)f2[i]; }
    d3[0] += 0.5 * (m % 3); f3[0] = (float)d3[0]; ref[1][2] += d3[0] - (double)f3[0];
    a.add(rounddiag::END, rounddiag::ORGN, d1, f1, 3);
    a.add(rounddiag::START, rounddiag::AVLN, d2, f2, 2);
    a.add(rounddiag::END, rounddiag::WDEBRISN, d3, f3, 1);
    a.endMonth(m == 5);
  }
  CHECK(a.sum[1][0] == doctest::Approx(ref[1][0]).epsilon(1e-12));
  CHECK(a.sum[0][1] == doctest::Approx(ref[0][1]).epsilon(1e-12));
  CHECK(a.sum[1][2] == doctest::Approx(ref[1][2]).epsilon(1e-12));
  CHECK(a.sum[0][0] == 0.0); CHECK(a.sum[1][1] == 0.0); CHECK(a.sum[0][2] == 0.0);
  CHECK(a.n[1][0] == 72); CHECK(a.n[0][1] == 48); CHECK(a.n[1][2] == 24);
  CHECK(a.months == 24); CHECK(a.skipped == 1);
  CHECK(a.total() == doctest::Approx(ref[1][0] + ref[0][1] + ref[1][2]).epsilon(1e-12));
  CHECK(a.asum[1][0] >= std::fabs(a.sum[1][0]));
  CHECK(a.series.size() == 12);  // two years x 6 cumulative values
  CHECK(a.series[6 + 3] == doctest::Approx(a.sum[1][0]).epsilon(1e-12));  // year 2, END orgn = final cumulative
}

TEST_CASE("rounddiag: a pool that is already a float value contributes exactly zero (the legacy write-back path)") {
  rounddiag::Acc a;
  float f[4] = {1017.99646f, 0.0f, 12.5f, 3.1e-3f}; double d[4];
  for (int i = 0; i < 4; i++) { d[i] = (double)f[i]; }
  a.add(rounddiag::START, rounddiag::ORGN, d, f, 4); a.endMonth(false);
  CHECK(a.total() == 0.0); CHECK(a.asum[0][0] == 0.0);
}

TEST_CASE("rounddiag: format lists totals, the six classes and the yearly cumulative rows") {
  rounddiag::Acc a; double d[1] = {1.0 + std::ldexp(1.0, -30)}; float f[1] = {(float)d[0]};
  for (int m = 0; m < 12; m++) { a.add(rounddiag::END, rounddiag::ORGN, d, f, 1); a.endMonth(false); }
  const std::string s = a.format();
  CHECK(s.find("ROUNDDIAG months 12 skipped 0") != std::string::npos);
  CHECK(s.find("ROUNDDIAG end orgn n 12") != std::string::npos);
  CHECK(s.find("ROUNDDIAG start avln n 0") != std::string::npos);
  CHECK(s.find("ROUNDDIAG Y 1 ") != std::string::npos);
  CHECK(a.sum[1][0] == doctest::Approx(12 * std::ldexp(1.0, -30)).epsilon(1e-12));
}
