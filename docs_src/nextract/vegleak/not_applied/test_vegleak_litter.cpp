// VEGLEAK (section 43): litter placement closure (include/LitterPlace.h).
#include "doctest.h"
#include "../../include/LitterPlace.h"
#include <cmath>

TEST_CASE("VEGLEAK no shallow layer: above-ground litter goes to the first non-moss layer") {
  // moss, deep, deep, mineral: legacy placed only root litter (0.03 + 0.01) -> 0.08 of 0.12 g N missing
  int type[4] = {0, 2, 2, 3};
  double c[4] = {0.0, 1.5, 0.5, 0.0}, n[4] = {0.0, 0.03, 0.01, 0.0};
  double mc = -1, mn = -1;
  int j = lplace::placeMissing(4, type, c, n, 6.0, 0.12, mc, mn);
  CHECK(j == 1);
  CHECK(mn == doctest::Approx(0.08));
  CHECK(mc == doctest::Approx(4.0));
  CHECK(n[0] + n[1] + n[2] + n[3] == doctest::Approx(0.12));
  CHECK(c[0] + c[1] + c[2] + c[3] == doctest::Approx(6.0));
}
TEST_CASE("VEGLEAK legacy placement complete: nothing changes") {
  int type[3] = {1, 2, 3};
  double c[3] = {2.0, 1.0, 0.5}, n[3] = {0.05, 0.02, 0.01};
  double mc, mn;
  int j = lplace::placeMissing(3, type, c, n, 3.5, 0.08, mc, mn);
  CHECK(j == 0);
  CHECK(mc == 0.0);
  CHECK(mn == doctest::Approx(0.0).epsilon(1e-12));
  CHECK(n[0] == doctest::Approx(0.05));
  CHECK(c[1] == 1.0);
}
TEST_CASE("VEGLEAK root litter in a moss layer is moved, moss entries zeroed") {
  int type[3] = {0, 1, 2};
  double c[3] = {0.7, 2.0, 1.0}, n[3] = {0.01, 0.05, 0.02};   // moss-layer entries are never applied
  double mc, mn;
  int j = lplace::placeMissing(3, type, c, n, 3.7, 0.08, mc, mn);
  CHECK(j == 1);
  CHECK(n[0] == 0.0); CHECK(c[0] == 0.0);
  CHECK(mn == doctest::Approx(0.01)); CHECK(mc == doctest::Approx(0.7));
  CHECK(n[1] + n[2] == doctest::Approx(0.08));
}
TEST_CASE("VEGLEAK never removes litter and leaves an all-moss column unchanged") {
  int type[2] = {1, 2};
  double c[2] = {2.0, 1.0}, n[2] = {0.05, 0.03};   // placed more than the total (rounding): no removal
  double mc, mn;
  lplace::placeMissing(2, type, c, n, 2.9, 0.07, mc, mn);
  CHECK(mc == 0.0); CHECK(mn == 0.0); CHECK(n[0] == 0.05); CHECK(c[0] == 2.0);
  int tm[2] = {0, 0}; double cm[2] = {0.3, 0.1}, nm[2] = {0.01, 0.0};
  CHECK(lplace::placeMissing(2, tm, cm, nm, 1.0, 0.1, mc, mn) == -1);
  CHECK(cm[0] == 0.3); CHECK(nm[0] == 0.01); CHECK(mc == 0.0); CHECK(mn == 0.0);
}
TEST_CASE("VEGLEAK N closure of the soil litter input over a sequence of columns") {
  // random-ish columns: total placed always equals the vegetation litter N (to rounding)
  for (int k = 0; k < 50; k++) {
    int type[5]; double c[5], n[5], tc = 0, tn = 0;
    for (int i = 0; i < 5; i++) { type[i] = (k + i) % 4; c[i] = 0.1 * ((k * 7 + i * 3) % 5); n[i] = c[i] / 40.0; }
    for (int i = 0; i < 5; i++) { if (type[i] > 0) { tc += c[i]; tn += n[i]; } }
    tc += 0.5 + 0.01 * k; tn += (0.5 + 0.01 * k) / 30.0;   // unplaced above-ground litter
    double mc, mn;
    int j = lplace::placeMissing(5, type, c, n, tc, tn, mc, mn);
    REQUIRE(j >= 0);
    double sc = 0, sn = 0; for (int i = 0; i < 5; i++) { sc += c[i]; sn += n[i]; }
    CHECK(std::fabs(sn - tn) < 1e-12); CHECK(std::fabs(sc - tc) < 1e-12);
  }
}
