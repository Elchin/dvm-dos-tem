// SINKBUD (section 94): unit tests for include/SinkBudget.h (pure helpers used by Soil_Bgc::deltastate). Refs: see SinkBudget.h.
#include "doctest.h"
#include "../../include/SinkBudget.h"
#include "../../include/AvlnPerc.h"
#include <json/json.h>
#include <random>
#include <cmath>

TEST_SUITE("sink_budget_s94") {

TEST_CASE("parse: absent / 0 = off; 1 needs T1 or T2; bad values FATAL and reset to off") {
  int m = 7; Json::Value ms(Json::objectValue);
  CHECK(sinkbud::parse(ms, 0, 0, m).empty()); CHECK(m == 0);
  ms["n_sink_budget"] = 0; m = 7; CHECK(sinkbud::parse(ms, 1, 1, m).empty()); CHECK(m == 0);
  ms["n_sink_budget"] = 1; m = 7; std::string e = sinkbud::parse(ms, 0, 0, m); CHECK(e.find("FATAL") == 0); CHECK(m == 0);
  m = 7; CHECK(sinkbud::parse(ms, 1, 0, m).empty()); CHECK(m == 1);
  m = 7; CHECK(sinkbud::parse(ms, 0, 1, m).empty()); CHECK(m == 1);
  m = 7; CHECK(sinkbud::parse(ms, 1, 1, m).empty()); CHECK(m == 1);
  for (Json::Value bad : {Json::Value(2), Json::Value(-1), Json::Value(0.5), Json::Value(true), Json::Value("1")}) {
    ms["n_sink_budget"] = bad; m = 7; CHECK(sinkbud::parse(ms, 1, 1, m).find("FATAL") == 0); CHECK(m == 0);
  }
}

TEST_CASE("phiOne: 1 while S <= A/tau, exactly (A/tau)/S above, 0 for A <= 0, 1 for S <= 0") {
  CHECK(sinkbud::phiOne(0.0, 0.0, 0.2) == 1.0);
  CHECK(sinkbud::phiOne(-1.0, 1.0, 0.2) == 1.0);
  CHECK(sinkbud::phiOne(5.0, 1.0, 0.2) == 1.0);            // S == A/tau
  CHECK(sinkbud::phiOne(10.0, 1.0, 0.2) == doctest::Approx(0.5).epsilon(1e-15));
  CHECK(sinkbud::phiOne(1.0, 0.0, 0.2) == 0.0);
  CHECK(sinkbud::phiOne(1.0, -1e-9, 0.2) == 0.0);
}

TEST_CASE("budget: total scaled sink <= max(A,0)/tau, untouched layers bit-identical, T1 transfer still sums to 0, per-layer N conserved") {
  std::mt19937 g(94); std::uniform_real_distribution<double> u(0.0, 1.0);
  const double tau = 0.2;
  for (int it = 0; it < 2000; it++) {
    const int n = 12; double A[n], rx[n], d2[n], fo[n], fo0[n], phi[n];
    for (int i = 0; i < n; i++) {
      A[i] = (u(g) < 0.1) ? -1e-9 * u(g) : std::pow(10.0, -6.0 + 5.0 * u(g));
      rx[i] = (u(g) < 0.3) ? 0.0 : 0.95 * std::fabs(A[i]) * (0.5 + 5.0 * u(g));
      d2[i] = (u(g) < 0.5) ? 0.0 : std::fabs(A[i]) * 6.0 * u(g);
      fo[i] = (i == n - 1) ? 0.0 : 0.3 * std::fabs(A[i]) * u(g); fo0[i] = fo[i];
    }
    sinkbud::budget(n, A, rx, d2, fo, phi, tau);
    double sd = 0.0, d[n]; avlnperc::layerDelta(n, fo, d);
    for (int i = 0; i < n; i++) {
      CAPTURE(it); CAPTURE(i);
      const double S0 = rx[i] + fo0[i] + d2[i], smax = (A[i] > 0 ? A[i] : 0.0) / tau;
      CHECK(phi[i] >= 0.0); CHECK(phi[i] <= 1.0);
      if (S0 <= smax) { CHECK(phi[i] == 1.0); CHECK(fo[i] == fo0[i]); CHECK(sinkbud::payback(phi[i], rx[i], d2[i]) == 0.0); }
      const double S1 = phi[i] * rx[i] + fo[i] + phi[i] * d2[i];
      CHECK(S1 <= smax * (1.0 + 1e-12) + 1e-300);
      // per-layer: AVLN gets -phi*(rx+d2) instead of -(rx+d2); ORGN gives the difference: AVLN + ORGN change unchanged
      const double back = sinkbud::payback(phi[i], rx[i], d2[i]);
      CHECK((-(rx[i] + d2[i]) + back) == doctest::Approx(-phi[i] * (rx[i] + d2[i])).epsilon(1e-12));
      sd += d[i];
    }
    CHECK(std::fabs(sd) <= 1e-15);
  }
}

TEST_CASE("budget: as A -> 0 the allowed drain -> 0 (no zero-order sink left)") {
  const double tau = 0.2; double A[1], rx[1] = {0.02}, d2[1] = {0.01}, fo[1], phi[1];
  for (double a : {1e-3, 1e-6, 1e-9, 1e-12}) { A[0] = a; fo[0] = 0.005; sinkbud::budget(1, A, rx, d2, fo, phi, tau);
    CHECK(phi[0] * (rx[0] + d2[0]) + fo[0] <= a / tau * (1 + 1e-12)); }
}
}
