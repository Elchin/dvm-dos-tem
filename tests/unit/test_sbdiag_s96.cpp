// SBDIAG (section 96): unit tests for include/SinkBudgetDiag.h (output-only counter of the n_sink_budget ORGN fallback).
#include "doctest.h"
#include "../../include/SinkBudgetDiag.h"
#include "../../include/SinkBudget.h"
#include <json/json.h>
#include <cmath>
TEST_SUITE("sbdiag_s96") {
TEST_CASE("parse: absent / 0 off; 1 needs n_sink_budget 1; bad values FATAL, reset to off") {
  int m = 7; Json::Value ms(Json::objectValue);
  CHECK(sbdiag::parse(ms, 0, m).empty()); CHECK(m == 0);
  ms["sink_budget_diag"] = 1; m = 7; CHECK(sbdiag::parse(ms, 0, m).find("FATAL") == 0); CHECK(m == 0);
  m = 7; CHECK(sbdiag::parse(ms, 1, m).empty()); CHECK(m == 1);
  ms["sink_budget_diag"] = 0; m = 7; CHECK(sbdiag::parse(ms, 1, m).empty()); CHECK(m == 0);
  for (Json::Value bad : {Json::Value(2), Json::Value(-1), Json::Value(0.5), Json::Value(true), Json::Value("1")}) {
    ms["sink_budget_diag"] = bad; m = 7; CHECK(sbdiag::parse(ms, 1, m).find("FATAL") == 0); CHECK(m == 0);
  }
}
TEST_CASE("integration: constant rates over accepted steps with RKF45 4th-order weights give rate x time; snapshot/restore roll back") {
  const double a1 = 25.0 / 216.0, a3 = 1408.0 / 2565.0, a4 = 2197.0 / 4104.0, a5 = -0.2;   // weights sum to 1
  sbdiag::reset(); sbdiag::zero_cur();
  sbdiag::cur[0][2] = 0.3; sbdiag::cur[1][2] = 0.1; sbdiag::cur[0][6] = 0.05;
  for (int k = 0; k < 5; k++) sbdiag::save_stage(k);
  double t = 0.0; const double dts[] = {0.25, 0.125, 0.125, 0.5};
  for (double dt : dts) { sbdiag::accept(dt, a1, a3, a4, a5); t += dt; }
  sbdiag::snapshot(); sbdiag::accept(0.5, a1, a3, a4, a5); sbdiag::restore();   // a rolled-back forced step leaves no trace
  sbdiag::finish(0);
  CHECK(sbdiag::last[0][2] == doctest::Approx(0.3 * t).epsilon(1e-14));
  CHECK(sbdiag::last[1][2] == doctest::Approx(0.1 * t).epsilon(1e-14));
  CHECK(sbdiag::col(0) == doctest::Approx(0.35 * t).epsilon(1e-14));
  CHECK(sbdiag::col(1) == doctest::Approx(0.1 * t).epsilon(1e-14));
  sbdiag::reset(); sbdiag::finish(1); CHECK(sbdiag::col(0) == 0.0); CHECK(sbdiag::last_blackhole == 1);
}
TEST_CASE("counter = payback split: (1-phi) rx + (1-phi) d2 == sinkbud::payback") {
  const double phi = 0.37, rx = 0.8, d2 = 0.15;
  CHECK((1 - phi) * rx + (1 - phi) * d2 == doctest::Approx(sinkbud::payback(phi, rx, d2)).epsilon(1e-15));
  CHECK(sinkbud::payback(1.0, rx, d2) == 0.0);
}
}
