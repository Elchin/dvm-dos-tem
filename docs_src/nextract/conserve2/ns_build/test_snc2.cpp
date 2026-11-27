// n_safetynet_conserve 2 (default 0 = legacy) in the production copy (port of wt d9336b3b, WORK_NOTES_hg_t2 sec. 45):
// L1 plus exact accumulation in the soil adapt(). The soil state y[] is float; an accepted step adds dt*f to each
// pool in float, so a large pool drops every increment below half its float spacing while the small flux
// accumulators keep it (K3P2 yr 197 Oct: -0.0817 g N, sec. 44). Level 2 sums the same float increments in double
// (Integrator::acceptStep). Refs: Higham 2002, doi:10.1137/1.9780898718027 (ch. 4); Kahan 1965, doi:10.1145/363707.363723.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
// pool (index 0) receives f per unit time from an accumulator-tracked input (index 1 books the same flux); n steps
void run(bool dacc, int n, float dt, float f, float p0, float &pool, float &acc) {
  float st[2] = {p0, 0.0f}, d4[2], yp[2] = {f, f};
  double yd[2] = {st[0], st[1]};
  for (int k = 0; k < n; ++k) {
    for (int i = 0; i < 2; ++i) d4[i] = st[i] + dt * yp[i];   // what rkf45 returns
    Integrator::acceptStep(st, d4, yd, yp, dt, true, dacc, 2);
  }
  pool = st[0]; acc = st[1];
}
Json::Value msj(const char *k, int v) { Json::Value c; c["model_settings"][k] = v; return c; }
}

TEST_SUITE("snc2") {

TEST_CASE("snc2: acceptStep legacy (level 0/1) copies the float RKF result unchanged (bit-identical)") {
  float st[3] = {1.f, 2.f, 3.f}, d4[3] = {1.5f, 2.25f, -0.125f}, yp[3] = {9.f, 9.f, 9.f};
  double yd[3] = {7., 7., 7.};
  Integrator::acceptStep(st, d4, yd, yp, 0.5f, true, false, 3);
  for (int i = 0; i < 3; ++i) { CHECK(st[i] == d4[i]); CHECK(yd[i] == 7.); }
}

TEST_CASE("snc2: float absorption of litter N into a layer ORGN (sec. 44 L2: ORGN 3.6, collapsed dt)") {
  float pool, acc;
  const int n = 133000; const float dt = 7.5e-6f, f = 0.0075f;      // dt*f ~ 5.6e-8 < half spacing of 3.6 (1.2e-7)
  run(false, n, dt, f, 3.6f, pool, acc);
  CHECK(pool == 3.6f);                                               // legacy: the layer never receives it
  CHECK(acc == doctest::Approx(n * (double)dt * f).epsilon(1e-3));   // but the flux is booked
}

TEST_CASE("snc2: level 2 keeps the same increments (double sum); pool gains what the accumulator books") {
  float pool, acc;
  const int n = 133000; const float dt = 7.5e-6f, f = 0.0075f;
  run(true, n, dt, f, 3.6f, pool, acc);
  CHECK(acc == doctest::Approx(n * (double)dt * f).epsilon(1e-3));
  CHECK(std::fabs(((double)pool - 3.6f) - (double)acc) < 3e-7);      // one float rounding of the pool
  CHECK((double)pool == doctest::Approx(3.6f + n * (double)dt * f).epsilon(1e-7));
}

TEST_CASE("snc2: level 2 conserves a large pool draining to an accumulator (wt d9336b3b case)") {
  float pool, acc; const int n = 100000; const float dt = std::ldexp(1.0f, -17), f = -0.01f;
  run(false, n, dt, f, 1500.f, pool, acc); CHECK(pool == 1500.0f);
  run(true, n, dt, f, 1500.f, pool, acc);
  CHECK(std::fabs((double)pool - 1500.0 - acc) < 1.3e-4);
}

TEST_CASE("snc2: level 2, a step forced after a negative pool (stepok false) adds nothing") {
  float st[2] = {1.f, 2.f}, d4[2] = {1.f, 2.f}, yp[2] = {100.f, -100.f};
  double yd[2] = {1.0, 2.0};
  Integrator::acceptStep(st, d4, yd, yp, 0.25f, false, true, 2);
  CHECK(st[0] == 1.f); CHECK(st[1] == 2.f); CHECK(yd[0] == 1.0); CHECK(yd[1] == 2.0);
}

TEST_CASE("snc2: ModelData accepts 0/1/2 (default 0), rejects 3 and -1") {
  ModelData md; CHECK(md.n_safetynet_conserve == 0);
  for (int v = 0; v <= 2; ++v) { ModelData m(msj("n_safetynet_conserve", v)); CHECK(m.n_safetynet_conserve == v); }
  CHECK(ut::exit_status_of([] { ModelData m(msj("n_safetynet_conserve", 3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(msj("n_safetynet_conserve", -1)); }) == EXIT_FAILURE);
  CHECK(Integrator::n_safetynet_conserve == 0);
}

} // TEST_SUITE snc2
