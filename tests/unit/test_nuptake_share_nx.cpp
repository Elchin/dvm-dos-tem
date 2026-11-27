// NEXTRACT option (c): model_settings.n_uptake_shared_cap (default 0 = legacy, bit-identical).
// Pure helpers nushare::allocate (per-layer 0.95 x AVLN budget shared pro rata by all PFTs, water filling)
// and nushare::distribute (layer-limited soil-side extraction). See include/NUptakeShare.h.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/Vegetation_Bgc.h"
#include "../../include/NUptakeShare.h"
#include <cmath>
#include <random>
#include <vector>

TEST_CASE("NX(c) default is off (legacy)") {
  CHECK(Vegetation_Bgc::n_uptake_shared_cap == 0);
  CHECK(Soil_Bgc::n_uptake_shared_cap == 0);
}

TEST_CASE("NX(c) allocate: nothing binds -> pro rata split of the full demand") {
  const int np = 2, nl = 3;
  double d[np] = {0.3, 0.1}, w[np * nl] = {1, 2, 1, 0, 1, 3}, B[nl] = {10, 10, 10}, a[np * nl];
  double t = nushare::allocate(np, nl, d, w, B, a);
  CHECK(t == doctest::Approx(0.4));
  CHECK(a[0] == doctest::Approx(0.075)); CHECK(a[1] == doctest::Approx(0.15)); CHECK(a[2] == doctest::Approx(0.075));
  CHECK(a[3] == 0.0); CHECK(a[4] == doctest::Approx(0.025)); CHECK(a[5] == doctest::Approx(0.075));
}

TEST_CASE("NX(c) allocate: one PFT equals the legacy cap min(d, 0.95 sum AVLN) over its layers") {
  std::mt19937 rng(7); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 2000; k++) {
    const int nl = 1 + k % 12;
    std::vector<double> w(nl), B(nl), a(nl); double sB = 0.0;
    for (int l = 0; l < nl; l++) {
      const double av = (U(rng) < 0.2) ? 0.0 : U(rng) * 0.5;
      B[l] = 0.95 * av; w[l] = (av > 0.0) ? U(rng) + 1e-3 : 0.0; sB += B[l];
    }
    double d = U(rng) * 1.5;
    double t = nushare::allocate(1, nl, &d, w.data(), B.data(), a.data());
    CHECK(t == doctest::Approx(std::min(d, sB)).epsilon(1e-9));
    for (int l = 0; l < nl; l++) { CHECK(a[l] <= B[l] * (1 + 1e-12) + 1e-15); }
  }
}

TEST_CASE("NX(c) allocate: overlapping PFTs share a layer pro rata and never exceed its budget") {
  const int np = 2, nl = 1;
  double d[np] = {0.6, 0.2}, w[np] = {1, 1}, B[1] = {0.4}, a[np];
  double t = nushare::allocate(np, nl, d, w, B, a);
  CHECK(t == doctest::Approx(0.4));
  CHECK(a[0] == doctest::Approx(0.3)); CHECK(a[1] == doctest::Approx(0.1));   // 3:1 like the demands
}

TEST_CASE("NX(c) allocate: the legacy double count (4 PFTs x 0.95 AVLN) is removed") {
  const int np = 4, nl = 2;
  double d[np] = {1, 1, 1, 1}, w[np * nl] = {1, 1, 1, 1, 1, 1, 1, 1}, B[nl] = {0.95 * 0.3, 0.95 * 0.2}, a[np * nl];
  double legacy = 0.0; for (int p = 0; p < np; p++) { legacy += std::min(d[p], 0.95 * 0.5); }
  CHECK(legacy == doctest::Approx(4 * 0.475));                    // 3.8x the column budget
  double t = nushare::allocate(np, nl, d, w, B, a);
  CHECK(t == doctest::Approx(0.475));
}

TEST_CASE("NX(c) allocate: unplaced demand is re-spread to the PFT's other layers (water filling)") {
  const int np = 1, nl = 2;
  double d[1] = {0.5}, w[2] = {1, 1}, B[2] = {0.1, 1.0}, a[2];
  nushare::allocate(np, nl, d, w, B, a);
  CHECK(a[0] == doctest::Approx(0.1)); CHECK(a[1] == doctest::Approx(0.4));
}

TEST_CASE("NX(c) allocate: disjoint layer sets give each PFT its own single-PFT result") {
  const int np = 2, nl = 2;
  double d[np] = {0.5, 0.05}, w[np * nl] = {1, 0, 0, 1}, B[nl] = {0.2, 0.3}, a[np * nl];
  nushare::allocate(np, nl, d, w, B, a);
  CHECK(a[0] == doctest::Approx(0.2)); CHECK(a[1] == 0.0); CHECK(a[2] == 0.0); CHECK(a[3] == doctest::Approx(0.05));
}

TEST_CASE("NX(c) allocate: zero demand, zero budget, zero weights -> zero, no NaN") {
  const int np = 3, nl = 2;
  double d[np] = {0.0, 0.4, -1.0}, w[np * nl] = {1, 1, 0, 0, 1, 1}, B[nl] = {0.0, 0.0}, a[np * nl];
  double t = nushare::allocate(np, nl, d, w, B, a);
  CHECK(t == 0.0);
  for (int i = 0; i < np * nl; i++) { CHECK(a[i] == 0.0); CHECK(std::isfinite(a[i])); }
}

TEST_CASE("NX(c) allocate: random property test (budget, demand, non-negativity)") {
  std::mt19937 rng(11); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 3000; k++) {
    const int np = 1 + k % 10, nl = 1 + (k / 10) % 22;
    std::vector<double> d(np), w(np * nl), B(nl), a(np * nl);
    for (int p = 0; p < np; p++) { d[p] = U(rng) * 2; for (int l = 0; l < nl; l++) { w[p * nl + l] = (U(rng) < 0.4) ? 0.0 : U(rng); } }
    for (int l = 0; l < nl; l++) { B[l] = (U(rng) < 0.15) ? 0.0 : U(rng) * 0.3; }
    double t = nushare::allocate(np, nl, d.data(), w.data(), B.data(), a.data()), sB = 0.0, sd = 0.0;
    for (int l = 0; l < nl; l++) {
      double s = 0.0; for (int p = 0; p < np; p++) { s += a[p * nl + l]; CHECK(a[p * nl + l] >= 0.0); }
      CHECK(s <= B[l] * (1 + 1e-9) + 1e-15); sB += B[l];
    }
    for (int p = 0; p < np; p++) {
      double s = 0.0; for (int l = 0; l < nl; l++) { s += a[p * nl + l]; if (w[p * nl + l] <= 0.0) { CHECK(a[p * nl + l] == 0.0); } }
      CHECK(s <= d[p] * (1 + 1e-9) + 1e-15); sd += d[p];
    }
    CHECK(t <= std::min(sd, sB) * (1 + 1e-9) + 1e-15);
  }
}

TEST_CASE("NX(c) distribute: fitting case is the legacy prepareIntegration arithmetic") {
  std::mt19937 rng(3); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 1000; k++) {
    const int n = 1 + k % 15; std::vector<double> ex(n), av(n), out(n), ref(n);
    double totex = 0, totav = 0, excess = 0, head = 0;
    for (int i = 0; i < n; i++) { ex[i] = U(rng) * 0.1; av[i] = U(rng) * 0.3; }
    for (int i = 0; i < n; i++) {     // legacy (Soil_Bgc::prepareIntegration, de49c6d5)
      double e = fmax(0., ex[i]), v = fmax(0., av[i]); totex += e; totav += v; ref[i] = fmin(e, v); excess += e - ref[i]; head += v - ref[i];
    }
    if (excess > 0. && totex <= totav && head > 0.) { for (int i = 0; i < n; i++) { ref[i] += excess * (fmax(0., av[i]) - ref[i]) / head; } }
    if (excess > 0. && !(totex <= totav && head > 0.)) { continue; }
    CHECK(nushare::distribute(n, ex.data(), av.data(), out.data()) == 0);
    for (int i = 0; i < n; i++) { CHECK(out[i] == ref[i]); }
  }
}

TEST_CASE("NX(c) distribute: over-drawn column keeps the total and limits each layer to AVLN + its share") {
  double ex[3] = {0.009, 0.5, 0.6}, av[3] = {0.0009, 0.4, 0.5}, out[3];
  CHECK(nushare::distribute(3, ex, av, out) == 1);
  const double totex = 1.109, rest = totex - 0.9009;
  CHECK(out[0] + out[1] + out[2] == doctest::Approx(totex));
  for (int i = 0; i < 3; i++) { CHECK(out[i] == doctest::Approx(av[i] + rest * ex[i] / totex)); }
  CHECK(out[0] < ex[0]);    // the near-empty layer is no longer overdrawn ~10x (legacy: raw ex)
  double ex2[2] = {0.1, 0.0}, av2[2] = {-0.01, 0.0}, out2[2];
  CHECK(nushare::distribute(2, ex2, av2, out2) == 1);
  CHECK(out2[0] == doctest::Approx(0.1)); CHECK(out2[1] == 0.0);
}
