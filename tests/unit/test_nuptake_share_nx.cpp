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

// ---------------- NEXTRACT2 (v2): n_uptake_shared_cap 2, post-hoc per-layer scaling of the ACTUAL uptake ----------------
TEST_CASE("NX2 scaleLayers: nothing exceeds the budget -> unchanged, no cut") {
  const int np = 3, nl = 2;
  double ex[np * nl] = {0.1, 0.2, 0.05, 0.0, 0.3, 0.1}, B[nl] = {1.0, 1.0}, cut[np] = {0, 0, 0};
  double ex0[np * nl]; for (int i = 0; i < np * nl; i++) ex0[i] = ex[i];
  CHECK(nushare::scaleLayers(np, nl, ex, B, cut) == 0);
  for (int i = 0; i < np * nl; i++) CHECK(ex[i] == ex0[i]);
  for (int p = 0; p < np; p++) CHECK(cut[p] == 0.0);
}
TEST_CASE("NX2 scaleLayers: one over-drawn layer is scaled pro rata, others untouched") {
  const int np = 2, nl = 2;
  double ex[np * nl] = {0.3, 0.1, 0.1, 0.1}, B[nl] = {0.2, 1.0}, cut[np] = {0, 0};
  CHECK(nushare::scaleLayers(np, nl, ex, B, cut) == 1);
  CHECK(ex[0] == doctest::Approx(0.15)); CHECK(ex[2] == doctest::Approx(0.05));
  CHECK(ex[1] == 0.1); CHECK(ex[3] == 0.1);
  CHECK(cut[0] == doctest::Approx(0.15)); CHECK(cut[1] == doctest::Approx(0.05));
}
TEST_CASE("NX2 scaleLayers: zero or negative budget removes the whole layer extraction") {
  const int np = 2, nl = 1;
  double ex[np] = {0.2, 0.1}, B[nl] = {-0.5}, cut[np] = {0, 0};
  CHECK(nushare::scaleLayers(np, nl, ex, B, cut) == 1);
  CHECK(ex[0] == 0.0); CHECK(ex[1] == 0.0); CHECK(cut[0] == doctest::Approx(0.2)); CHECK(cut[1] == doctest::Approx(0.1));
}
TEST_CASE("NX2 scaleLayers: random property - layer sums <= budget, cut = removed, shares kept") {
  std::mt19937 rng(11); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 3000; k++) {
    const int np = 1 + k % 7, nl = 1 + (k / 7) % 15;
    std::vector<double> ex(np * nl), ex0(np * nl), B(nl), cut(np, 0.0);
    for (int i = 0; i < np * nl; i++) { ex[i] = (U(rng) < 0.3) ? 0.0 : U(rng); ex0[i] = ex[i]; }
    for (int l = 0; l < nl; l++) B[l] = 2.0 * U(rng);
    nushare::scaleLayers(np, nl, ex.data(), B.data(), cut.data());
    double rem = 0.0, ct = 0.0;
    for (int l = 0; l < nl; l++) {
      double s = 0.0, s0 = 0.0;
      for (int p = 0; p < np; p++) { s += ex[p * nl + l]; s0 += ex0[p * nl + l]; CHECK(ex[p * nl + l] <= ex0[p * nl + l]); CHECK(ex[p * nl + l] >= 0.0); }
      CHECK(s <= B[l] * (1 + 1e-12) + 1e-15);
      if (s0 <= B[l]) { for (int p = 0; p < np; p++) CHECK(ex[p * nl + l] == ex0[p * nl + l]); }
      else if (s0 > 0) { for (int p = 0; p < np; p++) CHECK(ex[p * nl + l] == doctest::Approx(ex0[p * nl + l] * B[l] / s0)); }
      rem += s0 - s;
    }
    for (int p = 0; p < np; p++) { double r = 0.0; for (int l = 0; l < nl; l++) r += ex0[p * nl + l] - ex[p * nl + l]; CHECK(cut[p] == doctest::Approx(r).epsilon(1e-12)); ct += cut[p]; }
    CHECK(ct == doctest::Approx(rem).epsilon(1e-12));
  }
}
TEST_CASE("NX2 debitUptake: labile first, then structural pro rata; pools debited by exactly cut") {
  double labn = 0.5, lnup = 0.1, strn[3] = {1.0, 2.0, 1.0}, snup[3] = {0.2, 0.1, 0.1};
  const double n0 = labn + strn[0] + strn[1] + strn[2];
  double f = nushare::debitUptake(0.3, labn, lnup, strn, snup, 3);
  CHECK(f == doctest::Approx(0.3)); CHECK(lnup == 0.0);
  CHECK(snup[0] == doctest::Approx(0.1)); CHECK(snup[1] == doctest::Approx(0.05)); CHECK(snup[2] == doctest::Approx(0.05));
  CHECK(labn == doctest::Approx(0.4));
  CHECK(labn + strn[0] + strn[1] + strn[2] == doctest::Approx(n0 - 0.3));
  CHECK(strn[1] / strn[0] == doctest::Approx(2.0));
}
TEST_CASE("NX2 debitUptake: depleted labile N -> structural N pays, labn stays >= 0") {
  double labn = 0.01, lnup = 0.2, strn[2] = {1.0, 3.0}, snup[2] = {0.0, 0.0};
  double f = nushare::debitUptake(0.15, labn, lnup, strn, snup, 2);
  CHECK(f == doctest::Approx(0.15)); CHECK(lnup == doctest::Approx(0.05));
  CHECK(labn == 0.0); CHECK(strn[0] + strn[1] == doctest::Approx(4.0 - 0.14)); CHECK(strn[1] / strn[0] == doctest::Approx(3.0));
}
TEST_CASE("NX2 debitUptake: zero cut is a no-op; random conservation") {
  double labn = 0.3, lnup = 0.1, strn[2] = {1.0, 1.0}, snup[2] = {0.1, 0.1};
  CHECK(nushare::debitUptake(0.0, labn, lnup, strn, snup, 2) == 0.0);
  CHECK(labn == 0.3); CHECK(lnup == 0.1); CHECK(snup[0] == 0.1);
  std::mt19937 rng(5); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 2000; k++) {
    double L = U(rng) - 0.1, l = U(rng) * 0.3, s[3], u[3];
    for (int i = 0; i < 3; i++) { s[i] = U(rng); u[i] = U(rng) * 0.2; }
    const double tot = l + u[0] + u[1] + u[2], c = tot * U(rng);
    const double n0 = L + s[0] + s[1] + s[2], f0 = tot;
    const double f = nushare::debitUptake(c, L, l, s, u, 3);
    CHECK(f == doctest::Approx(c).epsilon(1e-12));
    CHECK(L + s[0] + s[1] + s[2] == doctest::Approx(n0 - c).epsilon(1e-12));
    CHECK(l + u[0] + u[1] + u[2] == doctest::Approx(f0 - c).epsilon(1e-12));
    for (int i = 0; i < 3; i++) CHECK(s[i] >= 0.0);
  }
}

// ---------------- NEXTRACT2 fix (section 37): N-conserving labile-N floor ----------------
TEST_CASE("NX2fix labnFloorConserving: no-op for labn >= 0") {
  float l = 0.0f, s = 1.5f; nushare::labnFloorConserving(l, s); CHECK(l == 0.0f); CHECK(s == 1.5f);
  l = 0.2f; nushare::labnFloorConserving(l, s); CHECK(l == 0.2f); CHECK(s == 1.5f);
}
TEST_CASE("NX2fix labnFloorConserving: same float arithmetic as the legacy floor, and N conserved") {
  float l = -0.0123f, s = 2.0f;
  float yl = l, ys = s; if (yl < 0) { ys += yl - 0.001; yl = 0.001; }   // legacy statement on the y array
  nushare::labnFloorConserving(l, s);
  CHECK(l == yl); CHECK(s == ys);
  CHECK((double)l + (double)s == doctest::Approx(-0.0123 + 2.0).epsilon(1e-6));
}
TEST_CASE("NX2fix legacy order (copy strn, then floor) creates 0.001 - labn; the fixed order does not") {
  std::mt19937 rng(3); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 1000; k++) {
    const float l0 = (float)(-0.05 * U(rng)), s0 = (float)(0.1 + U(rng));
    // legacy: bd strn copied first, then the floor changes only y
    float yl = l0, ys = s0; const float bd_strn = ys; if (yl < 0) { ys += yl - 0.001; yl = 0.001; }
    const double legacy_gain = ((double)yl + bd_strn) - ((double)l0 + s0);
    CHECK(legacy_gain == doctest::Approx(0.001 - (double)l0).epsilon(1e-4));
    // fixed: floor first, then copy
    float fl = l0, fs = s0; nushare::labnFloorConserving(fl, fs);
    CHECK(((double)fl + fs) - ((double)l0 + s0) == doctest::Approx(0.0).epsilon(1e-6).scale(1.0));
  }
}

// ---------------- NSTARVE (section 40): n_uptake_shared_cap 3, bounded debit + N debt ----------------
static double ns_sum(const double *a, int n) { double s = 0; for (int i = 0; i < n; i++) s += a[i]; return s; }
TEST_CASE("NSTARVE strnMinPart: c / (3 c2n), zero without C or C:N") {
  CHECK(nushare::strnMinPart(30.0, 25.0) == doctest::Approx(0.4));
  CHECK(nushare::strnMinPart(0.0, 25.0) == 0.0);
  CHECK(nushare::strnMinPart(5.0, 0.0) == 0.0);
}
TEST_CASE("NSTARVE debitBounded: cut within the labile excess -> labile only, no debt") {
  double L = 0.5, l = 0.3, s[3] = {1, 1, 1}, u[3] = {0.1, 0.1, 0.1}, m[3] = {0.2, 0.2, 0.2}, t = -1;
  const double r = nushare::debitBounded(0.2, L, l, s, u, m, 3, 0.001, t);
  CHECK(r == 0.0); CHECK(t == doctest::Approx(0.2)); CHECK(L == doctest::Approx(0.3)); CHECK(s[0] == 1.0); CHECK(l == doctest::Approx(0.1));
}
TEST_CASE("NSTARVE debitBounded: cut larger than the whole stock -> pools at the floors, rest is debt") {
  double L = 0.05, l = 0.04, s[3] = {0.3, 0.0, 0.1}, u[3] = {0.02, 0.0, 0.01}, m[3] = {0.1, 0.0, 0.05}, t = 0;
  const double n0 = L + ns_sum(s, 3), cut = 0.6;
  const double r = nushare::debitBounded(cut, L, l, s, u, m, 3, 0.001, t);
  CHECK(L == doctest::Approx(0.001)); CHECK(s[0] == 0.1); CHECK(s[1] == 0.0); CHECK(s[2] == 0.05);
  CHECK(t == doctest::Approx(n0 - (0.001 + 0.15)));
  CHECK(r == doctest::Approx(cut - t)); CHECK(r > 0.0);
  CHECK(l + ns_sum(u, 3) == doctest::Approx(0.0).scale(1.0));   // fluxes reduced by min(cut, uptake)
}
TEST_CASE("NSTARVE debitBounded: conservation and floors, random (5000 cases incl. cut > stock)") {
  std::mt19937 rng(11); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 5000; k++) {
    double L = U(rng) * 0.2, l = U(rng) * 0.3, s[3], u[3], m[3], t = 0;
    for (int i = 0; i < 3; i++) { s[i] = U(rng); m[i] = s[i] * U(rng) * (U(rng) < 0.2 ? 1.5 : 0.8); u[i] = U(rng) * 0.2; }
    double m0[3] = {m[0], m[1], m[2]}, s0[3] = {s[0], s[1], s[2]};
    const double n0 = L + ns_sum(s, 3), f0 = l + ns_sum(u, 3), L0 = L, cut = 1.5 * U(rng);
    const double r = nushare::debitBounded(cut, L, l, s, u, m, 3, 0.001, t);
    CHECK(r >= 0.0);
    CHECK(t + r == doctest::Approx(cut).epsilon(1e-12));
    CHECK(L + ns_sum(s, 3) == doctest::Approx(n0 - t).epsilon(1e-12).scale(1.0));   // pools lose exactly t; debt takes r
    CHECK(L >= std::min(L0, 0.001) - 1e-15);
    for (int i = 0; i < 3; i++) { CHECK(s[i] >= std::min(s0[i], m0[i]) - 1e-12); CHECK(s[i] <= s0[i] + 1e-15); }
    CHECK(l + ns_sum(u, 3) == doctest::Approx(std::max(0.0, f0 - cut)).epsilon(1e-12).scale(1.0));
  }
}
TEST_CASE("NSTARVE debitBounded == debitUptake when eps = 0, smin = 0 and the cut fits in the stock") {
  std::mt19937 rng(12); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 2000; k++) {
    double L = U(rng) * 0.3, l = U(rng) * 0.3, s[3], u[3], z[3] = {0, 0, 0}, t = 0;
    for (int i = 0; i < 3; i++) { s[i] = U(rng); u[i] = U(rng) * 0.2; }
    double L2 = L, l2 = l, s2[3] = {s[0], s[1], s[2]}, u2[3] = {u[0], u[1], u[2]};
    const double cut = (L + ns_sum(s, 3)) * U(rng) * 0.999;
    const double r = nushare::debitBounded(cut, L, l, s, u, z, 3, 0.0, t);
    nushare::debitUptake(cut, L2, l2, s2, u2, 3);
    CHECK(r <= 1e-14);   // only round-off (debitUptake would put it into labile N, possibly -1e-16)
    CHECK(L == doctest::Approx(L2).epsilon(1e-12).scale(1.0)); CHECK(l == doctest::Approx(l2).epsilon(1e-12));
    for (int i = 0; i < 3; i++) { CHECK(s[i] == doctest::Approx(s2[i]).epsilon(1e-12)); CHECK(u[i] == doctest::Approx(u2[i]).epsilon(1e-12)); }
  }
}
TEST_CASE("NSTARVE repayDebt: labile above eps first, then structural above the floor; conservation; never below floors") {
  double d = 0.3, L = 0.201, s[3] = {0.5, 0.0, 0.2}, m[3] = {0.4, 0.0, 0.1};
  double p = nushare::repayDebt(d, L, s, m, 3, 0.001);
  CHECK(L == doctest::Approx(0.001)); CHECK(p == doctest::Approx(0.3)); CHECK(d == doctest::Approx(0.0).scale(1.0));
  CHECK(s[0] + s[2] == doctest::Approx(0.6));   // 0.1 from structural, pro rata of the excess (0.1, 0.1)
  CHECK(s[0] == doctest::Approx(0.45)); CHECK(s[2] == doctest::Approx(0.15));
  d = 5.0; L = 0.01; double q = nushare::repayDebt(d, L, s, m, 3, 0.001);
  CHECK(L == doctest::Approx(0.001)); CHECK(s[0] == 0.4); CHECK(s[2] == 0.1); CHECK(q + d == doctest::Approx(5.0));
  std::mt19937 rng(13); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int k = 0; k < 3000; k++) {
    double dd = U(rng), LL = U(rng) * 0.2, ss[3], mm[3];
    for (int i = 0; i < 3; i++) { ss[i] = U(rng); mm[i] = ss[i] * U(rng); }
    const double n0 = LL + ns_sum(ss, 3) - dd, d0 = dd;
    const double pp = nushare::repayDebt(dd, LL, ss, mm, 3, 0.001);
    CHECK(LL + ns_sum(ss, 3) - dd == doctest::Approx(n0).epsilon(1e-12).scale(1.0));   // net vegetation N unchanged
    CHECK(pp >= 0.0); CHECK(dd >= 0.0); CHECK(dd <= d0);
    for (int i = 0; i < 3; i++) CHECK(ss[i] >= mm[i] - 1e-12);
  }
  double z = 0.0, LL = 0.5, ss[3] = {1, 1, 1}, mm[3] = {0, 0, 0};
  CHECK(nushare::repayDebt(z, LL, ss, mm, 3, 0.001) == 0.0); CHECK(LL == 0.5);   // no debt: no-op
}
TEST_CASE("NSTARVE floors: negative labile / structural N go to the floor and the added N is booked as debt (exact)") {
  float l = -0.0123f; double d = 0.0;
  nushare::labnFloorDebt(l, d); CHECK(l == (float)0.001); CHECK((double)l - d == doctest::Approx(-0.0123).epsilon(1e-7));
  CHECK((double)l - d == (double)(-0.0123f));   // exact in double
  float s = -0.004f; double d2 = 0.1; nushare::strnFloorDebt(s, d2); CHECK(s == 0.0f); CHECK(d2 == 0.1 + 0.004f);
  float l2 = 0.2f; double d3 = 0.0; nushare::labnFloorDebt(l2, d3); CHECK(l2 == 0.2f); CHECK(d3 == 0.0);
}
TEST_CASE("NSTARVE debtGrowthFlag: flagged after 10 consecutive growth years, reset on a non-growth year, flagged once") {
  double last = 0.0; int g = 0, f = 0, nflag = 0;
  for (int y = 1; y <= 9; y++) { if (nushare::debtGrowthFlag(0.01 * y, last, g, f, 10)) nflag++; }
  CHECK(g == 9); CHECK(f == 0);
  nushare::debtGrowthFlag(0.05, last, g, f, 10); CHECK(g == 0);   // debt fell
  for (int y = 1; y <= 10; y++) { if (nushare::debtGrowthFlag(0.05 + 0.01 * y, last, g, f, 10)) nflag++; }
  CHECK(f == 1); CHECK(nflag == 1);
  for (int y = 1; y <= 5; y++) { if (nushare::debtGrowthFlag(1.0 + y, last, g, f, 10)) nflag++; }
  CHECK(nflag == 1); CHECK(f == 1);
}
TEST_CASE("NSTARVE mode 3 accepted, default still 0") {
  CHECK(Vegetation_Bgc::n_uptake_shared_cap == 0);
  CHECK(RestartData::nstarve_sidecar == 0);
}
TEST_CASE("NSTARVE debitBounded is bit-identical to debitUptake when no floor binds (eps 0.001, smin > 0)") {
  std::mt19937 rng(14); std::uniform_real_distribution<double> U(0.0, 1.0); int n = 0;
  for (int k = 0; k < 3000; k++) {
    double L = 0.05 + U(rng) * 0.3, l = U(rng) * 0.05, s[3], u[3], m[3], t = 0;
    for (int i = 0; i < 3; i++) { s[i] = 0.5 + U(rng); u[i] = U(rng) * 0.05; m[i] = 0.05 * s[i]; }
    double L2 = L, l2 = l, s2[3] = {s[0], s[1], s[2]}, u2[3] = {u[0], u[1], u[2]};
    const double cut = 0.2 * U(rng);
    const double r = nushare::debitBounded(cut, L, l, s, u, m, 3, 0.001, t);
    nushare::debitUptake(cut, L2, l2, s2, u2, 3);
    if (r == 0.0) { n++; CHECK(L == L2); CHECK(l == l2); for (int i = 0; i < 3; i++) { CHECK(s[i] == s2[i]); CHECK(u[i] == u2[i]); } }
  }
  CHECK(n == 3000);
}

// ---------------------------------------------------------------------------------------------------------------
// NORG (section 42): n_org_uptake helpers (include/NOrgUptake.h). Default off; LON, temperature factor, layer shares,
// per-layer bound, MM factor, proportional split, bounded draw (back-fill / repayment), N conservation with the
// NSTARVE bounded debit, CMT-block parser.
#include "../../include/NOrgUptake.h"
#include <cstdio>

TEST_CASE("NORG default is off") {
  CHECK(Vegetation_Bgc::n_org_uptake == 0);
  CHECK(Soil_Bgc::n_org_uptake == 0);
}

TEST_CASE("NORG lonLayer: ORGN x (RAWC+SOMA)/SOC, zero cases") {
  CHECK(norg::lonLayer(100.0, 10.0, 10.0, 40.0, 40.0) == doctest::Approx(20.0));
  CHECK(norg::lonLayer(0.0, 10.0, 10.0, 40.0, 40.0) == 0.0);
  CHECK(norg::lonLayer(-5.0, 10.0, 10.0, 40.0, 40.0) == 0.0);
  CHECK(norg::lonLayer(100.0, 0.0, 0.0, 0.0, 0.0) == 0.0);
  CHECK(norg::lonLayer(100.0, 10.0, 0.0, -1.0, 0.0) == doctest::Approx(100.0));   // negative pools ignored, w <= 1
  CHECK(norg::lonLayer(100.0, 0.0, 0.0, 50.0, 50.0) == 0.0);
}

TEST_CASE("NORG tempFactor: frozen 0, Q10 at 10 C reference") {
  CHECK(norg::tempFactor(0.0, 2.0) == 0.0);
  CHECK(norg::tempFactor(-3.0, 2.0) == 0.0);
  CHECK(norg::tempFactor(10.0, 2.0) == doctest::Approx(1.0));
  CHECK(norg::tempFactor(20.0, 2.0) == doctest::Approx(2.0));
  CHECK(norg::tempFactor(0.5, 2.0) == doctest::Approx(std::pow(2.0, -0.95)));
}

TEST_CASE("NORG layerShares + pftCap: shares sum to 1 in thawed shared layers; caps sum to the bound") {
  std::mt19937 g(4242); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int it = 0; it < 2000; it++) {
    const int np = 10, nl = 1 + (int)(U(g) * 20);
    double a[np], fr[np * 64], ts[64], s[np * 64], b[64]; bool act[np];
    for (int p = 0; p < np; p++) { a[p] = (U(g) < 0.3) ? 0.0 : U(g); act[p] = U(g) < 0.8; }
    for (int l = 0; l < nl; l++) { ts[l] = U(g) * 20.0 - 5.0; b[l] = (U(g) < 0.1) ? 0.0 : U(g) * 3.0; }
    for (int p = 0; p < np; p++) for (int l = 0; l < nl; l++) { fr[p * nl + l] = (U(g) < 0.3) ? 0.0 : U(g); }
    norg::layerShares(np, nl, a, act, fr, ts, s);
    double capsum = 0.0, bsum = 0.0;
    for (int l = 0; l < nl; l++) {
      double ss = 0.0; bool any = false;
      for (int p = 0; p < np; p++) {
        CHECK(s[p * nl + l] >= 0.0);
        if (!act[p] || !(a[p] > 0.0) || !(fr[p * nl + l] > 0.0) || !(ts[l] > 0.0)) { CHECK(s[p * nl + l] == 0.0); }
        else { any = true; }
        ss += s[p * nl + l];
      }
      if (any) { CHECK(ss == doctest::Approx(1.0).epsilon(1e-12)); bsum += b[l]; } else { CHECK(ss == 0.0); }
    }
    for (int p = 0; p < np; p++) {
      double frac[64]; const double c = norg::pftCap(nl, p, s, b, frac);
      CHECK(c >= 0.0); capsum += c;
      double fs = 0.0; for (int l = 0; l < nl; l++) { CHECK(frac[l] >= 0.0); fs += frac[l]; }
      if (c > 0.0) { CHECK(fs == doctest::Approx(1.0).epsilon(1e-12)); } else { CHECK(fs == 0.0); }
    }
    CHECK(capsum == doctest::Approx(bsum).epsilon(1e-12));   // sum over PFTs of the caps = the per-layer bound
  }
}

TEST_CASE("NORG mmFactor: 0 cases, bounded by 1, increasing in LON") {
  CHECK(norg::mmFactor(1.0, 0.0, 10.0, 0.1) == 0.0);
  CHECK(norg::mmFactor(1.0, 1.0, 0.0, 0.1) == 0.0);
  CHECK(norg::mmFactor(0.0, 1.0, 10.0, 0.1) == 0.0);
  double last = 0.0;
  for (int i = 1; i < 100; i++) { const double f = norg::mmFactor(0.8, 0.5 * i, 30.0, 0.05); CHECK(f > last); CHECK(f < 1.0); last = f; }
}

TEST_CASE("NORG splitUptake: proportional, conserving, organic 0 when no organic potential") {
  double um, uo;
  norg::splitUptake(1.0, 3.0, 1.0, um, uo); CHECK(uo == doctest::Approx(0.25)); CHECK(um + uo == doctest::Approx(1.0).epsilon(1e-15));
  norg::splitUptake(1.0, 3.0, 0.0, um, uo); CHECK(uo == 0.0); CHECK(um == 1.0);
  norg::splitUptake(0.7, 0.0, 2.0, um, uo); CHECK(uo == doctest::Approx(0.7)); CHECK(um == doctest::Approx(0.0).epsilon(1e-15));
  norg::splitUptake(0.0, 1.0, 1.0, um, uo); CHECK(uo == 0.0); CHECK(um == 0.0);
}

TEST_CASE("NORG draw: bounded by want and by rem x share, conserving, rem stays >= 0") {
  std::mt19937 g(77); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int it = 0; it < 5000; it++) {
    const int np = 4, nl = 1 + (int)(U(g) * 10); double s[np * 64], rem[64], ex[64];
    for (int l = 0; l < nl; l++) {
      double t = 0.0; for (int p = 0; p < np; p++) { s[p * nl + l] = U(g); t += s[p * nl + l]; }
      for (int p = 0; p < np; p++) { s[p * nl + l] /= t; }
      rem[l] = (U(g) < 0.2) ? 0.0 : U(g); ex[l] = 0.0;
    }
    double r0 = 0.0; for (int l = 0; l < nl; l++) { r0 += rem[l]; }
    double tot = 0.0;
    for (int p = 0; p < np; p++) {
      double h = 0.0; for (int l = 0; l < nl; l++) { h += rem[l] * s[p * nl + l]; }
      const double want = U(g) * 2.0;
      const double got = norg::draw(nl, p, s, rem, want, ex);
      CHECK(got >= 0.0); CHECK(got <= want * (1 + 1e-12)); CHECK(got <= h * (1 + 1e-12)); tot += got;
      for (int l = 0; l < nl; l++) { CHECK(rem[l] >= -1e-15); }
    }
    double r1 = 0.0, e = 0.0; for (int l = 0; l < nl; l++) { r1 += rem[l]; e += ex[l]; }
    CHECK(e == doctest::Approx(tot).epsilon(1e-12));
    CHECK(r1 + e == doctest::Approx(r0).epsilon(1e-12));   // drawn N leaves the budget exactly
  }
  double s1[1] = {1.0}, rm[1] = {0.5}, x[1] = {0.0};
  CHECK(norg::draw(1, 0, s1, rm, 0.0, x) == 0.0); CHECK(rm[0] == 0.5);
  CHECK(norg::draw(1, 0, s1, rm, 2.0, x) == doctest::Approx(0.5)); CHECK(rm[0] == doctest::Approx(0.0));
}

TEST_CASE("NORG back-fill + bounded debit + organic repayment conserve soil N + plant N - debt") {
  std::mt19937 g(9); std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int it = 0; it < 5000; it++) {
    double L = U(g) * 0.05, l = U(g) * 0.05, s[3], u[3], m[3]; const double L0 = L;
    for (int i = 0; i < 3; i++) { s[i] = U(g) * 0.3; u[i] = U(g) * 0.02; m[i] = s[i] * U(g) * 0.8; }
    double debt = (U(g) < 0.5) ? U(g) * 2.0 : 0.0, avln = 1.0, orgn = 50.0, rem[2] = {U(g) * 0.5, U(g) * 0.5};
    double sh[2] = {1.0, 1.0}, ex[2] = {0.0, 0.0};
    const double N0 = avln + orgn + L + s[0] + s[1] + s[2] - debt;
    const double c = U(g) * 0.4;                 // mineral cut: extraction reduced -> AVLN keeps c
    avln += c;
    const double t = norg::draw(2, 0, sh, rem, c * U(g) * 1.5, ex);   // back-fill (<= c by the caller's min)
    const double tb = (t < c) ? t : c;           // the model caps want at cut2
    orgn -= tb; double cut = c - tb;
    double taken;
    const double r = nushare::debitBounded(cut, L, l, s, u, m, 3, 0.001, taken);
    debt += r;
    double ex2[2] = {0.0, 0.0};
    const double rp = norg::draw(2, 0, sh, rem, debt, ex2);   // organic repayment
    CHECK(rp <= debt * (1 + 1e-12)); debt -= rp; orgn -= rp;
    const double N1 = avln + orgn + L + s[0] + s[1] + s[2] - debt;
    CHECK(N1 == doctest::Approx(N0).epsilon(1e-12));
    CHECK(L >= std::fmin(L0, 0.001) - 1e-15);
    for (int i = 0; i < 3; i++) { CHECK(s[i] >= m[i] - 1e-15); }
  }
}

TEST_CASE("NORG parseCMT: CMT06 block found, other CMT inactive, all-zero access inactive, bad input rejected") {
  const char *fn = "/tmp/norg_test_cmt_norg.txt";
  FILE *f = std::fopen(fn, "w");
  std::fputs("// NORG parameter file (test)\n// CMT01 // other\n0.5 0 0 0 0 0 0 0 0 0 // a_p\n5 // kn\n2 // q10\n0.1 // phi\n1 // repay\n"
             "// CMT06 // Wet sedge tundra\n//   Decid Sedges Grasses Forbs Lichens Feather Sphag PFT7 PFT8 PFT9\n"
             "0.8 1.0 1.0 0.3 0 0 0 0 0 0 // a_p\n10.0 // kn_mult\n2.0 // q10_org\n0.10 // phi_max\n1 // n_org_repay\n"
             "// CMT07 // zero access\n0 0 0 0 0 0 0 0 0 0 // a_p\n10 // kn\n2 // q10\n0.1 // phi\n0 // repay\n"
             "// CMT08 // bad phi\n0.5 0 0 0 0 0 0 0 0 0 // a_p\n10 // kn\n2 // q10\n0.9 // phi\n1 // repay\n", f);
  std::fclose(f);
  std::string err;
  norg::Params p6; CHECK(norg::parseCMT(fn, "CMT06", p6, err) == 0); CHECK(p6.have);
  CHECK(p6.a[0] == doctest::Approx(0.8)); CHECK(p6.a[1] == 1.0); CHECK(p6.a[2] == 1.0); CHECK(p6.a[3] == doctest::Approx(0.3));
  CHECK(p6.a[4] == 0.0); CHECK(p6.kn_mult == 10.0); CHECK(p6.q10 == 2.0); CHECK(p6.phi == doctest::Approx(0.1)); CHECK(p6.repay == 1);
  norg::Params p1; CHECK(norg::parseCMT(fn, "CMT01", p1, err) == 0); CHECK(p1.have); CHECK(p1.kn_mult == 5.0);
  norg::Params p51; CHECK(norg::parseCMT(fn, "CMT51", p51, err) == 1); CHECK(!p51.have);
  norg::Params p7; CHECK(norg::parseCMT(fn, "CMT07", p7, err) == 0); CHECK(!p7.have);
  norg::Params p8; CHECK(norg::parseCMT(fn, "CMT08", p8, err) == -1);
  norg::Params px; CHECK(norg::parseCMT("/tmp/does_not_exist_norg.txt", "CMT06", px, err) == -1);
}
