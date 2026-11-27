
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
