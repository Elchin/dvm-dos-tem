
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
