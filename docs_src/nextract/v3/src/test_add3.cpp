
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
