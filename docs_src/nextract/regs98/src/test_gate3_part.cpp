
// ---- S98 (section 98): d2m_transfer_gate 3 on the legacy (deep_carbon 0) path, same GateSoil column ----
TEST_SUITE("gate3_s98") {
TEST_CASE("gate 3 partial (f = 0.85): the full legacy amount goes into the thawed receivers by thickness, C and N conserved vs gate 2") {
  GateSoil off(2); off.step();
  GateSoil g(3); g.ald(0.32, 0.0).step();
  CHECK(g.sb.d2m_f == doctest::Approx(0.85));
  CHECK(g.sb.d2m_moved_c == doctest::Approx(g.legacy_mobile()).epsilon(1e-13));
  CHECK(g.c(3) - off.c(3) == doctest::Approx(g.sb.d2m_moved_c * 0.1 / 0.17).epsilon(1e-10));
  CHECK(g.c(4) - off.c(4) == doctest::Approx(g.sb.d2m_moved_c * 0.07 / 0.17).epsilon(1e-10));
  CHECK(g.sb.del_sois.orgn[4] - off.sb.del_sois.orgn[4] == doctest::Approx(g.sb.d2m_moved_n * 0.07 / 0.17).epsilon(1e-10));
  CHECK(g.c(5) == off.c(5)); CHECK(g.sb.del_sois.orgn[5] == off.sb.del_sois.orgn[5]);   // frozen receiver: nothing
  CHECK(g.sumc() == doctest::Approx(off.sumc()).epsilon(1e-13));
  CHECK(g.sumn() == doctest::Approx(off.sumn()).epsilon(1e-13));
}
TEST_CASE("gate 3 closed (ALD 0, or gate above the mineral top) == gate 2 exactly, nothing moved") {
  for (double a : {0.0, 0.10}) {
    CAPTURE(a); GateSoil off(2); off.step(); GateSoil g(3); g.ald(a, 0.0).step();
    CHECK(g.sb.d2m_moved_c == 0.0);
    for (int i = 0; i < g.n; ++i) { CHECK(g.c(i) == off.c(i)); CHECK(g.sb.del_sois.orgn[i] == off.sb.del_sois.orgn[i]); }
  }
}
TEST_CASE("gate 3 fully open == gate 1 fully open, to round-off") {
  GateSoil a(1); a.ald(2.0, 0).step(); GateSoil b(3); b.ald(2.0, 0).step();
  for (int i = 0; i < a.n; ++i) { CHECK(b.c(i) == doctest::Approx(a.c(i)).epsilon(1e-13)); CHECK(b.sb.del_sois.orgn[i] == doctest::Approx(a.sb.del_sois.orgn[i]).epsilon(1e-13)); }
}
}
