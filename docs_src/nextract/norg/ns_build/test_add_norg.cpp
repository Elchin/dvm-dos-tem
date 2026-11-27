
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
