// veg_rm_n_release (section 50, default 0 = legacy): structural N leaves a part with the C its maintenance respiration
// removes (npp < 0), at the tissue C:N, into labile N via nresorb. See Vegetation_Bgc.h. Tests the pure helper
// Vegetation_Bgc::rmNRelease, the deltastate arithmetic it feeds, and the ModelData switch.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>
#include <cstring>

namespace {
Json::Value msjv(const char *k, int v) { Json::Value c; c["model_settings"][k] = v; return c; }
// deltastate arithmetic (Vegetation_Bgc::deltastate, nfeed): dstrn_i = snup + nmobil - ltrfaln - nresorb; dlabn = lnup + sum(nresorb - nmobil)
void step(const double snup[], const double nmob[], const double lfn[], const double nres[], double lnup, double strn[], double &labn, int n) {
  for (int i = 0; i < n; ++i) { strn[i] += snup[i] + nmob[i] - lfn[i] - nres[i]; labn += nres[i] - nmob[i]; }
  labn += lnup;
}
}

TEST_SUITE("vrn") {

TEST_CASE("vrn: switch 0 (and any value != 1) is a no-op: nresorb bit-identical, returns 0") {
  const double npp[3] = {-2.0, 0.0, -1.0}, c[3] = {80.0, 0.0, 200.0}, s[3] = {6.0, 0.0, 3.0}, nin[3] = {0.1, 0.0, 0.0};
  double nr[3] = {0.0123, 0.0, 0.5}, ref[3]; std::memcpy(ref, nr, sizeof nr);
  CHECK(Vegetation_Bgc::rmNRelease(0, npp, c, s, nin, nr, 3) == 0.0);
  CHECK(std::memcmp(ref, nr, sizeof nr) == 0);
  CHECK(Vegetation_Bgc::rmNRelease(2, npp, c, s, nin, nr, 3) == 0.0);
  CHECK(std::memcmp(ref, nr, sizeof nr) == 0);
  CHECK(Vegetation_Bgc::veg_rm_n_release == 0);
}

TEST_CASE("vrn: negative growth releases |npp| x strn/c and keeps the tissue C:N (sedge leaf, B numbers)") {
  const double npp[1] = {-8.43}, c[1] = {84.3}, s[1] = {6.633}, nin[1] = {0.0};   // a 10 % winter month
  double nr[1] = {0.0};
  const double tot = Vegetation_Bgc::rmNRelease(1, npp, c, s, nin, nr, 1);
  CHECK(nr[0] == doctest::Approx(8.43 * 6.633 / 84.3).epsilon(1e-14));
  CHECK(tot == nr[0]);
  CHECK((c[0] + npp[0]) / (s[0] - nr[0]) == doctest::Approx(c[0] / s[0]).epsilon(1e-12));   // C:N unchanged
}

TEST_CASE("vrn: positive or zero growth is unaffected; only the negative part of a mixed PFT changes") {
  const double npp[3] = {1.5, 0.0, -0.6}, c[3] = {80.0, 4.0, 200.0}, s[3] = {2.0, 0.1, 3.0}, nin[3] = {0.02, 0.0, 0.01};
  double nr[3] = {0.001, 0.002, 0.003};
  Vegetation_Bgc::rmNRelease(1, npp, c, s, nin, nr, 3);
  CHECK(nr[0] == 0.001); CHECK(nr[1] == 0.002);
  CHECK(nr[2] == doctest::Approx(0.003 + 0.6 * 3.0 / 200.0).epsilon(1e-14));
}

TEST_CASE("vrn: N conserved (strn + labn identical with and without the release) over a 12-month cycle") {
  const int n = 3; double s0[n] = {6.633, 0.0, 3.368}, l0 = 0.0138, c[n] = {84.3, 0.0, 217.8};
  double sa[n], sb[n], la = l0, lb = l0; std::memcpy(sa, s0, sizeof s0); std::memcpy(sb, s0, sizeof s0);
  for (int m = 0; m < 12; ++m) {
    const double g = (m >= 5 && m <= 8) ? 1.0 : -1.0;
    const double npp[n] = {g * 3.0, 0.0, g * 1.0}, snup[n] = {g > 0 ? 0.05 : 0.0, 0.0, g > 0 ? 0.015 : 0.0},
                 nmob[n] = {0.0, 0.0, 0.0}, lfn[n] = {0.0093 * sa[0], 0.0, 0.0142 * sa[2]};
    double nra[n] = {0.0, 0.0, 0.0}, nrb[n] = {0.0, 0.0, 0.0}, nin[n];
    for (int i = 0; i < n; ++i) nin[i] = snup[i] + nmob[i] - lfn[i] - nra[i];
    Vegetation_Bgc::rmNRelease(0, npp, c, sa, nin, nra, n);
    Vegetation_Bgc::rmNRelease(1, npp, c, sb, nin, nrb, n);
    const double lfnb[n] = {0.0093 * sa[0], 0.0, 0.0142 * sa[2]};   // same litter N in both arms (isolates the release)
    step(snup, nmob, lfn, nra, 0.0, sa, la, n); step(snup, nmob, lfnb, nrb, 0.0, sb, lb, n);
    double ta = la, tb = lb; for (int i = 0; i < n; ++i) { ta += sa[i]; tb += sb[i]; }
    CHECK(tb == doctest::Approx(ta).epsilon(1e-13));
    for (int i = 0; i < n; ++i) CHECK(sb[i] >= 0.0);
    CHECK(lb >= la);
  }
}

TEST_CASE("vrn: never drives structural N negative (cap at strn + other net rate); no release from empty pools") {
  const double npp[4] = {-50.0, -1.0, -1.0, -1.0}, c[4] = {60.0, 10.0, 0.0, 10.0}, s[4] = {1.0, 0.5, 0.2, 0.0}, nin[4] = {-0.4, -0.6, 0.0, 0.0};
  double nr[4] = {0.0, 0.0, 0.0, 0.0};
  Vegetation_Bgc::rmNRelease(1, npp, c, s, nin, nr, 4);
  CHECK(nr[0] == doctest::Approx(0.6).epsilon(1e-14));   // uncapped 50/60 = 0.833 > 1.0 - 0.4
  CHECK(s[0] + nin[0] - nr[0] >= -1e-15);
  CHECK(nr[1] == 0.0);                                    // other fluxes already exceed the pool: nothing more
  CHECK(nr[2] == 0.0); CHECK(nr[3] == 0.0);               // c = 0 or strn = 0
  for (int i = 0; i < 4; ++i) CHECK(nr[i] >= 0.0);
}

TEST_CASE("vrn: ModelData accepts 0/1 (default 0), rejects 2 and -1") {
  ModelData md; CHECK(md.veg_rm_n_release == 0);
  for (int v = 0; v <= 1; ++v) { ModelData m(msjv("veg_rm_n_release", v)); CHECK(m.veg_rm_n_release == v); }
  CHECK(ut::exit_status_of([] { ModelData m(msjv("veg_rm_n_release", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(msjv("veg_rm_n_release", -1)); }) == EXIT_FAILURE);
}

} // TEST_SUITE vrn
