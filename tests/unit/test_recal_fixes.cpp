// recal-fixes (2026-12-12): tran_fpc_legacy and the below-root N exit (n_belowroot_exit).
// Both default 0 (off) and bit-identical to d72bf3c4 when off; see include/ModelData.h and
// include/Soil_Bgc.h. System tests (bit-identity, closure): docs_src/RECAL_FIXES_2026-12-12.md.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
Json::Value ms(const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; }
}

TEST_CASE("recal-fixes defaults: ModelData() and ModelData(Json) without the keys are off") {
  ModelData md;
  CHECK(md.tran_fpc_legacy == 0);
  CHECK(md.n_belowroot_exit == 0);
  CHECK(md.n_belowroot_rate == doctest::Approx(0.1));
  CHECK(md.n_belowroot_rate_cmt.empty());
  Json::Value c; c["model_settings"]["n_leach_fix"] = 0; ModelData mj(c);
  CHECK(mj.tran_fpc_legacy == 0);
  CHECK(mj.n_belowroot_exit == 0);
  CHECK(mj.n_belowroot_rate == doctest::Approx(0.1));
  CHECK(mj.n_belowroot_rate_cmt.empty());
  Soil_Bgc sb; CHECK(sb.n_belowroot_exit == 0);
}

TEST_CASE("recal-fixes validation: integers 0/1, rate in [0,100], per-CMT map; anything else FATAL") {
  CHECK(ModelData(ms("tran_fpc_legacy", 1)).tran_fpc_legacy == 1);
  CHECK(ModelData(ms("n_belowroot_exit", 1)).n_belowroot_exit == 1);
  CHECK(ModelData(ms("n_belowroot_rate", 0.25)).n_belowroot_rate == doctest::Approx(0.25));
  CHECK(ModelData(ms("n_belowroot_rate", 0)).n_belowroot_rate == doctest::Approx(0.0));
  Json::Value m; m["65"] = 0.5; m["6"] = 0;
  ModelData mm(ms("n_belowroot_rate_cmt", m));
  CHECK(mm.n_belowroot_rate_cmt.size() == 2);
  CHECK(mm.n_belowroot_rate_cmt.at(65) == doctest::Approx(0.5));
  CHECK(mm.n_belowroot_rate_cmt.at(6) == doctest::Approx(0.0));
  CHECK(ut::exit_status_of([] { ModelData x(ms("tran_fpc_legacy", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("tran_fpc_legacy", 0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_exit", -1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_exit", "1")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_rate", -0.1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_rate", 1000)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_rate", "0.1")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value b; b["x"] = 0.1; ModelData x(ms("n_belowroot_rate_cmt", b)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value b; b["65"] = -1; ModelData x(ms("n_belowroot_rate_cmt", b)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData x(ms("n_belowroot_rate_cmt", 0.1)); }) == EXIT_FAILURE);
}

TEST_CASE("belowRootExitLayers: only the part below zcut, only the unfrozen part, never more than the pool") {
  const int n = 6;
  double z[MAX_SOI_LAY] = {0}, dz[MAX_SOI_LAY] = {0}, ff[MAX_SOI_LAY] = {0}, av[MAX_SOI_LAY] = {0}, dn[MAX_SOI_LAY];
  for (int i = 0; i < n; i++) { dz[i] = 0.2; z[i] = 0.2 * i; av[i] = 10.0; ff[i] = 0.0; }
  // zcut 0.5 m: layers 0,1 above (0), layer 2 (0.4-0.6) half below, layers 3-5 fully below
  const double f = 0.1;
  double t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 0.5, f, dn);
  CHECK(dn[0] == 0.0); CHECK(dn[1] == 0.0);
  CHECK(dn[2] == doctest::Approx(10.0 * 0.5 * f));
  for (int i = 3; i < n; i++) { CHECK(dn[i] == doctest::Approx(10.0 * f)); }
  CHECK(t == doctest::Approx(0.5 + 3.0));
  // frozen layers hold their N; partly frozen lose only the liquid share
  ff[3] = 1.0; ff[4] = 0.25;
  t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 0.5, f, dn);
  CHECK(dn[3] == 0.0); CHECK(dn[4] == doctest::Approx(10.0 * 0.75 * f));
  // negative / zero AVLN and zero-thickness layers lose nothing
  av[5] = -1.0; dz[2] = 0.0;
  t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 0.5, f, dn);
  CHECK(dn[5] == 0.0); CHECK(dn[2] == 0.0);
  double s = 0; for (int i = 0; i < n; i++) { s += dn[i]; } CHECK(t == doctest::Approx(s));
  // fraction clamped to [0,1]: never removes more than the pool
  av[5] = 10.0; dz[2] = 0.2; ff[3] = 0; ff[4] = 0;
  t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 0.0, 5.0, dn);
  for (int i = 0; i < n; i++) { CHECK(dn[i] <= av[i]); CHECK(dn[i] == doctest::Approx(av[i])); }
  t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 0.0, 0.0, dn);
  CHECK(t == 0.0);
  // zcut below the column: nothing
  t = Soil_Bgc::belowRootExitLayers(n, z, dz, ff, av, 10.0, f, dn);
  CHECK(t == 0.0);
}

TEST_CASE("belowRootExitLayers: monthly fraction 1-exp(-k/12) compounds to the annual first-order loss") {
  double z[MAX_SOI_LAY] = {0}, dz[MAX_SOI_LAY] = {0}, ff[MAX_SOI_LAY] = {0}, av[MAX_SOI_LAY] = {0}, dn[MAX_SOI_LAY];
  dz[0] = 1.0; av[0] = 100.0;
  const double k = 0.3, fm = 1.0 - std::exp(-k / 12.0);
  double lost = 0.0;
  for (int m = 0; m < 12; m++) {
    lost += Soil_Bgc::belowRootExitLayers(1, z, dz, ff, av, 0.0, fm, dn);
    av[0] -= dn[0];
  }
  CHECK(av[0] == doctest::Approx(100.0 * std::exp(-k)));
  CHECK(lost + av[0] == doctest::Approx(100.0));   // mass conserved: pool + exported = start
}
