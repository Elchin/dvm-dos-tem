// §87 item 2: default-on log-only warning for a restart that lacks the bnf_* memory variables (include/BnfRestartWarn.h,
// RestartData::read_px_bnf_vars). No behaviour change: the old-restart read path stays as in test_restart_carry.cpp. No published source (logging only).
#include "doctest.h"
#include "test_helpers.h"
#include "nc_fixtures.h"
#include "../../include/BnfRestartWarn.h"
#include <unistd.h>

TEST_SUITE("bnf_restart_warn") {

TEST_CASE("message is empty when all four BNF memory variables are present") {
  const bool all[4] = {true, true, true, true};
  CHECK(bnfwarn::restart_message("restart-eq.nc", all).empty());
}

TEST_CASE("message names exactly the missing variables, the file and the section 86 reason") {
  const char* names[4] = {"bnf_prev_npp", "bnf_prev_et", "bnf_prev_pft_npp", "bnf_have_prev"};
  for (int k = 0; k < 4; k++) {
    bool p[4] = {true, true, true, true}; p[k] = false;
    std::string m = bnfwarn::restart_message("/x/restart-eq.nc", p);
    CAPTURE(k); CHECK_FALSE(m.empty());
    CHECK(m.find("/x/restart-eq.nc") != std::string::npos);
    CHECK(m.find("variable(s): " + std::string(names[k]) + ".") != std::string::npos);
    CHECK(m.find("section 86") != std::string::npos);
    CHECK(m.find("bnf_scheme") != std::string::npos);
  }
  const bool none[4] = {false, false, false, false};
  std::string m = bnfwarn::restart_message("f.nc", none);
  CHECK(m.find("bnf_prev_npp, bnf_prev_et, bnf_prev_pft_npp, bnf_have_prev.") != std::string::npos);
}

TEST_CASE("one warning per file name") {
  CHECK(bnfwarn::first_time("a_restart.nc"));
  CHECK_FALSE(bnfwarn::first_time("a_restart.nc"));
  CHECK(bnfwarn::first_time("b_restart.nc"));
}

TEST_CASE("reading an old restart (no bnf vars) is unchanged: nothing read, members stay MISSING, nothing added to the file; a new file reads as before") {
  std::string fn = std::string("/tmp/ut_bnf_warn_old_") + std::to_string(getpid()) + ".nc";
  int nc, dy, dx, v; ut::ncchk(nc_create(fn.c_str(), NC_CLOBBER | NC_NETCDF4, &nc));
  ut::ncchk(nc_def_dim(nc, "Y", 2, &dy)); ut::ncchk(nc_def_dim(nc, "X", 3, &dx));
  int d2[2] = {dy, dx}; ut::ncchk(nc_def_var(nc, "dsr", NC_INT, 2, d2, &v)); ut::ncchk(nc_close(nc));
  RestartData r; r.reinitValue(); r.bnf_have_prev = 1; r.bnf_prev_npp[3] = 9.0;
  r.read_px_bnf_vars(fn, 1, 2);      // logs the warning (no logger configured in the test), must not throw or change behaviour
  CHECK_FALSE(r.has_bnf_state); CHECK(r.bnf_have_prev == MISSING_I); CHECK(r.bnf_prev_npp[3] == MISSING_D);
  r.read_px_bnf_vars(fn, 0, 0);      // second read of the same file: same result (the warning is not repeated)
  CHECK_FALSE(r.has_bnf_state);
  int nc2, vv; ut::ncchk(nc_open(fn.c_str(), NC_NOWRITE, &nc2)); CHECK(nc_inq_varid(nc2, "bnf_prev_npp", &vv) != NC_NOERR); nc_close(nc2);
  std::remove(fn.c_str());
  std::string fn2 = std::string("/tmp/ut_bnf_warn_new_") + std::to_string(getpid()) + ".nc";
  RestartData::create_empty_file(fn2, 2, 3, 0);
  RestartData r2; r2.reinitValue(); r2.read_px_bnf_vars(fn2, 1, 2);
  CHECK(r2.has_bnf_state);           // all four variables present: the normal path
  std::remove(fn2.c_str());
}

}
