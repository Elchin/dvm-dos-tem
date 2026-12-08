// Section 116: the F4/F5 restart switches (restart_bgc_queue, restart_growingttime) are parsed by ModelData from
// model_settings (moved from the Cohort-side read of config.js). Keys, defaults (0) and validation (integer 0/1) unchanged.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/ModelData.h"
#include "../../include/Restart104.h"
#include "../../include/Restart105.h"

static Json::Value ms116(const char* k, const Json::Value& v) {
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; if (k) c["model_settings"][k] = v; return c;
}

TEST_CASE("S116 F4/F5 parsed in ModelData: absent = 0, 1 accepted, independent") {
  rst4::bgc_queue = 1; rst5::growingttime = 1;
  { ModelData m(ms116(nullptr, 0)); CHECK(rst4::bgc_queue == 0); CHECK(rst5::growingttime == 0); }
  { ModelData m(ms116("restart_bgc_queue", 1)); CHECK(rst4::bgc_queue == 1); CHECK(rst5::growingttime == 0); }
  { ModelData m(ms116("restart_growingttime", 1)); CHECK(rst4::bgc_queue == 0); CHECK(rst5::growingttime == 1); }
  { Json::Value c = ms116("restart_bgc_queue", 1); c["model_settings"]["restart_growingttime"] = 1; ModelData m(c);
    CHECK(rst4::bgc_queue == 1); CHECK(rst5::growingttime == 1); }
  { ModelData m(ms116("restart_bgc_queue", 0)); CHECK(rst4::bgc_queue == 0); }
  rst4::bgc_queue = 0; rst5::growingttime = 0;
}

TEST_CASE("S116 F4/F5 validation in ModelData: anything but integer 0/1 is FATAL") {
  for (const char* k : {"restart_bgc_queue", "restart_growingttime"}) {
    CHECK(ut::exit_status_of([k] { ModelData m(ms116(k, 2)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(ms116(k, -1)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(ms116(k, 0.5)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(ms116(k, true)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(ms116(k, "1")); }) == EXIT_FAILURE);
  }
  rst4::bgc_queue = 0; rst5::growingttime = 0;
}

#include "../../include/Restart107.h"
TEST_CASE("S116 S107 restart_debug_log parsed in ModelData: absent = 0, 1 accepted, bad values FATAL") {
  rst7::debug_log = 1;
  { ModelData m(ms116(nullptr, 0)); CHECK(rst7::debug_log == 0); }
  { ModelData m(ms116("restart_debug_log", 1)); CHECK(rst7::debug_log == 1); CHECK(rst4::bgc_queue == 0); CHECK(rst5::growingttime == 0); }
  CHECK(ut::exit_status_of([] { ModelData m(ms116("restart_debug_log", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms116("restart_debug_log", 0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms116("restart_debug_log", true)); }) == EXIT_FAILURE);
  rst7::debug_log = 0;
}
