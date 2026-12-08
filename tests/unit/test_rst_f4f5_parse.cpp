// F4/F5 restart switches (restart_bgc_queue, restart_growingttime) parsed by ModelData from model_settings.
// Port of tests/unit/test_rst_parse_s116.cpp (feat/n-ri-candidate 4b6701aa) without the S107 debug-log case.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/ModelData.h"
#include "../../include/Restart104.h"
#include "../../include/Restart105.h"
namespace {
Json::Value msf(const char* k, const Json::Value& v) { Json::Value c; c["model_settings"]["cell_timelimit"] = 0; if (k) c["model_settings"][k] = v; return c; }
}
TEST_CASE("F4/F5 parsed in ModelData: absent = 0, 1 accepted, independent") {
  rst4::bgc_queue = 1; rst5::growingttime = 1;
  { ModelData m(msf(nullptr, 0)); CHECK(rst4::bgc_queue == 0); CHECK(rst5::growingttime == 0); }
  { ModelData m(msf("restart_bgc_queue", 1)); CHECK(rst4::bgc_queue == 1); CHECK(rst5::growingttime == 0); }
  { ModelData m(msf("restart_growingttime", 1)); CHECK(rst4::bgc_queue == 0); CHECK(rst5::growingttime == 1); }
  { Json::Value c = msf("restart_bgc_queue", 1); c["model_settings"]["restart_growingttime"] = 1; ModelData m(c);
    CHECK(rst4::bgc_queue == 1); CHECK(rst5::growingttime == 1); }
  rst4::bgc_queue = 0; rst5::growingttime = 0;
}
TEST_CASE("F4/F5 validation in ModelData: anything but integer 0/1 is FATAL") {
  for (const char* k : {"restart_bgc_queue", "restart_growingttime"}) {
    CHECK(ut::exit_status_of([k] { ModelData m(msf(k, 2)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(msf(k, -1)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(msf(k, 0.5)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(msf(k, true)); }) == EXIT_FAILURE);
    CHECK(ut::exit_status_of([k] { ModelData m(msf(k, "1")); }) == EXIT_FAILURE);
  }
  rst4::bgc_queue = 0; rst5::growingttime = 0;
}
