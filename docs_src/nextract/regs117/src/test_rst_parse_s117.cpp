// Section 117: RI keys (S108 d2m_transfer_cn*, S109 d2m_transfer_cn_mode/_guard, S110 org_reinit_cn*) are parsed by ModelData from
// model_settings (moved from the lazy ./config.js reads); keys, defaults and validation unchanged. Sidecar paths follow IO.output_dir.
#include "doctest.h"
#include "test_helpers.h"
#include <cstdio>
#include "../../include/ModelData.h"
#include "../../include/Restart109.h"
#include "../../include/Restart110.h"

static Json::Value c117() { Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; return c; }

TEST_CASE("S117 RI keys parsed in ModelData: defaults when absent, values when set") {
  d2mcn::on = 1; d2mcn::cn_tgt = 1; d2mcn::mode = 2; orgri::on = 1; orgri::cn_tgt = 1;
  { ModelData m(c117()); CHECK(d2mcn::on == 0); CHECK(d2mcn::alpha == 0.0); CHECK(d2mcn::cn_tgt == 25.0); CHECK(d2mcn::mode == 0); CHECK(d2mcn::guard == 1.20);
    CHECK(orgri::on == 0); CHECK(orgri::cn_tgt == 55.0); }
  { Json::Value c = c117(); Json::Value& s = c["model_settings"]; s["d2m_transfer_cn"] = 1; s["d2m_transfer_cn_target"] = 25; s["d2m_transfer_cn_mode"] = 2;
    s["org_reinit_cn"] = 1; s["org_reinit_cn_target"] = 55; ModelData m(c);
    CHECK(d2mcn::on == 1); CHECK(d2mcn::cn_tgt == 25.0); CHECK(d2mcn::mode == 2); CHECK(orgri::on == 1); CHECK(orgri::cn_tgt == 55.0); }
  { Json::Value c = c117(); c["model_settings"]["d2m_transfer_cn_guard"] = 1.5; c["model_settings"]["d2m_transfer_cn_alpha"] = 0.3; ModelData m(c);
    CHECK(d2mcn::guard == 1.5); CHECK(d2mcn::alpha == 0.3); }
  d2mcn::on = 0; d2mcn::mode = 0; orgri::on = 0;
}

TEST_CASE("S117 RI keys: invalid values are FATAL in ModelData") {
  auto bad = [](const char* k, Json::Value v) { return ut::exit_status_of([k, v] { Json::Value c = c117(); c["model_settings"][k] = v; ModelData m(c); }); };
  CHECK(bad("d2m_transfer_cn", 2) == EXIT_FAILURE); CHECK(bad("d2m_transfer_cn", true) == EXIT_FAILURE);
  CHECK(bad("d2m_transfer_cn_alpha", 1.5) == EXIT_FAILURE); CHECK(bad("d2m_transfer_cn_target", 0) == EXIT_FAILURE);
  CHECK(bad("d2m_transfer_cn_mode", 3) == EXIT_FAILURE); CHECK(bad("d2m_transfer_cn_guard", 0.9) == EXIT_FAILURE);
  CHECK(bad("org_reinit_cn", 2) == EXIT_FAILURE); CHECK(bad("org_reinit_cn_target", 5) == EXIT_FAILURE); CHECK(bad("org_reinit_cn_target", "55") == EXIT_FAILURE);
  d2mcn::on = 0; d2mcn::mode = 0; orgri::on = 0;
}

TEST_CASE("S117 sidecars follow IO.output_dir (with or without trailing slash); restart_from from IO") {
  { Json::Value c = c117(); c["IO"]["output_dir"] = "/x/site/output"; c["IO"]["restart_from"] = "/x/site/restart_in/restart-eq.nc"; ModelData m(c);
    CHECK(d2mcn::sidecar() == "/x/site/output/restart-eq.nc.d2mcn.txt"); CHECK(orgri::sidecar() == "/x/site/output/restart-eq.nc.orgreinit.txt");
    CHECK(d2mcn::restart_from == "/x/site/restart_in/restart-eq.nc"); CHECK(orgri::restart_from == "/x/site/restart_in/restart-eq.nc"); }
  { Json::Value c = c117(); c["IO"]["output_dir"] = "/y/out/"; ModelData m(c); CHECK(orgri::sidecar() == "/y/out/restart-eq.nc.orgreinit.txt"); CHECK(d2mcn::restart_from == ""); }
}

TEST_CASE("S117 parseOnce no longer reads ./config.js: a config.js in the cwd does not switch RI on") {
  { ModelData m(c117()); }
  std::FILE* f = std::fopen("config.js", "r"); const bool had = (f != nullptr); if (f) std::fclose(f);
  if (!had) { f = std::fopen("config.js", "w"); REQUIRE(f); std::fputs("{\"model_settings\": {\"d2m_transfer_cn\": 1, \"d2m_transfer_cn_mode\": 2}, \"IO\": {}}\n", f); std::fclose(f); }
  d2mcn::parsed = false; d2mcn::parseOnce(); CHECK(d2mcn::on == 0); CHECK(d2mcn::mode == 0);
  if (!had) std::rename("config.js", "config.js.s117test");   // leave the scratch file renamed (no delete)
}
