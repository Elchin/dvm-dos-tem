// S107 standalone unit test for Restart107.h (rst7::parse / on), plus re-check of the rst4/rst5 parse defaults.
#include "Restart104.h"
#include "Restart105.h"
#include "Restart107.h"
#include <iostream>
#include <sstream>
static int nf = 0, nc = 0;
#define CHECK(c) do { nc++; if (!(c)) { nf++; std::cerr << "FAIL line " << __LINE__ << ": " #c << std::endl; } } while (0)
static Json::Value J(const std::string& s) { Json::Value v; std::istringstream is(s); is >> v; return v; }
int main() {
  CHECK(rst7::parse(J("{}")) == "" && rst7::debug_log == 0 && !rst7::on());     // default: silent
  CHECK(rst7::parse(J("{\"restart_debug_log\":0}")) == "" && !rst7::on());
  CHECK(rst7::parse(J("{\"restart_debug_log\":1}")) == "" && rst7::on());
  CHECK(rst7::parse(J("{\"restart_debug_log\":2}")) != "" && !rst7::on());
  CHECK(rst7::parse(J("{\"restart_debug_log\":true}")) != "");
  CHECK(rst7::parse(J("{\"restart_debug_log\":\"1\"}")) != "");
  CHECK(rst7::parse(J("{\"restart_debug_log\":0.5}")) != "");
  CHECK(rst7::parse(J("{\"restart_bgc_queue\":1,\"restart_growingttime\":1}")) == "" && !rst7::on());  // F4/F5 on do not turn logging on
  CHECK(rst4::parse(J("{\"restart_debug_log\":1}")) == "" && rst4::bgc_queue == 0);                  // debug key does not turn F4 on
  CHECK(rst5::parse(J("{\"restart_debug_log\":1}")) == "" && rst5::growingttime == 0);               // nor F5
  CHECK(rst5::seedRtdpgdd(270.96, 111, 0) == 270.96 && rst5::seedRtdpgdd(254.548, 111, 1) == 0.0);
  CHECK(rst5::seedRtdpgdd(254.548, 3, 1) == 254.548);   // documented limit: root zone not frozen >= 5 d -> upstream seed kept
  std::cout << "test_rst_s107: " << (nc - nf) << "/" << nc << " pass" << std::endl;
  return nf ? 1 : 0;
}
