// S105 standalone unit test for Restart105.h (rst5::parse, rst5::seedRtdpgdd)
#include "Restart105.h"
#include <iostream>
#include <sstream>
static int nf = 0, nc = 0;
#define CHECK(c) do { nc++; if (!(c)) { nf++; std::cerr << "FAIL line " << __LINE__ << ": " #c << std::endl; } } while (0)
static Json::Value J(const std::string& s) { Json::Value v; std::istringstream is(s); is >> v; return v; }
int main() {
  CHECK(rst5::parse(J("{}")) == "" && rst5::growingttime == 0);            // default off
  CHECK(rst5::parse(J("{\"restart_growingttime\":0}")) == "" && rst5::growingttime == 0);
  CHECK(rst5::parse(J("{\"restart_growingttime\":1}")) == "" && rst5::growingttime == 1);
  CHECK(rst5::parse(J("{\"restart_growingttime\":1.0}")) == "" && rst5::growingttime == 1);
  CHECK(rst5::parse(J("{\"restart_growingttime\":2}")) != "" && rst5::growingttime == 0);
  CHECK(rst5::parse(J("{\"restart_growingttime\":-1}")) != "");
  CHECK(rst5::parse(J("{\"restart_growingttime\":true}")) != "");
  CHECK(rst5::parse(J("{\"restart_growingttime\":\"1\"}")) != "");
  CHECK(rst5::parse(J("{\"restart_growingttime\":0.5}")) != "");
  CHECK(rst5::parse(J("{\"other\":1}")) == "" && rst5::growingttime == 0); // other keys ignored
  // seed: off -> upstream bit-identical, whatever the frozen count
  const double up = 279.0969441;
  CHECK(rst5::seedRtdpgdd(up, 0, 0) == up);
  CHECK(rst5::seedRtdpgdd(up, 5, 0) == up);
  CHECK(rst5::seedRtdpgdd(up, 200, 0) == up);
  // on: season over (>= 5 frozen days, the grow-end rule) -> 0; else upstream kept
  CHECK(rst5::seedRtdpgdd(up, 5, 1) == 0.0);
  CHECK(rst5::seedRtdpgdd(up, 90, 1) == 0.0);
  CHECK(rst5::seedRtdpgdd(up, 4, 1) == up);
  CHECK(rst5::seedRtdpgdd(up, 0, 1) == up);
  CHECK(rst5::seedRtdpgdd(0.0, 90, 1) == 0.0);
  std::cout << "test_rst_s105: " << (nc - nf) << "/" << nc << " pass" << std::endl;
  return nf ? 1 : 0;
}
