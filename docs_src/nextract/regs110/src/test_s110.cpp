// S110 standalone test: organic re-init (parse, apply, accounting) + guard default 1.20 + R clamp.
#include "Restart109.h"
#include "Restart110.h"
#include <sstream>
static int nf = 0, nc = 0;
#define CHECK(c) do { nc++; if (!(c)) { nf++; std::cerr << "FAIL " << __LINE__ << ": " #c << std::endl; } } while (0)
static Json::Value J(const std::string& s) { Json::Value v; std::istringstream is(s); is >> v; return v; }
int main() {
  CHECK(orgri::parse(J("{}")) == "" && orgri::on == 0 && orgri::cn_tgt == 55.0);
  CHECK(orgri::parse(J("{\"org_reinit_cn\":2}")) != "" && orgri::parse(J("{\"org_reinit_cn_target\":5}")) != "" && orgri::parse(J("{\"org_reinit_cn\":true}")) != "");
  CHECK(orgri::parse(J("{\"org_reinit_cn\":1,\"org_reinit_cn_target\":40}")) == "" && orgri::on == 1 && orgri::cn_tgt == 40.0);
  int ty[6] = {0, 1, 2, 2, 3, 2}; double c[6] = {50, 1100, 3300, 6200, 9000, 0}, n[6] = {0, 12.6, 39.4, 61.9, 29, 0}, a[6];
  const double n0 = n[0] + n[1] + n[2] + n[3] + n[4] + n[5];
  const double s = orgri::apply(ty, c, n, 6, 55.0, a);
  CHECK(std::fabs(c[1] / n[1] - 55) < 1e-12 && std::fabs(c[2] / n[2] - 55) < 1e-12 && std::fabs(c[3] / n[3] - 55) < 1e-12);   // organic at target
  CHECK(n[0] == 0 && n[4] == 29 && n[5] == 0);                                                // moss, mineral, empty untouched
  CHECK(std::fabs((n[0] + n[1] + n[2] + n[3] + n[4] + n[5]) - n0 - s) < 1e-12);              // accounting: column N change == booked input
  CHECK(std::fabs(a[3] - (6200 / 55.0 - 61.9)) < 1e-12);                                      // L3 nearly doubles (61.9 -> 112.7)
  double n2[6] = {0, 30, 39.4, 61.9, 29, 0}; orgri::apply(ty, c, n2, 6, 55.0, a); CHECK(n2[1] == 30 && a[1] == 0);   // already below target: no N removed
  CHECK(d2mcn::parse109(J("{}")) == "" && d2mcn::guard == 1.20);                             // S110 default guard
  CHECK(d2mcn::respFrac(200, 10, 25) == 0.0 && d2mcn::respFrac(250, 10, 25) == 0.0 && d2mcn::respFrac(300, 10, 25) > 0.0);   // f clamped at CN_src <= tgt
  std::cout << "test_s110: " << (nc - nf) << "/" << nc << " pass" << std::endl; return nf ? 1 : 0;
}
