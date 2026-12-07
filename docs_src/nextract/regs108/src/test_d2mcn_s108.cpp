// S108 standalone test: d2mcn parse, extraN shape, column-N conservation of a donor->receivers transfer.
#include "Restart108.h"
#include <sstream>
static int nf = 0, nc = 0;
#define CHECK(c) do { nc++; if (!(c)) { nf++; std::cerr << "FAIL " << __LINE__ << ": " #c << std::endl; } } while (0)
static Json::Value J(const std::string& s) { Json::Value v; std::istringstream is(s); is >> v; return v; }
int main() {
  CHECK(d2mcn::parse(J("{}")) == "" && d2mcn::on == 0 && d2mcn::alpha == 0.0 && d2mcn::cn_tgt == 25.0);
  CHECK(d2mcn::parse(J("{\"d2m_transfer_cn\":1,\"d2m_transfer_cn_alpha\":0.5,\"d2m_transfer_cn_target\":20}")) == "" && d2mcn::on == 1 && d2mcn::alpha == 0.5 && d2mcn::cn_tgt == 20.0);
  CHECK(d2mcn::parse(J("{\"d2m_transfer_cn\":2}")) != "");
  CHECK(d2mcn::parse(J("{\"d2m_transfer_cn\":true}")) != "");
  CHECK(d2mcn::parse(J("{\"d2m_transfer_cn\":1,\"d2m_transfer_cn_alpha\":1.5}")) != "");
  CHECK(d2mcn::parse(J("{\"d2m_transfer_cn\":1,\"d2m_transfer_cn_target\":0}")) != "");
  const double C = 2.0, orgn = 4.0, csom = 184.0, dn = C / csom * orgn;      // donor C:N 46
  CHECK(d2mcn::extraN(C, dn, orgn, 0.0, 25.0) == 0.0);                         // alpha 0 -> exact legacy
  const double e1 = d2mcn::extraN(C, dn, orgn, 1.0, 25.0), eh = d2mcn::extraN(C, dn, orgn, 0.5, 25.0);
  CHECK(std::fabs((dn + e1) - C / 25.0) < 1e-15);                              // alpha 1: moved at the target C:N
  CHECK(std::fabs(eh - 0.5 * e1) < 1e-15);                                     // linear in alpha
  CHECK(d2mcn::extraN(C, C / 20.0, orgn, 1.0, 25.0) == 0.0);                   // donor already below target: none
  CHECK(d2mcn::extraN(C, dn, dn + 0.001, 1.0, 25.0) <= 0.0005 + 1e-18);        // supply cap: half of what donor keeps
  // conservation: donor loses dn+ex, receivers get w*(dn+ex), sum w = 1
  double w[3] = {0.2, 0.3, 0.5}, rec[3] = {10, 20, 30}, don = orgn; const double tot0 = don + rec[0] + rec[1] + rec[2];
  const double mn = dn + e1; don -= mn; for (int i = 0; i < 3; i++) rec[i] += w[i] * mn;
  CHECK(std::fabs(don + rec[0] + rec[1] + rec[2] - tot0) < 1e-12 && don > 0.0);
  std::cout << "test_d2mcn_s108: " << (nc - nf) << "/" << nc << " pass" << std::endl; return nf ? 1 : 0;
}
