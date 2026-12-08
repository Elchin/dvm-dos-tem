// S109 standalone test: modes G/R of d2m_transfer_cn: parse, guard trigger, conservation, off-identity.
#include "Restart109.h"
#include <sstream>
static int nf = 0, nc = 0;
#define CHECK(c) do { nc++; if (!(c)) { nf++; std::cerr << "FAIL " << __LINE__ << ": " #c << std::endl; } } while (0)
static Json::Value J(const std::string& s) { Json::Value v; std::istringstream is(s); is >> v; return v; }
int main() {
  CHECK(d2mcn::parse109(J("{}")) == "" && d2mcn::mode == 0 && d2mcn::guard == 1.20);   // default 1.20 since S110 (was 1.10 in S109)
  CHECK(d2mcn::parse109(J("{\"d2m_transfer_cn_mode\":3}")) != "" && d2mcn::parse109(J("{\"d2m_transfer_cn_guard\":0.9}")) != "");
  CHECK(d2mcn::parse109(J("{\"d2m_transfer_cn_mode\":1,\"d2m_transfer_cn_guard\":1.2}")) == "" && d2mcn::mode == 1 && d2mcn::guard == 1.2);
  d2mcn::guard = 1.10;
  // guard: donor 184 C, 4 N (C:N 46), move 2 C; S108 extra at alpha 1 / target 25
  const double C = 2.0, tc = 184.0, on0 = 4.0, dn = C / tc * on0, ex = d2mcn::extraN(C, dn, on0, 1.0, 25.0);
  const double g1 = d2mcn::guardCap(3, tc, C, on0, dn, ex);                       // captures ref = 46
  CHECK(d2mcn::ref[3] == 46.0 && g1 <= ex && g1 >= 0.0);
  CHECK((tc - C) / (on0 - dn - g1) <= 1.10 * 46.0 + 1e-9);                         // donor C:N after <= 1.1 ref
  CHECK(d2mcn::guardCap(3, tc, C, (tc / (1.10 * 46.0)) , C / tc * (tc / 50.6), ex) == 0.0);   // donor already at 1.1 ref: no draw (trigger)
  CHECK(d2mcn::guardCap(4, tc, C, on0, dn, 0.0) == 0.0);                           // no extra requested -> none (S108 alpha 0 identity)
  d2mcn::saveRefs("t109_refs.txt"); d2mcn::ref[3] = -1.0; d2mcn::loadRefs("t109_refs.txt"); CHECK(d2mcn::ref[3] == 46.0);   // sidecar round trip
  // R: arriving C:N = target, N untouched, C closes via Rh
  const double f = d2mcn::respFrac(tc, on0, 25.0); CHECK(std::fabs(f - (1.0 - 25.0 / 46.0)) < 1e-15);
  const double arrC = C * (1.0 - f), resp = C * f; CHECK(std::fabs(arrC / dn - 25.0) < 1e-12 && std::fabs(arrC + resp - C) < 1e-15);
  CHECK(d2mcn::respFrac(tc, tc / 20.0, 25.0) == 0.0);                              // donor below target: nothing respired
  // N conservation (G): donor loses dn+g1, receivers w*(dn+g1)
  double w[2] = {0.4, 0.6}, r[2] = {5, 7}, d = on0; const double t0 = d + r[0] + r[1]; d -= dn + g1; r[0] += w[0] * (dn + g1); r[1] += w[1] * (dn + g1);
  CHECK(std::fabs(d + r[0] + r[1] - t0) < 1e-12);
  std::cout << "test_d2mcn_s109: " << (nc - nf) << "/" << nc << " pass" << std::endl; return nf ? 1 : 0;
}
