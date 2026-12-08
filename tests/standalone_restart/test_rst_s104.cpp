// S104 unit test (standalone): 12-entry prvltrfcnque round trip vs the upstream i<10 / clear-inside-loop restore.
#include "Restart104.h"
#include <cstdio>
#include <cstring>
#include <cmath>
static int fails = 0, checks = 0;
#define CHECK(c) do { checks++; if (!(c)) { fails++; std::printf("FAIL line %d: %s\n", __LINE__, #c); } } while (0)
static bool same(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
int main() {
  const double M = -9999.;
  double a[12]; for (int i = 0; i < 12; i++) a[i] = 10.0 + 0.1 * i;
  std::deque<double> q, b;
  CHECK(rst4::fillFrom12(q, a, M) == 12);
  CHECK(rst4::fillBuggy10(b, a, M) == 1);
  for (int i = 0; i < 12; i++) CHECK(same(q[i], a[i]));
  CHECK(same(b[0], a[9]));
  // trailing MISSING: 8 real values (as a short queue)
  double c[12]; for (int i = 0; i < 12; i++) c[i] = (i < 8) ? (20.0 + i) : M;
  CHECK(rst4::fillFrom12(q, c, M) == 8);
  CHECK(rst4::fillBuggy10(b, c, M) == 0);  // last of the first 10 is MISSING, clear leaves empty
  for (int i = 0; i < 8; i++) CHECK(same(q[i], c[i]));
  // hole in the middle plus entries 10 and 11 (the two the i<10 loop never sees)
  double d[12]; for (int i = 0; i < 12; i++) d[i] = 30.0 + i; d[4] = M;
  CHECK(rst4::fillFrom12(q, d, M) == 11);
  CHECK(q[3] == 33.0 && q[4] == 35.0 && q[10] == 41.0);
  CHECK(rst4::fillBuggy10(b, d, M) == 1 && same(b[0], d[9]));
  // parse: default 0, 1 accepted, bad rejected (and bgc_queue left 0 after a failed parse? parse resets then may fail before set)
  Json::Value ms; ms["restart_bgc_queue"] = 0; CHECK(rst4::parse(ms).empty() && rst4::bgc_queue == 0);
  ms["restart_bgc_queue"] = 1; CHECK(rst4::parse(ms).empty() && rst4::bgc_queue == 1);
  ms["restart_bgc_queue"] = 2; CHECK(!rst4::parse(ms).empty());
  ms["restart_bgc_queue"] = 0.5; CHECK(!rst4::parse(ms).empty());
  Json::Value empty; CHECK(rst4::parse(empty).empty() && rst4::bgc_queue == 0);
  std::printf("rst_s104: %d checks, %d failed\n", checks, fails);
  return fails ? 1 : 0;
}
