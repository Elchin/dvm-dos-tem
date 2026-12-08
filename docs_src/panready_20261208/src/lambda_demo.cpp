// Fireweed a3391c0 FireweedRAFireSpread.cpp:2119 (commit 45fbc5c): the "no fuel" early return uses a lambda taking int.
#include <algorithm>
#include <cstdio>
#include <vector>
int main() {
  std::vector<double> w_o_ij = {0.643583, 0, 0.502691, 0, 0.258758, 0};   // F1p year-15 fuel loadings (debug dump, identical pre/post merge)
  bool as_in_fireweed = std::all_of(w_o_ij.begin(), w_o_ij.end(), [](int i) { return i == 0.0; });
  bool with_double = std::all_of(w_o_ij.begin(), w_o_ij.end(), [](double i) { return i == 0.0; });
  std::printf("lambda(int): all zero = %d  (-> early return, R = I_R = heatSource = 0)\nlambda(double): all zero = %d\n", as_in_fireweed, with_double);
}
