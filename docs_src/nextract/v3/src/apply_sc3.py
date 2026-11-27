#!/usr/bin/env python3
"""NEXTRACT2 fix (section 37): N-conserving labile-N floor in Integrator::y2cstate_veg, n_uptake_shared_cap 2 only.
Legacy copies strn[] into bd BEFORE the labn < 0 floor moves (labn - 0.001) out of y[I_STRN], so the floor adds
0.001 - labn of N that is never taken from structural N. usage: apply_sc3.py WORKTREE"""
import sys
from pathlib import Path
W = Path(sys.argv[1])
def sub(rel, old, new):
    p = W / rel; t = p.read_text(); assert t.count(old) == 1, (rel, old[:60]); p.write_text(t.replace(old, new))
sub("include/NUptakeShare.h", "}  // namespace nushare\n#endif",
"""// NEXTRACT2 fix (WORK_NOTES 37): legacy Integrator::y2cstate_veg copies structural N into the model state before
// its labile-N floor (labn < 0 -> labn = 0.001, strn[0] += labn - 0.001) runs on the integration array, so the floor
// creates 0.001 - labn of N. v2 drains labile N first (debitUptake), which makes the floor fire every few months
// (Toolik: +3..7e-3 g N/m2/yr). With n_uptake_shared_cap 2 the same floor (same float arithmetic) is applied BEFORE
// the copy, so the 0.001 - labn really comes out of strn[0]. Off and mode 1: legacy order (bit-identical).
inline void labnFloorConserving(float &labn, float &strn0) {
  if (labn < 0) {
    strn0 += labn - 0.001;
    labn = 0.001;
  }
}

}  // namespace nushare
#endif""")
sub("src/Integrator.cpp", """void Integrator::y2cstate_veg(float y[]) {
  for (int i=0; i<NUM_PFT_PART; i++) {""", """void Integrator::y2cstate_veg(float y[]) {
  if (Vegetation_Bgc::n_uptake_shared_cap == 2) {   // NEXTRACT2 fix: floor before the copy (N conserving), see NUptakeShare.h
    nushare::labnFloorConserving(y[I_LABN], y[I_STRN]);
  }
  for (int i=0; i<NUM_PFT_PART; i++) {""")
sub("src/Integrator.cpp", '#include "../include/Integrator.h"\n', '#include "../include/Integrator.h"\n#include "../include/NUptakeShare.h"   // NEXTRACT2 fix\n')
print("applied fix to", W)
