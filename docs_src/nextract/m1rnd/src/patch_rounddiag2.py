#!/usr/bin/env python3
"""M1RND patch (section 75): add the default-off rounding accumulator to src/Integrator.cpp (only that file + the new header). usage: patch_rounddiag.py <tree>"""
import sys, pathlib
t = pathlib.Path(sys.argv[1]) / "src/Integrator.cpp"; s = t.read_text()
assert "rounddiag" not in s
a0 = '#include "../include/Integrator.h"'
assert s.count(a0) == 1
s = s.replace(a0, a0 + '''
#include "../include/RoundDiag.h"   // M1RND (section 75): default-off float32 rounding accumulator (TEM_ROUNDDIAG)
#include <algorithm>
namespace {
struct RoundDiagHolder {   // summary written at exit, only when TEM_ROUNDDIAG is set
  rounddiag::Acc acc;
  ~RoundDiagHolder() { if (rounddiag::on()) { rounddiag::flush(acc); } }
};
RoundDiagHolder g_rounddiag;
}''', 1)
a1 = "  c2ystate_soi(y);\n  if (nsb_diag) { nsb_yc2y = nsbSoilY(); }"
assert s.count(a1) == 1
s = s.replace(a1, '''  c2ystate_soi(y);
  const bool rd_on = rounddiag::on();   // M1RND: read-only, no model state is touched
  const int rd_nsl = std::min(numsl, (int)MAX_SOI_LAY);
  if (rd_on) {
    g_rounddiag.acc.add(rounddiag::START, rounddiag::ORGN, bd->m_sois.orgn, &y[I_L_ORGN], rd_nsl);
    g_rounddiag.acc.add(rounddiag::START, rounddiag::AVLN, bd->m_sois.avln, &y[I_L_AVLN], rd_nsl);
    g_rounddiag.acc.add(rounddiag::START, rounddiag::WDEBRISN, &bd->m_sois.wdebrisn, &y[I_WDEBRISN], 1);
  }
  if (nsb_diag) { nsb_yc2y = nsbSoilY(); }''', 1)
a2 = "  if (blackhol) {\n    applySoilSafetyNet();\n  }\n"
assert s.count(a2) == 1
s = s.replace(a2, a2 + '''  if (rd_on) {   // M1RND: END term, only for a month kept in double (n_safetynet_conserve 2) without a safety-net event
    const bool rd_ok = (n_safetynet_conserve == 2) && !blackhol && !safetynet_fired;
    if (rd_ok) {
      g_rounddiag.acc.add(rounddiag::END, rounddiag::ORGN, &ystate_d[I_L_ORGN], &y[I_L_ORGN], rd_nsl);
      g_rounddiag.acc.add(rounddiag::END, rounddiag::AVLN, &ystate_d[I_L_AVLN], &y[I_L_AVLN], rd_nsl);
      g_rounddiag.acc.add(rounddiag::END, rounddiag::WDEBRISN, &ystate_d[I_WDEBRISN], &y[I_WDEBRISN], 1);
    }
    g_rounddiag.acc.endMonth(!rd_ok);
  }
''', 1)
t.write_text(s); print("patched", t)
