#!/usr/bin/env python3
"""S108: patch b100 Soil_Bgc.cpp (d2m_transfer_cn) and b85 test_d2mgate_v5q.cpp (gate 3 valid). usage: patchW108.py SRC TESTDIR"""
import sys, os
def sub(t, old, new, tag):
    if t.count(old) != 1: sys.exit(f"anchor {tag}: {t.count(old)}")
    return t.replace(old, new)
s, td = sys.argv[1], sys.argv[2]
t = open(os.path.join(s, "Soil_Bgc.cpp")).read()
a = '#include "../include/FnlossSplit.h"'
t = sub(t, a, '#include "../include/Restart108.h"   // S108\n' + a, "inc")
a = "  if (d2m_on && (d2m_transfer_gate == 1 || d2m_transfer_gate == 3)) {"
t = sub(t, a, "  d2mcn::parseOnce();   // S108\n" + a, "parse")
a = "          const double dn = totmobile / totsomc * fmax(tmp_sois.orgn[il], 0.0);\n          del_orgn[il] -= dn; mn += dn;\n"
t = sub(t, a, a + "          if (d2mcn::on == 1) { const double ex = d2mcn::extraN(totmobile, dn, fmax(tmp_sois.orgn[il], 0.0), d2mcn::alpha, d2mcn::cn_tgt); del_orgn[il] -= ex; mn += ex; }   // S108\n", "ex")
open(os.path.join(s, "Soil_Bgc.cpp.new"), "w").write(t)
u = open(os.path.join(td, "test_d2mgate_v5q.cpp")).read()
u = sub(u, 'TEST_CASE("d2m_transfer_gate validation: integers 0/1/2 only, anything else FATAL")', 'TEST_CASE("d2m_transfer_gate validation: integers 0/1/2/3 only, anything else FATAL")', "tc")
u = sub(u, "  CHECK(ut::exit_status_of([] { ModelData m(msg(3)); }) == EXIT_FAILURE);\n", "  CHECK(ModelData(msg(3)).d2m_transfer_gate == 3);   // S108: gate 3 valid since S98\n  CHECK(ut::exit_status_of([] { ModelData m(msg(4)); }) == EXIT_FAILURE);\n", "g3")
open(os.path.join(td, "test_d2mgate_v5q.cpp.new"), "w").write(u)
print("patched W108")
