#!/usr/bin/env python3
"""S109: patch b108 Soil_Bgc.cpp -> modes 1 (G guard) and 2 (R respire) of d2m_transfer_cn. usage: patchW109.py SRC"""
import sys, os
def sub(t, old, new, tag):
    if t.count(old) != 1: sys.exit(f"anchor {tag}: {t.count(old)}")
    return t.replace(old, new)
s = sys.argv[1]; t = open(os.path.join(s, "Soil_Bgc.cpp")).read()
t = sub(t, '#include "../include/Restart108.h"   // S108\n', '#include "../include/Restart108.h"   // S108\n#include "../include/Restart109.h"   // S109\n', "inc")
t = sub(t, "  d2mcn::parseOnce();   // S108\n", "  d2mcn::parseOnce();   // S108\n  d2mcn::parseOnce109();   // S109\n", "parse")
a = "        for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c; }\n"
n = ("        const double fr109 = (d2mcn::on == 1 && d2mcn::mode == 2) ? d2mcn::respFrac(totsomc, fmax(tmp_sois.orgn[il], 0.0), d2mcn::cn_tgt) : 0.0;   // S109 R\n"
     "        if (fr109 > 0.0) { double* rp[4] = {&del_soi2a.rhrawc[il], &del_soi2a.rhsoma[il], &del_soi2a.rhsompr[il], &del_soi2a.rhsomcr[il]};\n"
     "          for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c * (1.0 - fr109); *rp[k] += c * fr109; } }\n"
     "        else { for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c; } }\n")
t = sub(t, a, n, "resp")
a = "          if (d2mcn::on == 1) { const double ex = d2mcn::extraN(totmobile, dn, fmax(tmp_sois.orgn[il], 0.0), d2mcn::alpha, d2mcn::cn_tgt); del_orgn[il] -= ex; mn += ex; }   // S108\n"
n = ("          if (d2mcn::on == 1 && d2mcn::mode != 2) { double ex = d2mcn::extraN(totmobile, dn, fmax(tmp_sois.orgn[il], 0.0), d2mcn::alpha, d2mcn::cn_tgt);   // S108\n"
     "            if (d2mcn::mode == 1) { ex = d2mcn::guardCap(il, totsomc, totmobile, fmax(tmp_sois.orgn[il], 0.0), dn, ex); if (d2mcn::ref_dirty) d2mcn::saveRefs(\"output/restart-eq.nc.d2mcn.txt\"); }   // S109 G\n"
     "            del_orgn[il] -= ex; mn += ex; }\n")
t = sub(t, a, n, "guard")
open(os.path.join(s, "Soil_Bgc.cpp.new"), "w").write(t); print("patched W109")
