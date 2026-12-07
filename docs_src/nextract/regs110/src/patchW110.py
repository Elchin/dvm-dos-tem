#!/usr/bin/env python3
"""S110: patch b109 Soil_Bgc.cpp (W109) -> organic re-init hook at restart load. usage: patchW110.py SRC"""
import sys, os
def sub(t, old, new, tag):
    if t.count(old) != 1: sys.exit(f"anchor {tag}: {t.count(old)}")
    return t.replace(old, new)
s = sys.argv[1]; t = open(os.path.join(s, "Soil_Bgc.cpp")).read()
t = sub(t, '#include "../include/Restart109.h"   // S109\n', '#include "../include/Restart109.h"   // S109\n#include "../include/Restart110.h"   // S110\n', "inc")
t = sub(t, "  bd->m_sois.wdebrisn = rdata.wdebrisn;\n  assignCarbonBd2LayerMonthly();\n",
        "  bd->m_sois.wdebrisn = rdata.wdebrisn;\n  orgri::atRestart(rdata.TYPEsoil, bd->m_sois.rawc, bd->m_sois.soma, bd->m_sois.sompr, bd->m_sois.somcr, bd->m_sois.orgn, MAX_SOI_LAY);   // S110\n  assignCarbonBd2LayerMonthly();\n", "hook")
open(os.path.join(s, "Soil_Bgc.cpp.new"), "w").write(t); print("patched W110")
