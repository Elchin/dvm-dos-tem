#!/usr/bin/env python3
"""NORG step 2 (section 42): soil safety net (n_safetynet_conserve >= 1) also debits the remaining (1 - t0) of the
month's ORGANIC root N extraction (Soil_Bgc::rtnextract_org), which the vegetation already took. Without it the
soil reset after a give-up keeps that N in ORGN while the plants keep it too (N created; Hg Nres up to 0.16 g/m2).
Only changes results when n_org_uptake == 1 (rtnextract_org is zero otherwise). usage: fix_sn.py TREE"""
import sys
from pathlib import Path
t = Path(sys.argv[1])
def sub(p, a, b):
    s = p.read_text(); assert s.count(a) == 1, (p, a); p.write_text(s.replace(a, b))
sub(t / "include/Soil_Bgc.h", "  static int n_org_uptake;        // NORG (model_settings.n_org_uptake, default 0)\n",
    "  static int n_org_uptake;        // NORG (model_settings.n_org_uptake, default 0)\n"
    "  double norgExtract(const int il) const { return rtnextract_org[il]; }   // NORG: safety-net debit (Integrator)\n")
sub(t / "src/Integrator.cpp", "      w[il] = ssl->rtnextract[il];\n      need += frac * ssl->rtnextract[il];\n",
    "      w[il] = ssl->rtnextract[il];\n      need += frac * ssl->rtnextract[il];\n"
    "      if (Soil_Bgc::n_org_uptake == 1) {   // NORG: remaining organic extraction, debited from ORGN first\n"
    "        w[il] += ssl->norgExtract(il);\n        need += frac * ssl->norgExtract(il);\n      }\n")
print("patched", t)
