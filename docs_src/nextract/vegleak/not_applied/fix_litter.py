#!/usr/bin/env python3
"""VEGLEAK (section 43) fix: litter-fall placement closure in Soil_Bgc::prepareIntegration, switch-on path only
(soilbgc.litter_fix = Cohort norg_on: n_org_uptake 1 + CMT block + nfeed). Off: bit-identical (code not reached).
Adds include/LitterPlace.h (copy), tests/unit/test_vegleak_litter.cpp (copy), a stderr event line (first 30 events)
and a 'VEGLEAK summary' line. usage: fix_litter.py TREE SRCDIR"""
import sys, shutil
from pathlib import Path
t, src = Path(sys.argv[1]), Path(sys.argv[2])
shutil.copy2(src / "LitterPlace.h", t / "include/LitterPlace.h")
shutil.copy2(src / "test_vegleak_litter.cpp", t / "tests/unit/test_vegleak_litter.cpp")
def sub(p, a, b, n=1):
    s = p.read_text(); assert s.count(a) == n, (p, a, s.count(a)); p.write_text(s.replace(a, b))
H = t / "include/Soil_Bgc.h"
sub(H, "  static long long norg_guard;    // NORG: soil-side guard hits (expected 0)\n",
    "  static long long norg_guard;    // NORG: soil-side guard hits (expected 0)\n"
    "  bool litter_fix = false;        // VEGLEAK: litter placement closure (set by Cohort = NORG active), see LitterPlace.h\n"
    "  static long long lfix_events;   // VEGLEAK: months with unplaced litter N > 1e-9 g/m2 (moved to the first non-moss layer)\n"
    "  static double lfix_n, lfix_c;   // VEGLEAK: litter N / C moved (cumulative, g/m2)\n")
C = t / "src/Soil_Bgc.cpp"
sub(C, "long long Soil_Bgc::norg_guard = 0;\n",
    "long long Soil_Bgc::norg_guard = 0;\nlong long Soil_Bgc::lfix_events = 0;   // VEGLEAK\ndouble Soil_Bgc::lfix_n = 0.0, Soil_Bgc::lfix_c = 0.0;\n")
s = C.read_text(); i = s.index("#include"); C.write_text(s[:i] + '#include "../include/LitterPlace.h"   // VEGLEAK\n' + s[i:])
sub(C, "  //SOM decompositin Kd will updated based on previous 12\n",
    "  if (litter_fix) {   // VEGLEAK (switch-on path only): litter that the placement above put in no layer\n"
    "    const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n"
    "    double mc = 0.0, mn = 0.0;\n"
    "    const int j = lplace::placeMissing(nsl, cd->m_soil.type, ltrflc, ltrfln, bd->m_v2soi.ltrfalcall + bd->m_v2soi.mossdeathc,\n"
    "                                       bd->m_v2soi.ltrfalnall + bd->m_v2soi.mossdeathn, mc, mn);\n"
    "    if (j >= 0) {\n"
    "      if (ltrflc[j] > 0. && ltrfln[j] > 0.) { bd->m_soid.ltrfcn[j] = ltrflc[j] / ltrfln[j]; }\n"
    "      lfix_n += mn; lfix_c += mc;\n"
    "      if (mn > 1.0e-9) {\n"
    "        if (++lfix_events <= 30) {\n"
    "          std::cerr << \"VEGLEAK litter: event=\" << lfix_events << \" moved_n=\" << mn << \" moved_c=\" << mc << \" to_layer=\" << j << \" types=\";\n"
    "          for (int i = 0; i < nsl; i++) { std::cerr << cd->m_soil.type[i]; }\n"
    "          std::cerr << std::endl;\n"
    "        }\n"
    "      }\n"
    "    }\n"
    "  }\n\n"
    "  //SOM decompositin Kd will updated based on previous 12\n")
K = t / "src/Cohort.cpp"
sub(K, "  soilbgc.prepareIntegration(md->get_nfeed(), md->get_avlnflg(),\n",
    "  soilbgc.litter_fix = norg_on;   // VEGLEAK: litter placement closure on the NORG (switch-on) path only\n"
    "  soilbgc.prepareIntegration(md->get_nfeed(), md->get_avlnflg(),\n")
R = t / "src/Runner.cpp"
sub(R, "              << \" orgcut_tot=\" << Vegetation_Bgc::norg_cut_tot << \" soil_guard=\" << Soil_Bgc::norg_guard << std::endl;\n",
    "              << \" orgcut_tot=\" << Vegetation_Bgc::norg_cut_tot << \" soil_guard=\" << Soil_Bgc::norg_guard << std::endl;\n"
    "    std::cerr << \"VEGLEAK summary: stage=\" << stage << \" litter_events=\" << Soil_Bgc::lfix_events << \" litter_n_moved=\" << Soil_Bgc::lfix_n\n"
    "              << \" litter_c_moved=\" << Soil_Bgc::lfix_c << std::endl;\n")
print("fix_litter applied", t)
