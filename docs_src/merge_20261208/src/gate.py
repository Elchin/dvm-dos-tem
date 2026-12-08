import re
def sub(f, old, new, count=1):
    t = open(f).read()
    assert t.count(old) == count, (f, old[:60], t.count(old))
    open(f, "w").write(t.replace(old, new))
G = "temutil::wiemip_fire_fixes"
# global flag
sub("include/TEMUtilityFunctions.h", "namespace temutil {\n",
    "namespace temutil {\n\n  // WIEMIP4 fire-model robustness changes that also act outside fire months (merge 2026-12-08):\n"
    "  // 1 = on (Rady WIEMIP4 behaviour), 0 = pre-merge (bit-identical). Set by ModelData from\n"
    "  // model_settings.fire_wiemip_fixes (-1 default = follow model_settings.fire).\n"
    "  extern int wiemip_fire_fixes;\n")
t = open("src/TEMUtilityFunctions.cpp").read()
i = t.index("namespace temutil {")
open("src/TEMUtilityFunctions.cpp","w").write(t[:i] + "namespace temutil { int wiemip_fire_fixes = 0; }   // see TEMUtilityFunctions.h\n\n" + t[i:])
# Ground: two thickness floors
sub("src/Ground.cpp", "      thick = fmax(thick, MIN_VIABLE_SHLW_THICK);\n",
    "      if (%s == 1) { thick = fmax(thick, MIN_VIABLE_SHLW_THICK); }   // gated: fire_wiemip_fixes\n" % G)
sub("src/Ground.cpp", "  if (sl->isFibric && sl->dz < MIN_VIABLE_SHLW_THICK) {",
    "  if (%s == 1 && sl->isFibric && sl->dz < MIN_VIABLE_SHLW_THICK) {   // gated: fire_wiemip_fixes" % G)
# Soil_Bgc
sub("src/Soil_Bgc.cpp", '#include "../include/Soil_Bgc.h"\n', '#include "../include/Soil_Bgc.h"\n#include "../include/TEMUtilityFunctions.h"\n')
sub("src/Soil_Bgc.cpp", "    if (ltrflc[i] > MIN_LTRFAL_C_FOR_CN && ltrfln[i] > 0.) {",
    "    if (ltrflc[i] > ((%s == 1) ? MIN_LTRFAL_C_FOR_CN : 0.) && ltrfln[i] > 0.) {   // gated: fire_wiemip_fixes (0: legacy > 0.)" % G)
sub("src/Soil_Bgc.cpp",
    "    bd->prvltrfcnque[il].clear();\n    for(int i=0; i<12; i++) {\n      double tmpcn",
    "    // gated: fire_wiemip_fixes 1 = WIEMIP4 (clear once, read all 12 months); 0 = legacy (clear inside the\n"
    "    //   loop over 10, so only month 10 survives; kept for bit-identity)\n"
    "    const int nq_rd = (%s == 1) ? 12 : 10;\n"
    "    if (%s == 1) { bd->prvltrfcnque[il].clear(); }\n"
    "    for(int i=0; i<nq_rd; i++) {\n"
    "      if (%s != 1) { bd->prvltrfcnque[il].clear(); }\n      double tmpcn" % (G, G, G))
sub("src/Soil_Bgc.cpp", "  double cn = (yrltrcn > MIN_LTRFAL_CN) ? yrltrcn : MIN_LTRFAL_CN;",
    "  double cn = (%s != 1 || yrltrcn > MIN_LTRFAL_CN) ? yrltrcn : MIN_LTRFAL_CN;   // gated: fire_wiemip_fixes" % G)
# Cohort, Vegetation, Vegetation_Bgc
sub("src/Cohort.cpp", "          cd.m_soil.frootfrac[il][ip] = 0.0;\n        }\n      } // end m_soil.numsl loop",
    "          if (%s == 1) { cd.m_soil.frootfrac[il][ip] = 0.0; }   // gated: fire_wiemip_fixes\n        }\n      } // end m_soil.numsl loop" % G)
sub("src/Vegetation.cpp", "  cd->mthsdist = rd.yrsdist * 12;", "  if (%s == 1) { cd->mthsdist = rd.yrsdist * 12; }   // gated: fire_wiemip_fixes (WIEMIP2 restart continuity)" % G)
sub("src/Vegetation_Bgc.cpp", "  bd->m_vegs.deadc0 = rdata.deadc[ipft];\n  bd->m_vegs.deadn0 = rdata.deadn[ipft];\n",
    "  if (%s == 1) {   // gated: fire_wiemip_fixes (WIEMIP2 restart continuity)\n    bd->m_vegs.deadc0 = rdata.deadc[ipft];\n    bd->m_vegs.deadn0 = rdata.deadn[ipft];\n  }\n" % G)
# ModelData: parse
sub("src/ModelData.cpp", "    fire = v.asInt();\n  }\n",
    "    fire = v.asInt();\n  }\n"
    "  {   // merge 2026-12-08 (rady/WIEMIP4): -1 (default) = follow 'fire'; 0 = pre-merge behaviour; 1 = WIEMIP4 robustness changes\n"
    "    Json::Value v = controldata[\"model_settings\"].get(\"fire_wiemip_fixes\", -1);\n"
    "    if (!bnf::valid_int(v, -1, 1)) {\n"
    "      std::cerr << \"FATAL: model_settings.fire_wiemip_fixes must be -1 (default: same as model_settings.fire), 0 (pre-merge) or 1 (WIEMIP4 changes on)\" << std::endl;\n"
    "      exit(EXIT_FAILURE);\n    }\n"
    "    temutil::wiemip_fire_fixes = (v.asInt() < 0) ? fire : v.asInt();\n  }\n")
sub("config/config.js",
    "    \"fire_n_redep_fix\": 0, ",
    "    \"fire_wiemip_fixes\": -1,          // rady/WIEMIP4 robustness changes that act outside fire months too (litter-seeded fibric\n"
    "                                        //   layer floor 0.5 mm, litterfall C:N guards, prvltrfcn restart read, restart deadc0/mthsdist,\n"
    "                                        //   moss frootfrac reset): -1 (default) = same as \"fire\", 0 = pre-merge, 1 = on.\n"
    "                                        //   docs_src/MERGE_upstream_fire_2026-12-08.md\n"
    "    \"fire_n_redep_fix\": 0, ")
print("gated OK")
