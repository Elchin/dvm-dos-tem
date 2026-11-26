#!/usr/bin/env python3
"""NLOSS patch: model_settings.n_don_leach (0 = off, default, bit-identical) + n_don_sol. Applied to ~/tem-dev/nloss/wt."""
from pathlib import Path
import os; W = Path(os.environ.get("NLW", str(Path.home() / "tem-dev/nloss/wt")))
REFS = ("Refs: DON as the main N loss from unpolluted ecosystems with no N-gas/deposition sink: Perakis & Hedin 2002,\n"
        "//   doi:10.1038/415416a; Hedin et al. 1995, doi:10.2307/1941208; Neff et al. 2003,\n"
        "//   doi:10.1890/1540-9295(2003)001[0205:BITCDO]2.0.CO;2. The concentration x flux form copies the dvmdostem\n"
        "//   AVLN leaching term; n_don_sol (soluble fraction of SOM N per mm of water) has NO published source (calibration).")
def sub(p, old, new, cnt=1):
    f = W / p; s = f.read_text()
    assert s.count(old) == cnt, (p, old[:60], s.count(old)); f.write_text(s.replace(old, new))
# ---- ModelData.h
sub("include/ModelData.h", "  int n_leach_curn_fix;\n",
"""  int n_leach_curn_fix;
  // NLOSS: model_settings.n_don_leach (0 = off, default, bit-identical; 1 = dissolved organic N (DON) leaching from
  // soil organic N, Soil_Bgc::donLayers) and n_don_sol (>= 0, finite; default 0; soluble fraction of SOM N in the
  // drainage-zone water per unit water, same concentration x flux form as the AVLN leaching:
  // DON = n_don_sol*(sum_dz orgn*fdz)/(sum_dz liq*fdz)*qdrain + n_don_sol*orgn[0]/liq[0]*qover, g N/m2/month).
  // The loss is booked in soi2l.orgnlost (1: replaces the baseline C:N-mismatch diagnostic, which never touched the
  // pools), removed from the ORGN pools, added to output NLOST and reported as DONLOST. Needs nfeed (no-op otherwise).
  // """ + REFS + """
  int n_don_leach;
  double n_don_sol;
""")
# ---- ModelData.cpp parse + default
sub("src/ModelData.cpp", """      std::cerr << "FATAL: model_settings.n_leach_curn_fix = 1 requires n_leach_fix = 1 (pools lose exactly NLOST)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
""", """      std::cerr << "FATAL: model_settings.n_leach_curn_fix = 1 requires n_leach_fix = 1 (pools lose exactly NLOST)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // NLOSS: n_don_leach (0 = off, default; 1 = DON leaching) and n_don_sol (>= 0). Refs: see ModelData.h.
  {
    Json::Value dl = controldata["model_settings"].get("n_don_leach", 0);
    if (!bnf::valid_int(dl, 0, 1)) {
      std::cerr << "FATAL: model_settings.n_don_leach must be 0 (off) or 1 (dissolved organic N leaching from soil organic N)" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_don_leach = dl.asInt();
    Json::Value ds = controldata["model_settings"].get("n_don_sol", 0.0);
    if (!ds.isNumeric() || !std::isfinite(ds.asDouble()) || ds.asDouble() < 0.0) {
      std::cerr << "FATAL: model_settings.n_don_sol must be a finite number >= 0" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_don_sol = ds.asDouble();
  }
""")
sub("src/ModelData.cpp", "  n_leach_curn_fix = 0; // v5q-leach-curn (legacy)\n",
    "  n_leach_curn_fix = 0; // v5q-leach-curn (legacy)\n  n_don_leach = 0; n_don_sol = 0.0; // NLOSS (off)\n")
# ---- Soil_Bgc.h
sub("include/Soil_Bgc.h", "  int n_leach_curn_fix = 0;\n",
"""  int n_leach_curn_fix = 0;
  // NLOSS: model_settings.n_don_leach / n_don_sol (0 / 0 = off, default). See ModelData.h.
  int n_don_leach = 0;
  double n_don_sol = 0.0;
  // pure helper (unit-tested): DON leaching per layer don[0..n-1] (g N/m2/month) and its sum:
  // drain = sol*S_o/S_l*qdrain over the drainage zone (S_o = sum max(0,orgn)*fdz, S_l = sum max(0,liq)*fdz,
  // fdz as drainZoneAvln; 0 when S_l <= 0), split by max(0,orgn)*fdz; over = sol*max(0,orgn[0])/liq[0]*qover
  // into layer 0 (0 when liq[0] <= 0). Rates vanish with the ORGN state (positivity).
  static double donLayers(const int n, const double z[], const double dz[], const double liq[],
                          const double orgn[], const double draindepth, const double qdrain,
                          const double qover, const double sol, double don[]);
""")
# ---- Soil_Bgc.cpp helper
sub("src/Soil_Bgc.cpp", "double Soil_Bgc::limitedExtraction(const double r, const double A, const double tau) {\n",
"""// NLOSS (n_don_leach 1): DON leaching per layer, see Soil_Bgc.h / ModelData.h.
double Soil_Bgc::donLayers(const int n, const double z[], const double dz[], const double liq[],
                           const double orgn[], const double draindepth, const double qdrain,
                           const double qover, const double sol, double don[]) {
  const int nn = (n < MAX_SOI_LAY) ? n : MAX_SOI_LAY;
  double wo[MAX_SOI_LAY] = {0.0}, so = 0.0, sl = 0.0;
  for (int i = 0; i < nn; i++) {
    don[i] = 0.0;
    double fdz = 0.0;
    if ((z[i] + dz[i]) <= draindepth) { fdz = 1.0; }
    else if (z[i] < draindepth) { fdz = (draindepth - z[i]) / dz[i]; }
    wo[i] = fmax(0., orgn[i]) * fdz; so += wo[i]; sl += fmax(0., liq[i]) * fdz;
  }
  if (nn <= 0 || !(sol > 0.0)) { return 0.0; }
  if (sl > 0.0 && so > 0.0 && qdrain > 0.0) {
    const double drain = sol * so / sl * qdrain;
    for (int i = 0; i < nn; i++) { don[i] = drain * (wo[i] / so); }
  }
  if (liq[0] > 0.0 && qover > 0.0) { don[0] += sol * fmax(0., orgn[0]) / liq[0] * qover; }
  double t = 0.0;
  for (int i = 0; i < nn; i++) { t += don[i]; }
  return t;
}

double Soil_Bgc::limitedExtraction(const double r, const double A, const double tau) {
""")
# deltan booking (after End baseline, inside nfeed)
sub("src/Soil_Bgc.cpp", """        del_soi2l.orgnlost  += bd->m_soid.orgnsum - orgneven;
      }
    } // End baseline
""", """        del_soi2l.orgnlost  += bd->m_soid.orgnsum - orgneven;
      }
    } // End baseline
    if (n_don_leach == 1) {   // NLOSS: realised DON leaching replaces the (never applied) baseline mismatch
      double don[MAX_SOI_LAY];
      del_soi2l.orgnlost = donLayers(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, ed->m_sois.liq,
                                     tmp_sois.orgn, ed->m_sois.draindepth, ed->m_soi2l.qdrain,
                                     ed->m_soi2l.qover, n_don_sol, don);
    }
""")
# deltastate removal
sub("src/Soil_Bgc.cpp", """    double leach_nd[MAX_SOI_LAY] = {0.0};   // v5q-ndrain (n_leach_fix 1 only)
""", """    double leach_nd[MAX_SOI_LAY] = {0.0};   // v5q-ndrain (n_leach_fix 1 only)
    double don_nd[MAX_SOI_LAY] = {0.0};     // NLOSS (n_don_leach 1 only)
    if (n_don_leach == 1) {
      donLayers(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, ed->m_sois.liq, tmp_sois.orgn,
                ed->m_sois.draindepth, ed->m_soi2l.qdrain, ed->m_soi2l.qover, n_don_sol, don_nd);
    }
""")
sub("src/Soil_Bgc.cpp", """        del_sois.orgn[il] += bd->m_a2soi.orgninput;
      }
""", """        del_sois.orgn[il] += bd->m_a2soi.orgninput;
      }
      if (n_don_leach == 1) { del_sois.orgn[il] -= don_nd[il]; }   // NLOSS: DON leaching
""")
# ---- Cohort.cpp
sub("src/Cohort.cpp", "  soilbgc.n_leach_curn_fix = md->n_leach_curn_fix;     // v5q-leach-curn (0 = legacy)\n",
    "  soilbgc.n_leach_curn_fix = md->n_leach_curn_fix;     // v5q-leach-curn (0 = legacy)\n"
    "  soilbgc.n_don_leach = md->n_don_leach; soilbgc.n_don_sol = md->n_don_sol; // NLOSS (0 = off)\n")
# ---- Runner.cpp NLOST + DONLOST
sub("src/Runner.cpp", "        nlost = cohort.bdall->m_soi2l.avlnlost;\n",
    "        nlost = cohort.bdall->m_soi2l.avlnlost;\n        if (md.n_don_leach == 1) { nlost += cohort.bdall->m_soi2l.orgnlost; }   // NLOSS: + realised DON\n")
sub("src/Runner.cpp", "        nlost = cohort.bdall->y_soi2l.avlnlost;\n",
    "        nlost = cohort.bdall->y_soi2l.avlnlost;\n        if (md.n_don_leach == 1) { nlost += cohort.bdall->y_soi2l.orgnlost; }   // NLOSS: + realised DON\n")
f = W / "src/Runner.cpp"; s = f.read_text()
i = s.index('  map_itr = netcdf_outputs.find("NLOST");'); j = s.index("}//end critical(outputNLOST)", i); j = s.index("\n", s.index("map_itr = netcdf_outputs.end();", j)) + 1
blk = s[i:j]
nb = blk.replace('"NLOST"', '"DONLOST"').replace("NetCDF output: NLOST", "NetCDF output: DONLOST").replace("outputNLOST", "outputDONLOST").replace("nlost_for_output", "donlost_for_output")
import re
nb = re.sub(r"        // orgnlost is not a realised flux.*?\n(?=        nlost = )", "", nb, flags=re.S)
nb = nb.replace("nlost = cohort.bdall->m_soi2l.avlnlost;\n        if (md.n_don_leach == 1) { nlost += cohort.bdall->m_soi2l.orgnlost; }   // NLOSS: + realised DON\n",
                "nlost = (md.n_don_leach == 1) ? cohort.bdall->m_soi2l.orgnlost : 0.0;   // NLOSS: DON leaching (0 when off)\n")
nb = nb.replace("nlost = cohort.bdall->y_soi2l.avlnlost;\n        if (md.n_don_leach == 1) { nlost += cohort.bdall->y_soi2l.orgnlost; }   // NLOSS: + realised DON\n",
                "nlost = (md.n_don_leach == 1) ? cohort.bdall->y_soi2l.orgnlost : 0.0;   // NLOSS: DON leaching (0 when off)\n")
assert nb.count("orgnlost") == 2 and "avlnlost" not in nb, nb
f.write_text(s[:j] + "\n  //DONLOST (NLOSS, model_settings.n_don_leach 1; 0 otherwise)\n" + nb + s[j:])
sub("include/OutputHolder.h", "  std::vector<double> nlost_for_output;\n", "  std::vector<double> nlost_for_output;\n  std::vector<double> donlost_for_output;   // NLOSS\n")
sub("config/output_spec.csv", "NLOST,Soil nitrogen losses,g/m2/time,,,invalid,invalid,invalid,invalid,double,\n",
    "NLOST,Soil nitrogen losses,g/m2/time,,,invalid,invalid,invalid,invalid,double,\n"
    "DONLOST,Dissolved organic N leaching (model_settings.n_don_leach 1; 0 otherwise; included in NLOST),g/m2/time,,,invalid,invalid,invalid,invalid,double,\n")
print("patched")
