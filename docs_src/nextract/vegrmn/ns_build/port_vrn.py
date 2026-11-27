#!/usr/bin/env python3
"""Section 50: veg_rm_n_release (default 0 = off, bit-identical). Applies the same patch to a dvmdostem tree
(usage: port_vrn.py TREE). Anchors are asserted unique; the script refuses to run twice."""
import sys
from pathlib import Path
R = Path(sys.argv[1])
assert "veg_rm_n_release" not in (R / "include/ModelData.h").read_text(), "already patched"
def sub(f, old, new, count=1):
    p = R / f; t = p.read_text(); assert t.count(old) == count, (f, old[:60], t.count(old))
    p.write_text(t.replace(old, new))
DOC = """// veg_rm_n_release (section 50, WORK_NOTES_hg_t2; default 0 = off, legacy, bit-identical): when maintenance
// respiration exceeds a part's GPP share (Vegetation_Bgc::delta, rm_wholePFT > gpp_all: npp[i] = gpp*cpart[i] - rm[i]
// < 0) the legacy code removes that C from the part (deltastate: dC = npp - ltrfalc) but moves no N, so the part's
// C:N falls every winter (sedge leaf C:N 12.7 vs demand 58, section 49). With 1, deltanfeed moves
// |npp[i]| x strn[i]/c[i] (the respired C at the tissue C:N) from the part's structural N to the PFT's labile N
// through the resorption flux (del_v2v.nresorb[i], so NRESORB includes it); capped so the month's net structural-N
// rate (snuptake + nmobil - ltrfaln - nresorb - release) never takes strn[i] below 0. Vegetation-internal transfer:
// N conserved, no soil flux. Refs: N retranslocation from senescing/respiring tissue to a labile pool in TEM-family
// models (Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219); the respiration-
// coupled rule itself has no published source."""
sub("include/ModelData.h", "  int n_safetynet_conserve;\n",
    "  int n_safetynet_conserve;\n" + "\n".join("  " + l for l in DOC.splitlines()) + "\n  int veg_rm_n_release = 0;   // 0 (default, legacy) or 1\n")
sub("src/ModelData.cpp", """    std::cerr << "FATAL: model_settings n_safetynet_conserve must be 0, 1 or 2" << std::endl;
    exit(EXIT_FAILURE);
  }
""", """    std::cerr << "FATAL: model_settings n_safetynet_conserve must be 0, 1 or 2" << std::endl;
    exit(EXIT_FAILURE);
  }
  // veg_rm_n_release (section 50), default 0 = off (legacy). See ModelData.h / Vegetation_Bgc.h.
  veg_rm_n_release = controldata["model_settings"].get("veg_rm_n_release", 0).asInt();
  if (veg_rm_n_release < 0 || veg_rm_n_release > 1) {
    std::cerr << "FATAL: model_settings veg_rm_n_release must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
""")
sub("include/Vegetation_Bgc.h", "  static int n_uptake_shared_cap;\n", "  static int n_uptake_shared_cap;\n" + "\n".join("  " + l for l in DOC.splitlines()) + """
  static int veg_rm_n_release;
  // Pure helper (unit-tested): for sw == 1 adds the release of every part with npp[i] < 0, c[i] > 0, strn[i] > 0 to
  // nresorb[i]: rel = min(-npp[i]*strn[i]/c[i], max(0, strn[i] + nin[i])), nin[i] = the part's other net
  // structural-N rate this month (snuptake + nmobil - ltrfaln - nresorb). Returns the total; sw != 1: no-op, 0.
  static double rmNRelease(int sw, const double npp[], const double c[], const double strn[], const double nin[],
                           double nresorb[], int n);
""")
sub("src/Vegetation_Bgc.cpp", "int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)\n",
    """int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)
int Vegetation_Bgc::veg_rm_n_release = 0;      // section 50, default off (legacy)
double Vegetation_Bgc::rmNRelease(int sw, const double npp[], const double c[], const double strn[], const double nin[],
                                  double nresorb[], int n) {   // veg_rm_n_release, see Vegetation_Bgc.h
  if (sw != 1) { return 0.0; }
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    if (npp[i] < 0.0 && c[i] > 0.0 && strn[i] > 0.0) {
      double rel = -npp[i] * strn[i] / c[i];
      const double cap = strn[i] + nin[i];
      if (!(cap > 0.0)) { rel = 0.0; } else if (rel > cap) { rel = cap; }
      nresorb[i] += rel; tot += rel;
    }
  }
  return tot;
}
""")
sub("src/Vegetation_Bgc.cpp", "    // end of nfeed\n", """    if (veg_rm_n_release == 1) {   // section 50: N leaves a part with the C its maintenance respiration removes
      double npp[NUM_PFT_PART], c[NUM_PFT_PART], s[NUM_PFT_PART], nin[NUM_PFT_PART];
      for (int i = 0; i < NUM_PFT_PART; i++) {
        npp[i] = del_a2v.npp[i]; c[i] = tmp_vegs.c[i]; s[i] = tmp_vegs.strn[i];
        nin[i] = del_soi2v.snuptake[i] + del_v2v.nmobil[i] - del_v2soi.ltrfaln[i] - del_v2v.nresorb[i];
      }
      rmNRelease(1, npp, c, s, nin, del_v2v.nresorb, NUM_PFT_PART);
    }
    // end of nfeed
""")
sub("src/Cohort.cpp", "  Vegetation_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;   // NORG\n",
    "  Vegetation_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;   // NORG\n  Vegetation_Bgc::veg_rm_n_release = modeldatapointer->veg_rm_n_release;   // section 50 (default 0)\n")
print("patched", R)
