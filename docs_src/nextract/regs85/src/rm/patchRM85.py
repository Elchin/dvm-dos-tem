#!/usr/bin/env python3
"""§85 RESC: default-off model_settings.n_rescale_mode (0 legacy = bit-identical; 1 = per-layer immobilisation limit, no column-wide rescale of net N mineralisation).
New include/RescaleMode.h (resc::mode inline switch + parse, as WinterNmin.h; no ModelData.h layout change, only Soil_Bgc.cpp and ModelData.cpp recompile). Soil_Bgc.h: helper limitImmobilisation. Soil_Bgc.cpp: helper + deltan (limit applied after the per-layer net N and the extraction total, before the leaching cap; legacy rescale call skipped in mode 1). ModelData.cpp: strict 0/1 parse after the WINTERN block. usage: patchRM85.py ROOT (RescaleMode.h is read from beside the script)"""
import sys
from pathlib import Path
root = Path(sys.argv[1])
def edit(rel, pairs):
    p = root / rel; s = p.read_text()
    for old, new in pairs:
        assert s.count(old) == 1, (rel, old[:70], s.count(old)); s = s.replace(old, new)
    p.write_text(s)
edit("include/Soil_Bgc.h", [(
"  static int n_netnmin_rescale_guard;\n",
"""  static int n_netnmin_rescale_guard;
  // RESC (section 85), OFF by default: model_settings.n_rescale_mode (include/RescaleMode.h, resc::mode): 1 replaces the column-wide rescale of the
  // net N mineralisation by a per-layer limit of the immobilising layers by their OWN AVLN. Helper (pure, unit-tested): netnmin[i] < 0 ->
  // -limitedExtraction(-netnmin[i], avln[i], tau); netnmin[i] >= 0 unchanged; returns the column total after the limit.
  static double limitImmobilisation(double netnmin[], const double avln[], const int n, const double tau);
""")])
edit("src/Soil_Bgc.cpp", [(
'#include "../include/WinterNmin.h"   // WINTERN (section 83): default-off frozen-layer N mineralisation\n',
'#include "../include/WinterNmin.h"   // WINTERN (section 83): default-off frozen-layer N mineralisation\n#include "../include/RescaleMode.h"   // RESC (section 85): default-off per-layer immobilisation limit\n'), (
"/** Fix G1 (v5n): AVLN part of the root N extraction r from a pool A.",
"""/** RESC (section 85): per-layer limit of net immobilisation by the layer's own AVLN (n_rescale_mode 1), see include/RescaleMode.h. */
double Soil_Bgc::limitImmobilisation(double netnmin[], const double avln[], const int n, const double tau) {
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    if (netnmin[i] < 0.0) { netnmin[i] = -limitedExtraction(-netnmin[i], avln[i], tau); }
    tot += netnmin[i];
  }
  return tot;
}

/** Fix G1 (v5n): AVLN part of the root N extraction r from a pool A."""), (
"    dg_nscale = 1.0; dg_totnetnmin_raw = totnetnmin; dg_totnextract = totnextract; dg_totdzavln = totdzavln; // v5n diag only\n",
"""    dg_nscale = 1.0; dg_totnetnmin_raw = totnetnmin; dg_totnextract = totnextract; dg_totdzavln = totdzavln; // v5n diag only
    if (resc::mode == 1) {   // RESC (section 85): immobilising layers limited by their own AVLN; the column-wide rescale below is skipped
      totnetnmin = limitImmobilisation(del_soi2soi.netnmin, tmp_sois.avln, cd->m_soil.numsl, n_extract_tau);
    }
"""), (
"""        dg_nscale = rescaleNetNmin(del_soi2soi.netnmin, cd->m_soil.numsl, nminadj,
                                   totnetnmin, n_netnmin_rescale_guard);
""",
"""        if (resc::mode == 0) {   // RESC: mode 1 skips the column-wide rescale
          dg_nscale = rescaleNetNmin(del_soi2soi.netnmin, cd->m_soil.numsl, nminadj,
                                     totnetnmin, n_netnmin_rescale_guard);
        }
""")])
edit("src/ModelData.cpp", [(
'#include "../include/WinterNmin.h"   // WINTERN (section 83)\n',
'#include "../include/WinterNmin.h"   // WINTERN (section 83)\n#include "../include/RescaleMode.h"   // RESC (section 85)\n'), (
"""  // v5q-gpp-fleaf: gpp_fleaf_mode (0 = legacy, default; 1 = GPP x fleaf, all PFTs; 2 = non-woody PFTs only).""",
"""  {  // RESC (section 85): n_rescale_mode (0 = legacy column-wide rescale, default; 1 = per-layer own-AVLN immobilisation limit), see include/RescaleMode.h
    const std::string rerr = resc::parse(controldata["model_settings"], resc::mode);
    if (!rerr.empty()) { std::cerr << rerr << std::endl; exit(EXIT_FAILURE); }
  }
  // v5q-gpp-fleaf: gpp_fleaf_mode (0 = legacy, default; 1 = GPP x fleaf, all PFTs; 2 = non-woody PFTs only).""")])
(root / "include/RescaleMode.h").write_text(Path(sys.argv[0]).with_name("RescaleMode.h").read_text()) if not (root / "include/RescaleMode.h").exists() else None
print("patched", root)
