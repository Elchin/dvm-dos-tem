#!/usr/bin/env python3
"""§83 WINN fix 1: the smoke run showed the frozen term is zeroed by the legacy AVLN-budget check/rescale of deltan (drainage-zone AVLN is 0 while frozen, a net negative total sends nminadj = 0 -> nscale 0 -> every layer's netnmin x 0).
Fix (default-off path only): the frozen term is kept out of totnetnmin / the rescale (added after it), and a negative (immobilising) frozen net is limited by the layer's own AVLN with the existing G1 limiter (limitedExtraction, n_extract_tau). usage: patchWIN83b.py ROOT"""
import sys
from pathlib import Path
root = Path(sys.argv[1]); p = root / "src/Soil_Bgc.cpp"; s = p.read_text()
def sub(old, new):
    global s; assert s.count(old) == 1, (old[:70], s.count(old)); s = s.replace(old, new)
sub("    const double winn_zt = (winn::mode == 2) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;\n",
    "    const double winn_zt = (winn::mode == 2) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;\n    double winn_fz[MAX_SOI_LAY] = {0.0};   // frozen-part net N by layer: added after the AVLN-budget check/rescale below (it is a within-layer ORGN->AVLN transfer)\n")
sub("""          del_soi2soi.netnmin[i] += getNetmin(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil,
                                              decay, calpar.micbnup, 1.0);
""", """          double nfz = getNetmin(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0);
          if (nfz < 0.0) { nfz = -limitedExtraction(-nfz, tmp_sois.avln[i], n_extract_tau); }   // immobilisation cannot exceed the layer's own AVLN (G1 limiter)
          winn_fz[i] = nfz;
""")
sub("        bageq::cur[bageq::NET_RAW][i] = del_soi2soi.netnmin[i]; bageq::cur[bageq::RH_USED][i] = rh_u + fz_rh;\n",
    "        bageq::cur[bageq::NET_RAW][i] = del_soi2soi.netnmin[i] + winn_fz[i]; bageq::cur[bageq::RH_USED][i] = rh_u + fz_rh;\n")
sub("    if ( !this->baseline ) {\n      del_soi2l.orgnlost = 0.0; // Dynamic Organic N lost - not yet done.\n",
    """    if (winn::mode != 0) {   // WINTERN (section 83): frozen-part net N joins the layer netnmin after the budget check/rescale
      for (int i = 0; i < cd->m_soil.numsl; i++) { del_soi2soi.netnmin[i] += winn_fz[i]; }
    }

    if ( !this->baseline ) {
      del_soi2l.orgnlost = 0.0; // Dynamic Organic N lost - not yet done.
""")
p.write_text(s); print("patched b", root)
