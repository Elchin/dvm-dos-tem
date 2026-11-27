#!/usr/bin/env python3
"""VEGLEAK2 (section 44) diagnostic, stderr only, no physics: extends the section-43 NSB diagnostic (env NSBAL_DIAG,
n_uptake_shared_cap == 3) with a soil-step decomposition (NSBS line, every month) and per-layer soil N (NSBL lines,
yr-index range from env NSBAL_DETAIL="a-b"). In Soil_Bgc::deltastate each evaluation's N derivative is checked:
imb = sum(dORGN + dAVLN) + dWDEBRISN - (litter N + orgninput + avlninput - leaching - root extraction (mineral+organic)
+ debris N input); the vertical SOM N transport sum(del_orgn) (zero if it conserves) and the shallow->deep / deep->mineral
amounts exported vs delivered are recorded. In Integrator::updateMonthlySbgc the soil N of y is summed after c2ystate
(Yc2y), after the negpool heal / debt payment (Y0) and after adapt() + safety net (Y1, before y2cstate clamps).
usage: diag_nsbal2.py TREE"""
import sys
from pathlib import Path
t = Path(sys.argv[1])
def sub(p, a, b):
    s = p.read_text(); assert s.count(a) == 1, (p, a[:70], s.count(a)); p.write_text(s.replace(a, b))
# ---- Soil_Bgc.h: diagnostic members (public) ----
sub(t / "include/Soil_Bgc.h", "  double norgExtract(const int il) const { return rtnextract_org[il]; }   // NORG: safety-net debit (Integrator)\n",
    "  double norgExtract(const int il) const { return rtnextract_org[il]; }   // NORG: safety-net debit (Integrator)\n"
    "  // VEGLEAK2 diagnostic (stderr only; set by Cohort with env NSBAL_DIAG): per-evaluation soil N derivative check\n"
    "  int nsb_on = 0; long nsb_ev = 0; double nsb_imb0 = 0, nsb_imbsum = 0, nsb_imbmax = 0, nsb_tr0 = 0, nsb_trsum = 0;\n"
    "  double nsb_s2d0 = 0, nsb_s2ddel0 = 0, nsb_d2m0 = 0, nsb_d2mdel0 = 0, nsb_dlleft0 = 0, nsb_mlleft0 = 0, nsb_xtopdl0 = 0;\n"
    "  double nsb_ltr0 = 0, nsb_rtx0 = 0, nsb_rtxo0 = 0, nsb_nin0 = 0, nsb_ndr0 = 0, nsb_wdin0 = 0, nsb_dwd0 = 0;\n"
    "  double nsb_trl0[MAX_SOI_LAY] = {0.0}, nsb_dorgn0[MAX_SOI_LAY] = {0.0}, nsb_davln0[MAX_SOI_LAY] = {0.0};\n"
    "  double nsb_tr_cur = 0, nsb_s2d_cur = 0, nsb_s2ddel_cur = 0, nsb_d2m_cur = 0, nsb_d2mdel_cur = 0, nsb_dl_cur = 0, nsb_ml_cur = 0, nsb_xd_cur = 0;\n"
    "  double nsb_trl_cur[MAX_SOI_LAY] = {0.0};\n"
    "  double nsbLtrfln(const int il) const { return ltrfln[il]; } double nsbRtx(const int il) const { return rtnextract[il]; }\n"
    "  void nsbReset() { nsb_ev = 0; nsb_imb0 = nsb_imbsum = nsb_imbmax = nsb_tr0 = nsb_trsum = 0.0; }\n")
C = t / "src/Soil_Bgc.cpp"
sub(C, "  double del_orgn[MAX_SOI_LAY]= {0.0};",
    "  double nsb_s2ddel = 0.0, nsb_d2mdel = 0.0;   // VEGLEAK2 diag (delivered SOM N, this evaluation)\n  double del_orgn[MAX_SOI_LAY]= {0.0};")
sub(C, "        del_orgn[il] += (n_som_move_fix == 1) ? dcaddfrac * s2dorgn : s2dorgn;\n",
    "        del_orgn[il] += (n_som_move_fix == 1) ? dcaddfrac * s2dorgn : s2dorgn;\n"
    "        if (nsb_on) { nsb_s2ddel += (n_som_move_fix == 1) ? dcaddfrac * s2dorgn : s2dorgn; }   // VEGLEAK2 diag\n")
sub(C, "        del_orgn[il] = d2morgn * dcaddfrac;\n",
    "        del_orgn[il] = d2morgn * dcaddfrac;\n        if (nsb_on) { nsb_d2mdel += d2morgn * dcaddfrac; }   // VEGLEAK2 diag\n")
sub(C, "          del_orgn[il] += s2dorgn;\n",
    "          del_orgn[il] += s2dorgn;\n          if (nsb_on) { nsb_s2ddel += s2dorgn; }   // VEGLEAK2 diag\n")
sub(C, "          del_orgn[il] += w[il]*mn;",
    "          if (nsb_on) { nsb_d2mdel += w[il]*mn; }   // VEGLEAK2 diag\n          del_orgn[il] += w[il]*mn;")
sub(C, "  /////////////// Nitrogen pools in soil ///////////////////////////////////\n",
    "  if (nsb_on) {   // VEGLEAK2 diag: vertical SOM N transport of this evaluation (sum is 0 if it conserves)\n"
    "    nsb_tr_cur = 0.0;\n"
    "    for (int il = 0; il < MAX_SOI_LAY; il++) { nsb_trl_cur[il] = (il < cd->m_soil.numsl) ? del_orgn[il] : 0.0; nsb_tr_cur += nsb_trl_cur[il]; }\n"
    "    nsb_s2d_cur = s2dorgn; nsb_s2ddel_cur = nsb_s2ddel; nsb_d2m_cur = d2morgn; nsb_d2mdel_cur = nsb_d2mdel;\n"
    "    nsb_dl_cur = dlleft; nsb_ml_cur = mlleft; nsb_xd_cur = xtopdlthick;\n"
    "  }\n"
    "  /////////////// Nitrogen pools in soil ///////////////////////////////////\n")
sub(C, "    for(int il = 0; il<cd->m_soil.numsl; il++) {\n      // organic N pools\n",
    "    double nsb_nin = 0.0, nsb_ndr = 0.0;   // VEGLEAK2 diag\n"
    "    for(int il = 0; il<cd->m_soil.numsl; il++) {\n      // organic N pools\n")
sub(C, "    } // end of soil layer loop\n",
    "      if (nsb_on) { nsb_nin += ninput; nsb_ndr += ndrain; }   // VEGLEAK2 diag\n    } // end of soil layer loop\n")
sub(C, "  } // end of 'if (this->nfeed == 1)'\n",
    "    if (nsb_on) {   // VEGLEAK2 diag: N derivative imbalance of this evaluation\n"
    "      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n"
    "      double sd = (tmp_sois.wdebrisc > 0.) ? del_sois.wdebrisn : 0.0, ltr = 0.0, rtx = 0.0, rtxo = 0.0;\n"
    "      for (int il = 0; il < nsl; il++) { sd += del_sois.orgn[il] + del_sois.avln[il]; ltr += ltrfln[il]; rtx += rtnextract[il];\n"
    "        if (n_org_uptake == 1) { rtxo += rtnextract_org[il]; } }\n"
    "      const double wdin = (tmp_sois.wdebrisc > 0.) ? d2wdebrisn : 0.0;\n"
    "      const double imb = sd - (ltr + bd->m_a2soi.orgninput + nsb_nin - nsb_ndr - rtx - rtxo + wdin);\n"
    "      if (nsb_ev == 0) {\n"
    "        nsb_imb0 = imb; nsb_tr0 = nsb_tr_cur; nsb_s2d0 = nsb_s2d_cur; nsb_s2ddel0 = nsb_s2ddel_cur; nsb_d2m0 = nsb_d2m_cur;\n"
    "        nsb_d2mdel0 = nsb_d2mdel_cur; nsb_dlleft0 = nsb_dl_cur; nsb_mlleft0 = nsb_ml_cur; nsb_xtopdl0 = nsb_xd_cur;\n"
    "        nsb_ltr0 = ltr; nsb_rtx0 = rtx; nsb_rtxo0 = rtxo; nsb_nin0 = nsb_nin; nsb_ndr0 = nsb_ndr; nsb_wdin0 = wdin;\n"
    "        nsb_dwd0 = (tmp_sois.wdebrisc > 0.) ? del_sois.wdebrisn : 0.0;\n"
    "        for (int il = 0; il < MAX_SOI_LAY; il++) { nsb_trl0[il] = nsb_trl_cur[il];\n"
    "          nsb_dorgn0[il] = (il < nsl) ? del_sois.orgn[il] : 0.0; nsb_davln0[il] = (il < nsl) ? del_sois.avln[il] : 0.0; }\n"
    "      }\n"
    "      ++nsb_ev; nsb_imbsum += imb; nsb_trsum += nsb_tr_cur; if (fabs(imb) > fabs(nsb_imbmax)) { nsb_imbmax = imb; }\n"
    "    }\n"
    "  } // end of 'if (this->nfeed == 1)'\n")
# ---- Integrator: soil N of y at three points (static flag, diagnostic only) ----
H = t / "include/Integrator.h"
sub(H, "  static int n_safetynet_conserve;", "  static int nsb_diag;            // VEGLEAK2 diag (stderr only, set by Cohort)\n"
    "  double nsb_yc2y = 0.0, nsb_y0 = 0.0, nsb_y1 = 0.0;   // VEGLEAK2 diag: soil N of y after c2ystate / heal+debt / adapt\n"
    "  double nsbSoilY() const { double v = y[I_WDEBRISN]; for (int il = 0; il < numsl && il < MAX_SOI_LAY; il++) { v += y[I_L_ORGN+il] + y[I_L_AVLN+il]; } return v; }\n"
    "  static int n_safetynet_conserve;")
I = t / "src/Integrator.cpp"
s = I.read_text(); i = s.index("int Integrator::n_safetynet_conserve"); I.write_text(s[:i] + "int Integrator::nsb_diag = 0;   // VEGLEAK2 diag\n" + s[i:])
sub(I, "  c2ystate_soi(y);\n  // Fix NP (v5q-negpool, F2)",
    "  c2ystate_soi(y);\n  if (nsb_diag) { nsb_yc2y = nsbSoilY(); }   // VEGLEAK2 diag\n  // Fix NP (v5q-negpool, F2)")
sub(I, "  // integration\n  report_array(y);\n  safetynet_fired = false;",
    "  // integration\n  if (nsb_diag) { nsb_y0 = nsbSoilY(); }   // VEGLEAK2 diag\n  report_array(y);\n  safetynet_fired = false;")
sub(I, "  report_array(y);\n  // after integration , save results back to 'bd';\n  y2cstate_soi(y);\n",
    "  if (nsb_diag) { nsb_y1 = nsbSoilY(); }   // VEGLEAK2 diag\n  report_array(y);\n  // after integration , save results back to 'bd';\n  y2cstate_soi(y);\n")
# ---- Cohort: flags, per-layer start values, NSBS / NSBL lines ----
K = t / "src/Cohort.cpp"
sub(K, "  if (nsb_on) { nsb_v0 = nsb_veg(); nsb_s0 = nsb_soi(); }\n",
    "  if (nsb_on) { nsb_v0 = nsb_veg(); nsb_s0 = nsb_soi(); }\n"
    "  // VEGLEAK2 diag: per-layer detail for yr-index range NSBAL_DETAIL=\"a-b\"\n"
    "  static int nsb_da = -1, nsb_db = -2;\n"
    "  static const bool nsb_dparsed = [&]() { const char *e = getenv(\"NSBAL_DETAIL\"); if (e) { sscanf(e, \"%d-%d\", &nsb_da, &nsb_db); } return true; }();\n"
    "  (void)nsb_dparsed;\n"
    "  const bool nsb_det = nsb_on && vegbgc[0].ndebt_year >= nsb_da && vegbgc[0].ndebt_year <= nsb_db;\n"
    "  double nsb_lo0[MAX_SOI_LAY] = {0.0}, nsb_la0[MAX_SOI_LAY] = {0.0}, nsb_ldz0[MAX_SOI_LAY] = {0.0}; int nsb_lt0[MAX_SOI_LAY] = {0}; const int nsb_nsl0 = cd.m_soil.numsl;\n"
    "  if (nsb_det) { for (int il = 0; il < std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY); il++) {\n"
    "      nsb_lo0[il] = bdall->m_sois.orgn[il]; nsb_la0[il] = bdall->m_sois.avln[il]; nsb_ldz0[il] = cd.m_soil.dz[il]; nsb_lt0[il] = cd.m_soil.type[il]; } }\n"
    "  soilbgc.nsb_on = nsb_on ? 1 : 0; Integrator::nsb_diag = nsb_on ? 1 : 0; double nsb_sy2c = 0.0;\n")
sub(K, "  solintegrator.updateMonthlySbgc(MAX_SOI_LAY);\n  soilbgc.afterIntegration();\n",
    "  if (nsb_on) { soilbgc.nsbReset(); }   // VEGLEAK2 diag\n"
    "  solintegrator.updateMonthlySbgc(MAX_SOI_LAY);\n"
    "  if (nsb_on) { nsb_sy2c = nsb_soi(); }   // VEGLEAK2 diag: soil N after y2cstate clamps, before afterIntegration\n"
    "  soilbgc.afterIntegration();\n")
sub(K, "            bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, solintegrator.n_debt, vdebt);\n  }\n",
    "            bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, solintegrator.n_debt, vdebt);\n"
    "    const Soil_Bgc &sb = soilbgc; const Integrator &si = solintegrator; double ltr = 0.0, rtx = 0.0, rtxo = 0.0;\n"
    "    for (int il = 0; il < std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY); il++) { rtx += bdall->m_soi2v.nextract[il]; rtxo += bdall->m_soi2v.nextract_org[il]; }\n"
    "    ltr = bdall->m_v2soi.ltrfalnall + bdall->m_v2soi.mossdeathn;\n"
    "    // NSBS yr m numsl0 numsl1 S0 Yc2y Y0 Y1 Sy2c S1 ltr ain oin alost olost rtx rtxo ev imb0 imbmean imbmax tr0 trmean s2d0 s2ddel0 d2m0 d2mdel0 dlleft0 mlleft0 xtopdl0 deepthick ltrsum0 wdin0 dwd0\n"
    "    fprintf(stderr, \"NSBS %d %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %ld %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\\n\",\n"
    "            (int)vegbgc[0].ndebt_year, currmind, nsb_nsl0, cd.m_soil.numsl, nsb_s0, si.nsb_yc2y, si.nsb_y0, si.nsb_y1, nsb_sy2c, nsb_soi(),\n"
    "            ltr, bdall->m_a2soi.avlninput, bdall->m_a2soi.orgninput, bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, rtx, rtxo,\n"
    "            sb.nsb_ev, sb.nsb_imb0, sb.nsb_ev ? sb.nsb_imbsum / sb.nsb_ev : 0.0, sb.nsb_imbmax, sb.nsb_tr0, sb.nsb_ev ? sb.nsb_trsum / sb.nsb_ev : 0.0,\n"
    "            sb.nsb_s2d0, sb.nsb_s2ddel0, sb.nsb_d2m0, sb.nsb_d2mdel0, sb.nsb_dlleft0, sb.nsb_mlleft0, sb.nsb_xtopdl0, cd.m_soil.deepthick,\n"
    "            sb.nsb_ltr0, sb.nsb_wdin0, sb.nsb_dwd0);\n"
    "    if (nsb_det) {   // NSBL yr m il type0 type dz0 dz z orgn0 avln0 orgn1 avln1 ltrfln rtlfalfrac tr_l0 dorgn0 davln0 rtnextract rtnextract_org rawc soma sompr somcr\n"
    "      for (int il = 0; il < std::min(std::max(nsb_nsl0, cd.m_soil.numsl), (int)MAX_SOI_LAY); il++) {\n"
    "        fprintf(stderr, \"NSBL %d %d %d %d %d %.6g %.6g %.6g %.9g %.9g %.9g %.9g %.9g %.6g %.9g %.9g %.9g %.9g %.9g %.6g %.6g %.6g %.6g\\n\",\n"
    "                (int)vegbgc[0].ndebt_year, currmind, il, nsb_lt0[il], cd.m_soil.type[il], nsb_ldz0[il], cd.m_soil.dz[il], cd.m_soil.z[il],\n"
    "                nsb_lo0[il], nsb_la0[il], bdall->m_sois.orgn[il], bdall->m_sois.avln[il], sb.nsbLtrfln(il), bdall->m_v2soi.rtlfalfrac[il],\n"
    "                sb.nsb_trl0[il], sb.nsb_dorgn0[il], sb.nsb_davln0[il], sb.nsbRtx(il), sb.norgExtract(il),\n"
    "                bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il]);\n"
    "      }\n"
    "    }\n"
    "  }\n")
print("diag v2 patched", t)
