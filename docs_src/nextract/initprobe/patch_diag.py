import re, sys
from pathlib import Path
W = Path.home() / "tem-dev/nextract/wt"
def sub1(f, old, new, count_ok=1):
    p = W / f; s = p.read_text(); assert s.count(old) == count_ok, (f, old[:60], s.count(old)); p.write_text(s.replace(old, new, 1)); print("patched", f)
# ModelData.h
sub1("include/ModelData.h", "  int n_extract_limiter, soil_giveup_retry, soil_giveup_diag;\n",
 "  int n_extract_limiter, soil_giveup_retry, soil_giveup_diag;\n"
 "  // DIAGP0 (section 69): model_settings.diag_layer_nstate (0 = off, default; 1 = per-layer N-state CSV\n"
 "  // <output_dir>/diag_layer_nstate.csv for the eq stage, window by env DIAG_LN_Y0 / DIAG_LN_Y1). Output only:\n"
 "  // reads model state after the monthly Bgc step, changes nothing. Integers 0/1 only, else FATAL.\n"
 "  int diag_layer_nstate;\n")
# ModelData.cpp parse + default
sub1("src/ModelData.cpp", "  soil_giveup_diag  = controldata[\"model_settings\"].get(\"soil_giveup_diag\", 0).asInt();\n",
 "  soil_giveup_diag  = controldata[\"model_settings\"].get(\"soil_giveup_diag\", 0).asInt();\n"
 "  {  // DIAGP0 (section 69): output-only per-layer N-state diagnostic\n"
 "    Json::Value dl = controldata[\"model_settings\"].get(\"diag_layer_nstate\", 0);\n"
 "    if (!bnf::valid_int(dl, 0, 1)) {\n"
 "      std::cerr << \"FATAL: model_settings.diag_layer_nstate must be 0 (off) or 1 (per-layer N-state CSV, output only)\" << std::endl;\n"
 "      exit(EXIT_FAILURE);\n"
 "    }\n"
 "    diag_layer_nstate = dl.asInt();\n"
 "  }\n")
sub1("src/ModelData.cpp", "  n_extract_limiter = 0; soil_giveup_retry = 0; soil_giveup_diag = 0;",
 "  diag_layer_nstate = 0; // DIAGP0 (off)\n  n_extract_limiter = 0; soil_giveup_retry = 0; soil_giveup_diag = 0;")
# Soil_Bgc.h getter
sub1("include/Soil_Bgc.h", "  double tfd_thawshare[MAX_SOI_LAY] = {0};",
 "  double diag_decay() const { return decay; }   // DIAGP0 (section 69): read-only access for the layer N-state CSV\n  double tfd_thawshare[MAX_SOI_LAY] = {0};")
# Cohort.h
sub1("include/Cohort.h", "  void updateMonthly_Dsb(const int & yrcnt, const int & currmind, std::string stage);\n",
 "  void updateMonthly_Dsb(const int & yrcnt, const int & currmind, std::string stage);\n"
 "  // DIAGP0 (section 69): output-only per-layer N-state CSV (model_settings.diag_layer_nstate 1)\n"
 "  void diagLayerNstate(const int & yrcnt, const int & currmind, const std::string & stage);\n")
# Cohort.cpp call
sub1("src/Cohort.cpp", "    BOOST_LOG_SEV(glg, debug) << \"RIGHT AFTER updateMonthly_Bgc()\" << ground.layer_report_string(\"depth CN\");\n",
 "    BOOST_LOG_SEV(glg, debug) << \"RIGHT AFTER updateMonthly_Bgc()\" << ground.layer_report_string(\"depth CN\");\n"
 "    if (md->diag_layer_nstate == 1) { diagLayerNstate(yrcnt, currmind, stage); }   // DIAGP0 (output only)\n")
# definition
fn = r'''
// DIAGP0 (section 69): per-layer N-state diagnostic, output only (model_settings.diag_layer_nstate 1; eq stage; years by env
// DIAG_LN_Y0..DIAG_LN_Y1). Called after the monthly Bgc step; reads state, changes nothing. NETNMIN, NIMMOB and the RH terms are the
// monthly integrator values; term1 = ORGN/C and term2 = micbnup*nimmob*decay are the two terms of Soil_Bgc::getNetmin (nmin sign =
// sign(term1 - term2*...)), decay is the current Soil_Bgc value. N is one ORGN pool per layer (no separate raw/soma/sompr/somcr N).
void Cohort::diagLayerNstate(const int & yrcnt, const int & currmind, const std::string & stage) {
  if (stage != "eq") { return; }
  static const long y0 = getenv("DIAG_LN_Y0") ? atol(getenv("DIAG_LN_Y0")) : 0;
  static const long y1 = getenv("DIAG_LN_Y1") ? atol(getenv("DIAG_LN_Y1")) : 1000000000L;
  if (yrcnt < y0 || yrcnt > y1) { return; }
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(md->output_dir) / "diag_layer_nstate.csv").string().c_str(), std::ios::app);
    fo << "yr,m,il,type,z,dz,numsl,mossthick,ts,liq,ice,sws,froot,knmoist,thawshare,rh_raw,rh_soma,rh_sompr,rh_somcr,rawc,soma,sompr,somcr,orgn,avln,"
          "netnmin,nimmob,term1_orgn_over_c,term2_micb_nimmob_decay,decay,micbnup,nmincnsoil,kdrawc,kdsoma,kdsompr,kdsomcr,ltrfcn_q_mean,ltrfcn_q_n,nextract,nextract_org\n";
  }
  const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
  for (int il = 0; il < nl; il++) {
    double fr = 0.0, nex = 0.0, nexo = 0.0;
    for (int ip = 0; ip < NUM_PFT; ip++) {
      fr += cd.m_soil.frootfrac[il][ip];
      if (cd.m_veg.vegcov[ip] > 0.) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; }
    }
    const double c = bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
    const double t1 = (c > 0.0) ? bdall->m_sois.orgn[il] / c : 0.0;
    const double t2 = soilbgc.calpar.micbnup * bdall->m_soi2soi.nimmob[il] * soilbgc.diag_decay();
    double qm = 0.0; const int qn = (int)bdall->prvltrfcnque[il].size();
    for (int i = 0; i < qn; i++) { qm += bdall->prvltrfcnque[il][i] / qn; }
    char b[1500];
    snprintf(b, sizeof(b), "%d,%d,%d,%d,%.5f,%.5f,%d,%.5f,%.5f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.9g,%.9g\n",
             yrcnt, currmind, il, cd.m_soil.type[il], cd.m_soil.z[il], cd.m_soil.dz[il], cd.m_soil.numsl, cd.m_soil.mossthick,
             edall->m_sois.ts[il], edall->m_sois.liq[il], edall->m_sois.ice[il], edall->m_soid.sws[il], fr, bdall->m_soid.knmoist[il],
             soilbgc.tfd_thawshare[il], bdall->m_soi2a.rhrawc[il], bdall->m_soi2a.rhsoma[il], bdall->m_soi2a.rhsompr[il], bdall->m_soi2a.rhsomcr[il],
             bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il], bdall->m_sois.orgn[il], bdall->m_sois.avln[il],
             bdall->m_soi2soi.netnmin[il], bdall->m_soi2soi.nimmob[il], t1, t2, soilbgc.diag_decay(), soilbgc.calpar.micbnup, soilbgc.bgcpar.nmincnsoil,
             soilbgc.bgcpar.kdrawc[il], soilbgc.bgcpar.kdsoma[il], soilbgc.bgcpar.kdsompr[il], soilbgc.bgcpar.kdsomcr[il], qm, qn, nex, nexo);
    fo << b;
  }
  fo.flush();
}
'''
p = W / "src/Cohort.cpp"; s = p.read_text(); assert "diagLayerNstate(const int & yrcnt" not in s.split("void Cohort::updateMonthly_Dsb")[0]; p.write_text(s.rstrip("\n") + "\n" + fn); print("appended def")
