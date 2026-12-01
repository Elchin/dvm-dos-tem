// NLSPLIT (section 91): default-off output-only monthly overland / drainage split of the AVLN leaching (include/NLeachSplit.h; hooks in Integrator,
// writer in Cohort, parse in ModelData). Tests: parse / reset / validation, stage bookkeeping, RKF45-weighted accumulation, forced-step roll-back,
// n_leach_fix 0 booking, and the parts as deltan computes them (over + drain = avlnlost of the evaluation; factors move only their part).
#include "doctest.h"
#include "test_helpers.h"
#include "NLeachSplit.h"
#include "FnlossSplit.h"
#include <json/json.h>
#include <cmath>

TEST_SUITE("nleach_split_s91") {

TEST_CASE("parse: key absent / 0 -> off (resets), 1 -> on; invalid values FATAL") {
  nlsplit::on = 1;
  { Json::Value c; ModelData m(c); CHECK(nlsplit::on == 0); }
  { Json::Value c; c["model_settings"]["nleach_split_out"] = 1; ModelData m(c); CHECK(nlsplit::on == 1); }
  { Json::Value c; c["model_settings"]["nleach_split_out"] = 0; ModelData m(c); CHECK(nlsplit::on == 0); }
  for (Json::Value bad : {Json::Value(2), Json::Value(-1), Json::Value(0.5), Json::Value(true), Json::Value("1")}) {
    CHECK(ut::exit_status_of([&] { Json::Value c; c["model_settings"]["nleach_split_out"] = bad; ModelData m(c); }) == EXIT_FAILURE);
  }
  nlsplit::on = 0;
}

TEST_CASE("accumulation uses the RKF45 weights of the accepted steps; forced-step roll-back restores the snapshot; finish publishes") {
  nlsplit::reset();
  const double o[5] = {1, 2, 3, 4, 5}, dr[5] = {10, 20, 30, 40, 50};
  for (int k = 0; k < 5; k++) nlsplit::save_stage(k, o[k], dr[k], 1, o[k] + dr[k]);
  const double w1 = 0.1, w3 = 0.2, w4 = 0.3, w5 = 0.4;
  nlsplit::accept(0.5, w1, w3, w4, w5);
  CHECK(nlsplit::acc[0] == doctest::Approx(0.5 * (0.1 * 1 + 0.2 * 3 + 0.3 * 4 + 0.4 * 5)));
  CHECK(nlsplit::acc[1] == doctest::Approx(0.5 * (0.1 * 10 + 0.2 * 30 + 0.3 * 40 + 0.4 * 50)));
  nlsplit::snapshot(); const double a0 = nlsplit::acc[0], a1 = nlsplit::acc[1];
  nlsplit::accept(0.25, w1, w3, w4, w5); CHECK(nlsplit::acc[0] > a0);
  nlsplit::restore(); CHECK(nlsplit::acc[0] == a0); CHECK(nlsplit::acc[1] == a1);
  nlsplit::finish(1); CHECK(nlsplit::last[0] == a0); CHECK(nlsplit::last[1] == a1); CHECK(nlsplit::last_blackhole == 1);
  nlsplit::reset(); CHECK(nlsplit::acc[0] == 0.0); CHECK(nlsplit::last[0] == a0);   // last kept until the next finish
  // constant rates over a month of total length 1 with weights summing to 1: integral = rate
  for (int k = 0; k < 5; k++) nlsplit::save_stage(k, 0.3, 0.7, 1, 1.0);
  for (int s = 0; s < 4; s++) nlsplit::accept(0.25, 0.25, 0.25, 0.25, 0.25);
  CHECK(nlsplit::acc[0] == doctest::Approx(0.3)); CHECK(nlsplit::acc[1] == doctest::Approx(0.7));
}

TEST_CASE("n_leach_fix 0: everything booked as drainage (the legacy code has no split)") {
  nlsplit::save_stage(2, 0.4, 0.6, 0, 1.25); CHECK(nlsplit::stage[2][0] == 0.0); CHECK(nlsplit::stage[2][1] == 1.25);
  nlsplit::save_stage(2, 0.4, 0.6, 1, 1.0);  CHECK(nlsplit::stage[2][0] == 0.4); CHECK(nlsplit::stage[2][1] == 0.6);
}

TEST_CASE("the parts the hooks read: over + drain = avlnlost of the evaluation; T4 factors move only their own part") {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
  sb.nfeed = 1; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = 2; sb.thawfrac_decomp = 1;
  sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2; sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0;
  sb.bgcpar.nmincnsoil = 1.0; sb.calpar.micbnup = 0.5; sb.decay = 0.47; sb.bgcpar.rhq10 = 2.0; sb.bgcpar.rhmoistfrozen = 0.05;
  sb.bgcpar.moistmin = 0.0; sb.bgcpar.moistopt = 0.5; sb.bgcpar.moistmax = 1.0;
  cd.m_soil.numsl = 4; cd.m_soil.deepthick = 0.1; double z = 0;
  for (int i = 0; i < MAX_SOI_LAY; i++) {
    const bool on = i < 4; cd.m_soil.type[i] = (i == 0) ? 0 : (on ? 2 : 3); cd.m_soil.dz[i] = 0.05; cd.m_soil.z[i] = z; z += 0.05;
    sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
    sb.tmp_sois.rawc[i] = 100; sb.tmp_sois.soma[i] = 50; sb.tmp_sois.sompr[i] = 200; sb.tmp_sois.somcr[i] = 300; sb.tmp_sois.orgn[i] = 20;
    sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = sb.tmp_sois.avln[i]; sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = 0; bd.m_soi2v.nextract[i] = 0;
    bd.m_v2soi.rtlfalfrac[i] = (on && i > 0) ? 0.3 : 0.0; bd.m_soid.knmoist[i] = 0.5;
    ed.m_sois.liq[i] = on ? 20 : 0; ed.m_sois.ice[i] = 0; ed.m_sois.ts[i] = 2; ed.m_sois.frozenfrac[i] = 0; ed.m_soid.sws[i] = 0.4;
  }
  sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0;
  ed.m_sois.draindepth = 0.2; ed.m_soi2l.qdrain = 3.0; ed.m_soi2l.qover = 5.0; ed.m_soi2l.qinfl = 40; ed.y_soid.ald = 1.0; cd.d2m_ald_prevyr = 0;
  sb.totdzliq = 80; sb.totdzavln = 1.6;
  auto ev = [&](double fo, double fd2) { fnls::over = fo; fnls::drain = fd2; sb.deltac(); sb.deltan(); sb.deltastate(); fnls::over = 1.0; fnls::drain = 1.0; };
  ev(1.0, 1.0); const double o1 = sb.leach_over, d1 = sb.leach_drain;
  CHECK(o1 + d1 == doctest::Approx(sb.del_soi2l.avlnlost).epsilon(1e-14));
  CHECK(o1 == doctest::Approx(0.4 / 20 * 0.1 * 5).epsilon(1e-12));
  ev(2.0, 1.0); CHECK(sb.leach_over == doctest::Approx(2 * o1).epsilon(1e-12)); CHECK(sb.leach_drain == doctest::Approx(d1).epsilon(1e-12));
  ev(1.0, 0.0); CHECK(sb.leach_drain == 0.0); CHECK(sb.leach_over == doctest::Approx(o1).epsilon(1e-12));
}

}
