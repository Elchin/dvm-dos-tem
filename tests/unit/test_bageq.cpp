// BAGEQ (section 80): model_settings.bageq_diag (0 = off, default; 1 = per-layer gross / immobilisation / net N mineralisation CSV, output only).
// Checks: default and validation of the key; when off nothing is written and nothing changes; when on the model outputs are bit-identical to off
// and the recorded split reproduces Soil_Bgc::getNetmin exactly (gross - immob = net), including the rescale and ts <= 0 cases; accumulator algebra.
// See include/BagEq.h.
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/BagEq.h"
#include <json/json.h>
#include <cmath>
#include <cstring>

namespace {
Json::Value bmsg(Json::Value v) { Json::Value c; c["model_settings"]["bageq_diag"] = v; return c; }
struct BqSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n;
  BqSoil(int nl = 6, double extract = 0.002, double avln = 0.4) : n(nl) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = 2;
    sb.thawfrac_decomp = 1; sb.thawfrac_moist_mode = 0; sb.nimmob_thawshare = 0;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0; sb.bgcpar.nmincnsoil = 1.0; sb.calpar.micbnup = 0.5; sb.decay = 0.47;
    sb.bgcpar.rhq10 = 2.0; sb.bgcpar.rhmoistfrozen = 0.05;
    sb.bgcpar.moistmin = 0.0; sb.bgcpar.moistopt = 0.5; sb.bgcpar.moistmax = 1.0;
    cd.m_soil.numsl = nl; cd.m_soil.deepthick = 0.1;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < nl;
      int t = (i == 0) ? 1 : (i <= 2 ? 2 : 3);
      double dz = (i <= 2) ? 0.05 : 0.1;
      cd.m_soil.type[i] = t; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
      sb.tmp_sois.rawc[i] = 100 + 3 * i; sb.tmp_sois.soma[i] = 50 + i; sb.tmp_sois.sompr[i] = 200 - 5 * i; sb.tmp_sois.somcr[i] = 300 + 7 * i;
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? avln : 0.0; bd.m_sois.avln[i] = on ? avln : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? extract : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
      bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ts[i] = 2.0; ed.m_sois.frozenfrac[i] = 0.0; ed.m_soid.sws[i] = 0.4;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0.01; sb.del_soi2l.avlnlost = 0;
    ed.m_sois.draindepth = 0.25; ed.m_soi2l.qdrain = 30.0; ed.m_soi2l.qover = 5.0;
    ed.y_soid.ald = 1.0; cd.d2m_ald_prevyr = 0.0;
    sb.totdzliq = 0; sb.totdzavln = 0;
    for (int i = 0; i < nl; i++) {
      double f = 0;
      if (cd.m_soil.z[i] + cd.m_soil.dz[i] <= ed.m_sois.draindepth) f = 1;
      else if (cd.m_soil.z[i] < ed.m_sois.draindepth) f = (ed.m_sois.draindepth - cd.m_soil.z[i]) / cd.m_soil.dz[i];
      else break;
      sb.totdzliq += ed.m_sois.liq[i] * f; sb.totdzavln += bd.m_sois.avln[i] * f;
    }
  }
  BqSoil& lay(int i, double ts, double ff, double sws) { ed.m_sois.ts[i] = ts; ed.m_sois.frozenfrac[i] = ff; ed.m_soid.sws[i] = sws; return *this; }
  BqSoil& step() { sb.deltac(); sb.deltan(); sb.deltastate(); return *this; }
};
void bq_off() { bageq::on = 0; }
}

TEST_SUITE("bageq") {

TEST_CASE("default 0 and validation: integers 0/1 only, anything else FATAL") {
  bq_off();
  ModelData md; CHECK(bageq::on == 0);
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; ModelData mj(c); CHECK(bageq::on == 0);
  ModelData m1(bmsg(1)); CHECK(bageq::on == 1);
  ModelData m0(bmsg(0)); CHECK(bageq::on == 0);
  CHECK(ut::exit_status_of([] { ModelData m(bmsg(2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(bmsg(-1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(bmsg(0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(bmsg(true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(bmsg("1")); }) == EXIT_FAILURE);
  bq_off();
}

TEST_CASE("off: deltan does not touch the diagnostic arrays") {
  bq_off();
  for (int q = 0; q < bageq::NQ; q++) for (int l = 0; l < bageq::NL; l++) bageq::cur[q][l] = 123.0;
  BqSoil s; s.step();
  for (int q = 0; q < bageq::NQ; q++) for (int l = 0; l < bageq::NL; l++) CHECK(bageq::cur[q][l] == 123.0);
}

TEST_CASE("on vs off: net mineralisation and every state/flux delta are bit-identical (also with the rescale triggered)") {
  for (double extract : {0.002, 5.0}) {
    CAPTURE(extract);
    BqSoil a(6, extract, 0.4), b(6, extract, 0.4);
    for (BqSoil* s : {&a, &b}) s->lay(2, -0.003, 0.5, 0.2).lay(3, -0.003, 0.75, 0.1).lay(4, 1.0, 0.0, 0.3).lay(5, -3.0, 1.0, 0.05);
    bq_off(); a.step();
    bageq::on = 1; b.step(); bq_off();
    for (int i = 0; i < 6; i++) {
      CHECK(std::memcmp(&a.sb.del_soi2soi.netnmin[i], &b.sb.del_soi2soi.netnmin[i], sizeof(double)) == 0);
      CHECK(std::memcmp(&a.sb.del_soi2soi.nimmob[i], &b.sb.del_soi2soi.nimmob[i], sizeof(double)) == 0);
      CHECK(std::memcmp(&a.sb.del_sois.orgn[i], &b.sb.del_sois.orgn[i], sizeof(double)) == 0);
      CHECK(std::memcmp(&a.sb.del_sois.avln[i], &b.sb.del_sois.avln[i], sizeof(double)) == 0);
      CHECK(std::memcmp(&a.sb.del_soi2a.rhsoma[i], &b.sb.del_soi2a.rhsoma[i], sizeof(double)) == 0);
    }
    CHECK(std::memcmp(&a.sb.del_soi2l.avlnlost, &b.sb.del_soi2l.avlnlost, sizeof(double)) == 0);
  }
}

TEST_CASE("on: gross - immobilisation = net as getNetmin returns it, both signs, plain split, ts <= 0 and empty layers") {
  BqSoil s(6, 0.002, 0.4);
  s.lay(1, 2.0, 0.0, 0.4).lay(2, -0.003, 0.5, 0.2).lay(3, -3.0, 1.0, 0.05).lay(4, 1.0, 0.0, 0.3);
  // layer 5: strongly immobilising (large avln, low orgn); layer 1: mineralising
  s.sb.tmp_sois.orgn[5] = 0.5; s.sb.tmp_sois.avln[5] = 50.0; s.bd.m_sois.avln[5] = 50.0; s.ed.m_sois.ts[5] = 3.0;
  bageq::on = 1; s.step(); bq_off();
  bool saw_pos = false, saw_neg = false, saw_zero = false;
  for (int i = 0; i < 6; i++) {
    CAPTURE(i);
    const double g = bageq::cur[bageq::GROSS_EFF][i], im = bageq::cur[bageq::IMMOB_EFF][i], nr = bageq::cur[bageq::NET_RAW][i];
    CHECK(g - im == doctest::Approx(nr).epsilon(1e-12));
    {   // net_raw is exactly what getNetmin returns for the same inputs (the rescale of deltan() acts afterwards, see the next test case)
      const double cc = s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i];
      const double tsg = (s.sb.tfd_thawshare[i] > 0.0) ? 1.0 : s.ed.m_sois.ts[i];
      CHECK(nr == s.sb.getNetmin(s.sb.del_soi2soi.nimmob[i], cc, s.sb.tmp_sois.orgn[i], bageq::cur[bageq::RH_USED][i], 1.0, 0.47, 0.5, tsg));
    }
    const double c = s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i];
    const double rh = bageq::cur[bageq::RH_USED][i];
    if (s.ed.m_sois.ts[i] > 0.0 || s.sb.tfd_thawshare[i] > 0.0) {
      CHECK(bageq::cur[bageq::GROSS_PLAIN][i] == doctest::Approx(s.sb.tmp_sois.orgn[i] / c * rh).epsilon(1e-12));
      CHECK(bageq::cur[bageq::IMMOB_PLAIN][i] == doctest::Approx(0.5 * s.sb.del_soi2soi.nimmob[i] * 0.47 * rh).epsilon(1e-12));
    }
    if (nr > 0) saw_pos = true; else if (nr < 0) saw_neg = true; else saw_zero = true;
    CHECK(bageq::cur[bageq::GROSS_EFF][i] >= 0.0); CHECK(bageq::cur[bageq::IMMOB_EFF][i] >= 0.0);
  }
  CHECK(saw_pos); CHECK(saw_neg);
  CHECK(bageq::cur[bageq::GROSS_EFF][5] < bageq::cur[bageq::IMMOB_EFF][5]);   // immobilising layer
  for (int i = 6; i < bageq::NL; i++) for (int q = 0; q < bageq::NQ; q++) CHECK(bageq::cur[q][i] == 0.0);   // layers not in the column
  (void)saw_zero;
}

TEST_CASE("on: the AVLN-budget rescale changes net_post's source (netnmin) but not the pre-rescale split; gross - immob stays = net_raw") {
  BqSoil s(6, 8.0, 0.02);   // extraction far above the available N: deltan rescales the net
  bageq::on = 1; s.step(); bq_off();
  double raw = 0, post = 0;
  for (int i = 0; i < 6; i++) {
    CHECK(bageq::cur[bageq::GROSS_EFF][i] - bageq::cur[bageq::IMMOB_EFF][i] == doctest::Approx(bageq::cur[bageq::NET_RAW][i]).epsilon(1e-12));
    raw += bageq::cur[bageq::NET_RAW][i]; post += s.sb.del_soi2soi.netnmin[i];
  }
  CHECK(post != raw);   // the rescale was applied and is visible as net_post - net_raw
}

TEST_CASE("accumulator: stage save, accepted-step combination with the RKF45 weights, snapshot/restore, reset, finish") {
  bageq::zero(bageq::acc);
  double net[bageq::NL]; for (int l = 0; l < bageq::NL; l++) net[l] = 0.1 * l;
  for (int k = 0; k < 5; k++) {
    for (int q = 0; q < bageq::NQ; q++) for (int l = 0; l < bageq::NL; l++) bageq::cur[q][l] = (k + 1) * (q + 1) + 0.01 * l;
    bageq::save_stage(k, net, 4);
  }
  const double w1 = Integrator::a1, w3 = Integrator::a3, w4 = Integrator::a4, w5 = Integrator::a5;
  CHECK(w1 + w3 + w4 + w5 == doctest::Approx(1.0).epsilon(1e-6));   // a consistent set of weights for a unit step
  bageq::accept(0.25, w1, w3, w4, w5);
  for (int q = 0; q < bageq::NQ; q++) for (int l = 0; l < 6; l++) {
    const double sq = (q == bageq::NET_POST) ? ((l < 4) ? net[l] : 0.0) : 0.0;
    const double s0 = (q == bageq::NET_POST) ? sq : 1 * (q + 1) + 0.01 * l, s2 = (q == bageq::NET_POST) ? sq : 3 * (q + 1) + 0.01 * l,
                 s3 = (q == bageq::NET_POST) ? sq : 4 * (q + 1) + 0.01 * l, s4 = (q == bageq::NET_POST) ? sq : 5 * (q + 1) + 0.01 * l;
    CHECK(bageq::acc[q][l] == doctest::Approx(0.25 * (w1 * s0 + w3 * s2 + w4 * s3 + w5 * s4)).epsilon(1e-12));
  }
  bageq::snapshot(); const double keep = bageq::acc[2][3];
  bageq::accept(0.5, w1, w3, w4, w5); CHECK(bageq::acc[2][3] > keep);
  bageq::restore(); CHECK(bageq::acc[2][3] == keep);
  bageq::finish(1); CHECK(bageq::last[2][3] == keep); CHECK(bageq::last_blackhole == 1);
  bageq::reset(); CHECK(bageq::acc[2][3] == 0.0); CHECK(bageq::last[2][3] == keep);
  bageq::finish(0); CHECK(bageq::last_blackhole == 0);
}

}
