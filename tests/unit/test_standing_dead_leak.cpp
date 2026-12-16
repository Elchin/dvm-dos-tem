// TIPMIP standing-dead leak fix (model_settings.standing_dead_leak_fix, 0 = legacy default) and the yearly
// fire flux outputs (BURNVEG2AIRN and the other per-year burn fluxes summed over the 12 monthly records).
// Elchin 2026-12-16. See docs/tipmip_standing_dead_leak_fire_n.md. Pure mass-bookkeeping fixes: no published source.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
Json::Value sdm(const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; }

// One PFT for Vegetation_Bgc::prepareIntegration() (as FbVeg in test_fire_balance.cpp), standing dead set.
struct SdVeg {
  CohortData cd; BgcData bd; EnvData ed; Vegetation_Bgc vb;
  SdVeg(int fix, double deadc, double deadc0, int mthsdist, int bookkeep = 0, double cn = 50.0) {
    vb.ipft = 0; vb.setCohortData(&cd); vb.setBgcData(&bd); vb.setEnvData(&ed);
    vb.standing_dead_leak_fix = fix; vb.fire_c_bookkeep_fix = bookkeep;
    ed.m_l2a.pet = 60.0; ed.m_l2a.eet = 30.0; ed.m_atms.co2 = 400.0; ed.m_atms.ta = 12.0;
    ed.m_a2l.par = 120.0; ed.m_soid.rtdpthawpct = 1.0;
    cd.m_veg.ifwoody[0] = 1; cd.m_veg.ifdeciwoody[0] = 0; cd.m_veg.ifperenial[0] = 1;
    cd.m_vegd.fleaf[0] = 1.0; cd.m_vegd.ffoliage[0] = 1.0; cd.m_vegd.maxleafc[0] = 50.0;
    cd.mthsdist = mthsdist; bd.m_vegs.deadc = deadc; bd.m_vegs.deadc0 = deadc0;
    bd.m_vegs.deadn = deadc / cn; bd.m_vegs.deadn0 = deadc0 / cn;
    bd.m_v2soi.d2wdebrisc = 0.0; bd.m_v2soi.d2wdebrisn = 0.0;
    vb.bgcpar.tmin = -1; vb.bgcpar.tmax = 30; vb.bgcpar.toptmin = 10; vb.bgcpar.toptmax = 20;
    vb.bgcpar.ki = 75; vb.bgcpar.kc = 400; vb.bgcpar.raq10a0 = 2.35665; vb.bgcpar.raq10a1 = -0.053077;
    vb.bgcpar.raq10a2 = 0.00229; vb.bgcpar.raq10a3 = -0.0000412;
    vb.calpar.cmax = 300; vb.calpar.frg = 0.2;
    for (int i = 0; i < NUM_PFT_PART; ++i) {
      vb.bgcpar.cpart[i] = (i == I_leaf) ? 0.5 : 0.25; vb.calpar.kra = -8.06e-05;
      vb.calpar.krb[i] = -6.0; bd.m_vegs.c[i] = 10.0; vb.tmp_vegs.c[i] = 10.0;
    }
  }
  // one month: fall computed in prepareIntegration; returns {C, N} moved to woody debris; then month counter
  std::pair<double, double> month() {
    const double c0 = bd.m_vegs.deadc, n0 = bd.m_vegs.deadn;
    vb.prepareIntegration(true);   // nfeed on (prepareIntegration sets nfeed from its argument)
    const double fc = bd.m_v2soi.d2wdebrisc, fn = bd.m_v2soi.d2wdebrisn;
    // never more than the pool held at the start of the month (fix on); pool + fall conserved
    if (vb.standing_dead_leak_fix == 1) {
      CHECK(fc <= std::fmax(c0, 0.0) + 1e-15); CHECK(fn <= std::fmax(n0, 0.0) + 1e-15);
      CHECK(fc >= 0.0); CHECK(fn >= 0.0);
      CHECK(bd.m_vegs.deadc + fc == doctest::Approx(c0).epsilon(1e-14));
      CHECK(bd.m_vegs.deadn + fn == doctest::Approx(n0).epsilon(1e-14));
    }
    cd.mthsdist++;
    return {fc, fn};
  }
};

// Soil column for one Soil_Bgc::deltastate() call (as FbSoil in test_fire_balance.cpp).
struct SdSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  explicit SdSoil(int fix, int n = 3) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.standing_dead_leak_fix = fix;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    cd.m_soil.numsl = n; cd.m_soil.deepthick = 0.1; sb.totdzliq = 0.0;
    cd.fri = 0; cd.yrsdist = 3;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < n;
      cd.m_soil.type[i] = 3; cd.m_soil.dz[i] = 0.1; cd.m_soil.z[i] = z; z += 0.1;
      sb.tmp_sois.rawc[i] = 100; sb.tmp_sois.soma[i] = 50; sb.tmp_sois.sompr[i] = 200; sb.tmp_sois.somcr[i] = 300;
      sb.tmp_sois.orgn[i] = 20; sb.tmp_sois.avln[i] = 1; bd.m_sois.avln[i] = on ? 0.5 : 0.0;
      sb.del_soi2a.rhrawc[i] = 3.0; sb.del_soi2a.rhsoma[i] = 0.5; sb.del_soi2a.rhsompr[i] = 0.1; sb.del_soi2a.rhsomcr[i] = 0.01;
      sb.ltrflc[i] = on ? 2.0 : 0.0; sb.ltrfln[i] = on ? 0.1 : 0.0; sb.rtnextract[i] = on ? 0.02 : 0.0;
      sb.del_soi2soi.netnmin[i] = on ? 0.05 : 0.0; bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0;
      ed.m_sois.liq[i] = 10.0;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; sb.del_soi2a.rhwdeb = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0; sb.del_soi2l.avlnlost = 0; ed.m_sois.draindepth = 0;
  }
};
}

TEST_SUITE("standing_dead_leak") {

TEST_CASE("standing_dead_leak_fix: default 0 everywhere; integers 0/1 only, anything else FATAL") {
  ModelData md; CHECK(md.standing_dead_leak_fix == 0);
  ModelData mj(sdm("fire", 1)); CHECK(mj.standing_dead_leak_fix == 0);
  Vegetation_Bgc vb; CHECK(vb.standing_dead_leak_fix == 0);
  Soil_Bgc sb; CHECK(sb.standing_dead_leak_fix == 0);
  const char* k = "standing_dead_leak_fix";
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, 0)); }) == 0);
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, 1)); }) == 0);
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, -1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, 0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([k] { ModelData m(sdm(k, "1")); }) == EXIT_FAILURE);
  CHECK(ModelData(sdm(k, 1)).standing_dead_leak_fix == 1);
}

TEST_CASE("legacy leak reproduced: after the 108-month window the last fall keeps flowing (C and N created)") {
  const double d0 = 72.0;                       // DEADC right after the fire (= deadc0), C:N 50
  SdVeg v(0, d0, d0, 0);
  double fc = 0.0, fn = 0.0, ac = 0.0, an = 0.0;
  for (int m = 0; m < 108; ++m) { auto f = v.month(); fc += f.first; fn += f.second; }
  for (int m = 108; m < 168; ++m) { auto f = v.month(); ac += f.first; an += f.second; }
  CHECK(fc == doctest::Approx(d0).epsilon(1e-9));
  CHECK(v.bd.m_vegs.deadc == 0.0);
  // 60 more months at the last rate although the pool is empty: the W2 "exit 3" signature
  CHECK(ac == doctest::Approx(60.0 * d0 / 108.0).epsilon(1e-9));
  CHECK(an == doctest::Approx(60.0 * d0 / 50.0 / 108.0).epsilon(1e-9));
}

TEST_CASE("fix 1: no transfer beyond the pool; DEADC/DEADN + woody-debris input conserved; zero after the window") {
  const double d0 = 72.0;
  SdVeg leg(0, d0, d0, 0), fix(1, d0, d0, 0);
  double fc = 0.0, fn = 0.0, ac = 0.0, an = 0.0;
  for (int m = 0; m < 108; ++m) {
    auto a = leg.month(); auto b = fix.month();
    CHECK(b.first == a.first); CHECK(b.second == a.second);       // identical amounts inside the window
    CHECK(fix.bd.m_vegs.deadc == leg.bd.m_vegs.deadc);
    fc += b.first; fn += b.second;
  }
  for (int m = 108; m < 168; ++m) { auto b = fix.month(); ac += b.first; an += b.second; }
  CHECK(fc + ac + fix.bd.m_vegs.deadc == doctest::Approx(d0).epsilon(1e-12));             // C conserved
  CHECK(fn + an + fix.bd.m_vegs.deadn == doctest::Approx(d0 / 50.0).epsilon(1e-12));      // N conserved
  CHECK(fix.bd.m_vegs.deadc == 0.0); CHECK(fix.bd.m_vegs.deadn == 0.0);
  CHECK(ac < 1e-9); CHECK(an < 1e-9);
  CHECK(fix.bd.m_v2soi.d2wdebrisc == 0.0); CHECK(fix.bd.m_v2soi.d2wdebrisn == 0.0);
}

TEST_CASE("fix 1: pool smaller than the scheduled fall falls once, then nothing (legacy agrees here)") {
  SdVeg fix(1, 1.0, 72.0, 10);                 // schedule 72/108 = 0.667 g per month, only 1 g left
  auto a = fix.month(); CHECK(a.first == doctest::Approx(72.0 / 108.0).epsilon(1e-14));
  auto b = fix.month(); CHECK(b.first == doctest::Approx(1.0 - 72.0 / 108.0).epsilon(1e-12));
  CHECK(fix.bd.m_vegs.deadc == 0.0);
  for (int m = 0; m < 200; ++m) { auto c = fix.month(); CHECK(c.first == 0.0); CHECK(c.second == 0.0); }
  SdVeg leg(0, 1.0, 72.0, 10);
  leg.month(); leg.month(); double after = 0.0;
  for (int m = 0; m < 200; ++m) after += leg.month().first;
  // legacy is also leak-free here: inside the window it caps the fall at the (empty) pool every month, so the
  // value it leaves in m_v2soi after month 108 is 0. The leak needs DEADC > 0 in the last window month (the
  // normal case, previous test).
  CHECK(after == 0.0);
}

TEST_CASE("fix 1 at the end of the window: the remainder falls to woody debris (legacy deletes it)") {
  SdVeg late(1, 5.0, 3.0, 130), lateleg(0, 5.0, 3.0, 130);
  auto a = late.month(); CHECK(a.first == 5.0); CHECK(a.second == doctest::Approx(0.1).epsilon(1e-14));
  CHECK(late.bd.m_vegs.deadc == 0.0); CHECK(late.bd.m_vegs.deadn == 0.0);
  auto b = lateleg.month(); CHECK(b.first == 0.0); CHECK(lateleg.bd.m_vegs.deadc == 0.0);   // 5 g vanish
  // no fire ever (deadc0 = 0, empty pool): nothing moves either way
  SdVeg none(1, 0.0, 0.0, 400); auto c = none.month(); CHECK(c.first == 0.0); CHECK(c.second == 0.0);
}

TEST_CASE("fix 1 with fire_c_bookkeep_fix 1: the bookkeeping branch is used unchanged") {
  SdVeg a(1, 72.0, 72.0, 0, 1), b(0, 72.0, 72.0, 0, 1);
  for (int m = 0; m < 150; ++m) {
    auto x = a.month(); auto y = b.month();
    CHECK(x.first == y.first); CHECK(x.second == y.second);
  }
}

TEST_CASE("DWD side: with fix 1 the N fall enters WDEBRISN also when WDEBRISC is 0 (legacy drops it)") {
  SdSoil leg(0), fix(1);
  for (SdSoil* s : {&leg, &fix}) { s->sb.d2wdebrisc = 0.6; s->sb.d2wdebrisn = 0.012; s->sb.deltastate(); }
  CHECK(leg.sb.del_sois.wdebrisc == doctest::Approx(0.6).epsilon(1e-14));
  CHECK(fix.sb.del_sois.wdebrisc == doctest::Approx(0.6).epsilon(1e-14));
  CHECK(leg.sb.del_sois.wdebrisn == 0.0);
  CHECK(fix.sb.del_sois.wdebrisn == doctest::Approx(0.012).epsilon(1e-14));
  // with DWD present both paths are the same
  SdSoil l2(0), f2(1);
  for (SdSoil* s : {&l2, &f2}) {
    s->sb.tmp_sois.wdebrisc = 30.0; s->sb.tmp_sois.wdebrisn = 0.6; s->sb.del_soi2a.rhwdeb = 0.3;
    s->sb.d2wdebrisc = 0.6; s->sb.d2wdebrisn = 0.012; s->sb.deltastate();
  }
  CHECK(f2.sb.del_sois.wdebrisn == l2.sb.del_sois.wdebrisn);
  CHECK(f2.sb.del_sois.wdebrisn == doctest::Approx(0.012 - 0.3 * 0.6 / 30.0).epsilon(1e-14));
}

TEST_CASE("yearly fire fluxes: the sum of the monthly records; the cleared current-month record is always 0") {
  // Cohort's monthly cycle: year_fd[m] = *fd; fd->clear(). A fire in July (month 6).
  FirData fd; FirData year_fd[12];
  for (int m = 0; m < 12; ++m) {
    fd.clear();
    if (m == 6) {
      fd.fire_v2a.orgc = 410.0; fd.fire_v2a.orgn = 7.25;
      fd.fire_v2dead.vegC = 220.0; fd.fire_v2dead.strN = 1.5;
      fd.fire_v2soi.abvc = 12.0; fd.fire_v2soi.abvn = 0.4; fd.fire_v2soi.blwc = 95.0; fd.fire_v2soi.blwn = 1.1;
      fd.fire_soi2a.orgn = 3.0; fd.fire_soid.rolb = 0.35;
    }
    year_fd[m] = fd; fd.clear();
  }
  // legacy yearly source (cohort.fd at the end of December): 0 even in a fire year
  CHECK(fd.fire_v2a.orgn == 0.0); CHECK(fd.fire_v2dead.strN == 0.0); CHECK(fd.fire_v2soi.blwn == 0.0);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2a.orgn; }) == 7.25);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2dead.vegC; }) == 220.0);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2dead.strN; }) == 1.5);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2soi.abvc; }) == 12.0);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2soi.abvn; }) == 0.4);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2soi.blwc; }) == 95.0);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2soi.blwn; }) == 1.1);
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_soid.rolb; }) == 0.35);
  // same order and value as the existing yearly BURNVEG2AIRC loop
  double airc = 0.0; for (int im = 0; im < 12; im++) airc += year_fd[im].fire_v2a.orgc;
  CHECK(fire_year_sum(year_fd, [](const FirData& f) { return f.fire_v2a.orgc; }) == airc);
  // no fire: all 0
  FirData nf[12]; for (int m = 0; m < 12; ++m) nf[m].clear();
  CHECK(fire_year_sum(nf, [](const FirData& f) { return f.fire_v2a.orgn; }) == 0.0);
}

}
