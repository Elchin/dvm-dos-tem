// NIMMOB_THAWSHARE (section 71): model_settings.nimmob_thawshare (0 = legacy, default, bit-identical;
// 1 = getNimmob uses the thawed-part moisture scalar of the thawfrac_decomp decomposition (knmoist of
// sws_th, no extra factor); 2 = nimmob x layer thawed share; 1 and 2 require thawfrac_decomp = 1).
// See include/ModelData.h and include/Soil_Bgc.h. Refs: Koven et al. 2013, doi:10.5194/bg-10-7109-2013;
// Lawrence et al. 2019 (CLM5), doi:10.1029/2018MS001583. The scalar choice itself: no published source.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
Json::Value nmsg(Json::Value v, Json::Value tfd = 1) {
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = tfd; c["model_settings"]["nimmob_thawshare"] = v; return c;
}
struct NtSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n;
  NtSoil(int mode, int nl = 6) : n(nl) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = 2;
    sb.thawfrac_decomp = 1; sb.thawfrac_moist_mode = 0; sb.nimmob_thawshare = mode;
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
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? 0.002 : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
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
  NtSoil& lay(int i, double ts, double ff, double sws) { ed.m_sois.ts[i] = ts; ed.m_sois.frozenfrac[i] = ff; ed.m_soid.sws[i] = sws; return *this; }
  NtSoil& step() { sb.deltac(); sb.deltan(); sb.deltastate(); return *this; }
  double sum_dn() const { double s = 0; for (int i = 0; i < n; ++i) s += sb.del_sois.orgn[i] + sb.del_sois.avln[i]; return s; }
  double sum_netnmin() const { double s = 0; for (int i = 0; i < n; ++i) s += sb.del_soi2soi.netnmin[i]; return s; }
};
}

TEST_SUITE("nimmob_thawshare_v5q") {

TEST_CASE("default 0: ModelData(), ModelData(Json) without the key, Soil_Bgc") {
  ModelData md; CHECK(md.nimmob_thawshare == 0);
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; ModelData mj(c); CHECK(mj.nimmob_thawshare == 0);
  Soil_Bgc sb; CHECK(sb.nimmob_thawshare == 0);
}

TEST_CASE("validation: integers 0/1/2 only; 1 and 2 require thawfrac_decomp 1; anything else FATAL") {
  CHECK(ModelData(nmsg(0)).nimmob_thawshare == 0);
  CHECK(ModelData(nmsg(0, 0)).nimmob_thawshare == 0);
  CHECK(ModelData(nmsg(1)).nimmob_thawshare == 1);
  CHECK(ModelData(nmsg(2)).nimmob_thawshare == 2);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(1, 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(2, 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(-1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg(true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(nmsg("1")); }) == EXIT_FAILURE);
}

TEST_CASE("helpers: mode 0 and 2 return the legacy knmoist; mode 1 only for 0 < f < 1; scale = share for mode 2 only") {
  for (double s : {0.05, 0.3, 0.9}) for (double f : {0.0, 0.2, 0.5, 1.0}) {
    CAPTURE(s); CAPTURE(f);
    CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 0, 0) == 0.123);
    CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 2, 0) == 0.123);
    if (f == 0.0 || f == 1.0) { CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 1, 0) == 0.123); CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 1, 1) == 0.123); }
    else {
      CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 1, 0) == std::pow(fmin(1.0, s / f), 3.0));
      CHECK(Soil_Bgc::nimmobKsoil(0.123, s, f, 1, 1) == std::pow(s, 3.0));
    }
  }
  CHECK(Soil_Bgc::nimmobScale(0.7, 0) == 1.0); CHECK(Soil_Bgc::nimmobScale(0.7, 1) == 1.0); CHECK(Soil_Bgc::nimmobScale(0.7, 2) == 0.7);
}

TEST_CASE("deltan: partly thawed layers change in mode 1 and 2 as specified; f = 1 and f = 0 layers are unchanged; N is conserved") {
  NtSoil a(0), b(1), c(2);
  for (NtSoil* s : {&a, &b, &c}) s->lay(2, -0.003, 0.5, 0.2).lay(3, -0.003, 0.75, 0.1).lay(4, 1.0, 0.0, 0.3).lay(5, -3.0, 1.0, 0.05);
  a.step(); b.step(); c.step();
  const double kn2 = 1.0;
  for (int i : {2, 3}) {
    CAPTURE(i);
    const double f = 1.0 - a.ed.m_sois.frozenfrac[i];
    const double nb = a.sb.getNimmob(20.0, a.sb.tmp_sois.rawc[i] + a.sb.tmp_sois.soma[i] + a.sb.tmp_sois.sompr[i] + a.sb.tmp_sois.somcr[i],
                                      a.sb.tmp_sois.orgn[i], a.sb.tmp_sois.avln[i], std::pow(fmin(1.0, a.ed.m_soid.sws[i] / f), 3.0), kn2);
    CHECK(b.sb.del_soi2soi.nimmob[i] == doctest::Approx(nb).epsilon(1e-12));                       // mode 1: thawed-part scalar
    CHECK(c.sb.del_soi2soi.nimmob[i] == doctest::Approx(a.sb.del_soi2soi.nimmob[i] * a.sb.tfd_thawshare[i]).epsilon(1e-12));   // mode 2
    CHECK(c.sb.tfd_thawshare[i] > 0.0); CHECK(c.sb.tfd_thawshare[i] < 1.0);
  }
  for (int i : {4, 5, 0, 1}) {   // f = 1 (ts > 0), f = 0 with thawshare 0, and layers not touched
    CAPTURE(i);
    CHECK(b.sb.del_soi2soi.nimmob[i] == a.sb.del_soi2soi.nimmob[i]);
    CHECK(b.sb.del_soi2soi.netnmin[i] == a.sb.del_soi2soi.netnmin[i]);
  }
  CHECK(c.sb.del_soi2soi.nimmob[4] == a.sb.del_soi2soi.nimmob[4]);   // thawshare 1 at f = 1
  CHECK(c.sb.del_soi2soi.netnmin[4] == a.sb.del_soi2soi.netnmin[4]);
  // netnmin differs where nimmob differs, but the total N (orgn + avln, all layers) is conserved identically
  for (int i : {2, 3}) {   // netnmin carries -micbnup*nimmob*decay: it must move with nimmob (mode 1 and 2) and with the sign the nimmob change implies
    CHECK(b.sb.del_soi2soi.netnmin[i] != a.sb.del_soi2soi.netnmin[i]); CHECK(b.sb.del_soi2soi.netnmin[i] > a.sb.del_soi2soi.netnmin[i]);   // mode 1: less nimmob here -> higher net min
    CHECK(c.sb.del_soi2soi.netnmin[i] != a.sb.del_soi2soi.netnmin[i]); CHECK(c.sb.del_soi2soi.netnmin[i] > a.sb.del_soi2soi.netnmin[i]);
  }
  CHECK(b.sum_netnmin() != a.sum_netnmin());
  CHECK(b.sum_dn() == doctest::Approx(a.sum_dn()).epsilon(1e-12));
  CHECK(c.sum_dn() == doctest::Approx(a.sum_dn()).epsilon(1e-12));
}

TEST_CASE("mode 0 equals a Soil_Bgc that never heard of the switch (all layers, all outputs, bitwise)") {
  NtSoil a(0), z(0);
  for (NtSoil* s : {&a, &z}) s->lay(2, -0.003, 0.5, 0.2).lay(3, 0.5, 0.2, 0.1).lay(4, 1.0, 0.0, 0.3);
  a.sb.nimmob_thawshare = 0; a.step(); z.step();
  for (int i = 0; i < 6; ++i) {
    CHECK(a.sb.del_soi2soi.nimmob[i] == z.sb.del_soi2soi.nimmob[i]);
    CHECK(a.sb.del_soi2soi.netnmin[i] == z.sb.del_soi2soi.netnmin[i]);
    CHECK(a.sb.del_sois.orgn[i] == z.sb.del_sois.orgn[i]);
    CHECK(a.sb.del_sois.avln[i] == z.sb.del_sois.avln[i]);
  }
}

}
