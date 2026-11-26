// NLOSS: dissolved organic N (DON) leaching from soil organic N, model_settings.n_don_leach
// (0 = off, default, bit-identical) and n_don_sol (>= 0). See include/ModelData.h, include/Soil_Bgc.h.
// Refs: Perakis & Hedin 2002, doi:10.1038/415416a; Hedin et al. 1995, doi:10.2307/1941208;
//   Neff et al. 2003, doi:10.1890/1540-9295(2003)001[0205:BITCDO]2.0.CO;2. n_don_sol: no published source.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
struct Col {
  int n = 4; double z[MAX_SOI_LAY], dz[MAX_SOI_LAY], liq[MAX_SOI_LAY], orgn[MAX_SOI_LAY], don[MAX_SOI_LAY];
  Col() { double zz = 0; for (int i = 0; i < MAX_SOI_LAY; ++i) { dz[i] = 0.1; z[i] = zz; zz += 0.1; liq[i] = 20; orgn[i] = 100 + 10 * i; don[i] = -1; } }
};
struct DonSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n;
  DonSoil(int n_) : n(n_) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2;
    sb.n_leach_curn_fix = 1;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0; sb.bgcpar.nmincnsoil = 1.0; sb.calpar.micbnup = 0.5;
    sb.decay = 0.0;
    cd.m_soil.numsl = n; cd.m_soil.deepthick = 0.1;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < n;
      cd.m_soil.type[i] = 3; cd.m_soil.dz[i] = 0.1; cd.m_soil.z[i] = z; z += 0.1;
      sb.tmp_sois.rawc[i] = 100; sb.tmp_sois.soma[i] = 50; sb.tmp_sois.sompr[i] = 200; sb.tmp_sois.somcr[i] = 300;
      sb.tmp_sois.orgn[i] = 20; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.del_soi2a.rhrawc[i] = 3.0; sb.del_soi2a.rhsoma[i] = 0.5; sb.del_soi2a.rhsompr[i] = 0.1; sb.del_soi2a.rhsomcr[i] = 0.01;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? 0.002 : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
      bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ts[i] = -1.0;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; sb.del_soi2a.rhwdeb = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0.01; sb.del_soi2l.avlnlost = 0;
    ed.m_sois.draindepth = 0.25;
    ed.m_soi2l.qdrain = 30.0; ed.m_soi2l.qover = 5.0;
    totals();
  }
  void totals() {   // as Soil_Bgc::prepareIntegration() (month-start AVLN)
    sb.totdzliq = 0; sb.totdzavln = 0;
    for (int i = 0; i < cd.m_soil.numsl; i++) {
      double f = 0;
      if (cd.m_soil.z[i] + cd.m_soil.dz[i] <= ed.m_sois.draindepth) f = 1;
      else if (cd.m_soil.z[i] < ed.m_sois.draindepth) f = (ed.m_sois.draindepth - cd.m_soil.z[i]) / cd.m_soil.dz[i];
      else break;
      sb.totdzliq += fmax(0., ed.m_sois.liq[i]) * f; sb.totdzavln += fmax(0., bd.m_sois.avln[i]) * f;
    }
  }
  void step() { sb.deltan(); sb.deltastate(); }
};
Json::Value dcfg(Json::Value a, Json::Value b) { Json::Value c; c["model_settings"]["n_don_leach"] = a; c["model_settings"]["n_don_sol"] = b; return c; }
}

TEST_CASE("NLOSS donLayers: zero when sol = 0 or no water flux; output array cleared") {
  Col c;
  CHECK(Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, 0.25, 30, 5, 0.0, c.don) == 0.0);
  for (int i = 0; i < c.n; ++i) CHECK(c.don[i] == 0.0);
  CHECK(Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, 0.25, 0, 0, 1e-5, c.don) == 0.0);
}

TEST_CASE("NLOSS donLayers: concentration x flux, drainage zone with partial layer, overland to layer 0") {
  Col c; const double sol = 1e-5, qd = 30, qo = 5, dd = 0.25;   // zone: layers 0,1 full, layer 2 half
  const double so = 100 + 110 + 0.5 * 120, sl = 20 + 20 + 0.5 * 20;
  const double t = Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, dd, qd, qo, sol, c.don);
  const double drain = sol * so / sl * qd, over = sol * 100 / 20 * qo;
  CHECK(t == doctest::Approx(drain + over).epsilon(1e-14));
  CHECK(c.don[0] == doctest::Approx(drain * 100 / so + over).epsilon(1e-14));
  CHECK(c.don[1] == doctest::Approx(drain * 110 / so).epsilon(1e-14));
  CHECK(c.don[2] == doctest::Approx(drain * 60 / so).epsilon(1e-14));
  CHECK(c.don[3] == 0.0);
  double s = 0; for (int i = 0; i < c.n; ++i) s += c.don[i];
  CHECK(s == doctest::Approx(t).epsilon(1e-14));
  // linear in sol
  const double t2 = Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, dd, qd, qo, 2 * sol, c.don);
  CHECK(t2 == doctest::Approx(2 * t).epsilon(1e-14));
}

TEST_CASE("NLOSS donLayers: vanishes with the ORGN state; negative ORGN and dry layers never feed it") {
  Col c; for (int i = 0; i < c.n; ++i) c.orgn[i] = 0;
  CHECK(Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, 0.25, 30, 5, 1e-5, c.don) == 0.0);
  c.orgn[0] = -3; c.orgn[1] = 50;
  Soil_Bgc::donLayers(c.n, c.z, c.dz, c.liq, c.orgn, 0.25, 30, 5, 1e-5, c.don);
  CHECK(c.don[0] == 0.0); CHECK(c.don[1] > 0.0);
  Col d; for (int i = 0; i < d.n; ++i) d.liq[i] = 0;
  CHECK(Soil_Bgc::donLayers(d.n, d.z, d.dz, d.liq, d.orgn, 0.25, 30, 5, 1e-5, d.don) == 0.0);
}

TEST_CASE("NLOSS ModelData: n_don_leach / n_don_sol defaults and validation") {
  ModelData md0; CHECK(md0.n_don_leach == 0); CHECK(md0.n_don_sol == 0.0);
  Json::Value e; e["model_settings"]["fire"] = 0;
  CHECK(ModelData(e).n_don_leach == 0); CHECK(ModelData(e).n_don_sol == 0.0);
  ModelData md(dcfg(1, 2.5e-6)); CHECK(md.n_don_leach == 1); CHECK(md.n_don_sol == doctest::Approx(2.5e-6));
  CHECK(ut::exit_status_of([] { ModelData m(dcfg(2, 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(dcfg(-1, 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(dcfg(0.5, 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(dcfg(1, -1e-6)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(dcfg(1, "x")); }) == EXIT_FAILURE);
}

TEST_CASE("NLOSS Soil_Bgc deltan/deltastate: off is unchanged; on removes exactly the booked orgnlost from ORGN only") {
  for (int bl = 0; bl < 2; ++bl) {
    DonSoil off(4), offsol(4), on(4);
    off.sb.baseline = bl; offsol.sb.baseline = bl; on.sb.baseline = bl;
    offsol.sb.n_don_sol = 3e-5;                       // sol set, switch off -> identical to default
    on.sb.n_don_leach = 1; on.sb.n_don_sol = 3e-5;
    off.step(); offsol.step(); on.step();
    double so = 0, sn = 0, s2 = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      CHECK(offsol.sb.del_sois.orgn[i] == off.sb.del_sois.orgn[i]);
      CHECK(offsol.sb.del_sois.avln[i] == off.sb.del_sois.avln[i]);
      CHECK(on.sb.del_sois.avln[i] == off.sb.del_sois.avln[i]);   // DON does not touch AVLN
      so += off.sb.del_sois.orgn[i]; sn += on.sb.del_sois.orgn[i];
    }
    CHECK(offsol.sb.del_soi2l.orgnlost == off.sb.del_soi2l.orgnlost);
    CHECK(on.sb.del_soi2l.avlnlost == off.sb.del_soi2l.avlnlost);
    double don[MAX_SOI_LAY];
    const double t = Soil_Bgc::donLayers(4, on.cd.m_soil.z, on.cd.m_soil.dz, on.ed.m_sois.liq, on.sb.tmp_sois.orgn,
                                         on.ed.m_sois.draindepth, on.ed.m_soi2l.qdrain, on.ed.m_soi2l.qover, 3e-5, don);
    CHECK(t > 0.0);
    CHECK(on.sb.del_soi2l.orgnlost == doctest::Approx(t).epsilon(1e-14));
    CHECK(so - sn == doctest::Approx(t).epsilon(1e-12));
    (void)s2;
  }
}
