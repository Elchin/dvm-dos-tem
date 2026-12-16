// bnf-input-rooted-layer: model_settings.bnf_input_layer_mode (0 = legacy, default; 1 = first rooted layer).
// The soil N input m_a2soi.avlninput (BNF soil part) goes into Soil_Bgc::tk_ninput_layer; legacy = 0 (the
// rootless moss layer in most columns). Mode 1: Cohort sets it to Soil_Bgc::bnfInputLayer(1, ...) = first
// layer with rtlfalfrac > 0 (0 if none); the integrator safety net delivers to the same layer.
// See include/ModelData.h, include/Soil_Bgc.h, docs/bnf_input_rooted_layer.md.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>
#include <limits>

namespace {
Json::Value msl(Json::Value v) { Json::Value c; c["model_settings"]["bnf_input_layer_mode"] = v; return c; }
struct BlSoil {   // soil column for one Soil_Bgc::deltastate() call (cf. test_bnf_v5q BnfSoil)
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  explicit BlSoil(int n) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.n_rootless_fix = 2;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    cd.m_soil.numsl = n; cd.m_soil.deepthick = 0.1; sb.totdzliq = 0.0;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < n;
      cd.m_soil.type[i] = (i == 0) ? 0 : 3; cd.m_soil.dz[i] = 0.1; cd.m_soil.z[i] = z; z += 0.1;
      sb.tmp_sois.rawc[i] = 100; sb.tmp_sois.soma[i] = 50; sb.tmp_sois.sompr[i] = 200; sb.tmp_sois.somcr[i] = 300;
      sb.tmp_sois.orgn[i] = 20; sb.tmp_sois.avln[i] = 1; bd.m_sois.avln[i] = on ? 0.5 : 0.0;
      sb.del_soi2a.rhrawc[i] = 3.0; sb.del_soi2a.rhsoma[i] = 0.5; sb.del_soi2a.rhsompr[i] = 0.1; sb.del_soi2a.rhsomcr[i] = 0.01;
      sb.ltrflc[i] = on ? 2.0 : 0.0; sb.ltrfln[i] = on ? 0.1 : 0.0;
      sb.rtnextract[i] = (on && i > 0) ? 0.02 : 0.0;
      sb.del_soi2soi.netnmin[i] = on ? 0.05 : 0.0;
      bd.m_v2soi.rtlfalfrac[i] = (on && i > 0) ? 1.0 / (n - 1) : 0.0;   // moss layer 0 rootless
      ed.m_sois.liq[i] = 10.0;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; sb.del_soi2a.rhwdeb = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0; sb.del_soi2l.avlnlost = 0; ed.m_sois.draindepth = 0;
  }
  double dN() { double s = 0; for (int i = 0; i < cd.m_soil.numsl; ++i) s += sb.del_sois.orgn[i] + sb.del_sois.avln[i]; return s; }
  double expected() { double s = 0; for (int i = 0; i < cd.m_soil.numsl; ++i) s += sb.ltrfln[i] - sb.rtnextract[i]; return s; }
};
}

TEST_SUITE("bnf_layer") {

TEST_CASE("bnf_input_layer_mode default 0: ModelData(), ModelData(Json) without the key, Soil_Bgc") {
  ModelData md; CHECK(md.bnf_input_layer_mode == 0);
  Json::Value c; c["model_settings"]["svp_ice_fix"] = 0; ModelData mj(c); CHECK(mj.bnf_input_layer_mode == 0);
  Soil_Bgc sb; CHECK(sb.bnf_input_layer_mode == 0); CHECK(sb.tk_ninput_layer == 0);
}

TEST_CASE("bnf_input_layer_mode validation: integers 0/1 only, anything else FATAL") {
  CHECK(ModelData(msl(0)).bnf_input_layer_mode == 0);
  CHECK(ModelData(msl(1)).bnf_input_layer_mode == 1);
  for (Json::Value bad : {Json::Value(2), Json::Value(-1), Json::Value(0.5), Json::Value(true),
                          Json::Value("1"), Json::Value(Json::nullValue)}) {
    CAPTURE(bad.toStyledString());
    CHECK(ut::exit_status_of([bad] { ModelData m(msl(bad)); }) == EXIT_FAILURE);
  }
}

TEST_CASE("bnfInputLayer: mode 0 -> 0; mode 1 -> first rooted layer < numsl; none -> 0; NaN/negative rootless") {
  double r[MAX_SOI_LAY] = {0.0};
  r[2] = 0.4; r[3] = 0.6;
  CHECK(Soil_Bgc::bnfInputLayer(0, 6, r) == 0);
  CHECK(Soil_Bgc::bnfInputLayer(1, 6, r) == 2);
  CHECK(Soil_Bgc::bnfInputLayer(1, 2, r) == 0);           // rooted layers beyond numsl -> fallback 0
  double z[MAX_SOI_LAY] = {0.0};
  CHECK(Soil_Bgc::bnfInputLayer(1, 6, z) == 0);           // nothing rooted -> legacy layer 0
  z[0] = std::numeric_limits<double>::quiet_NaN(); z[1] = -0.1; z[4] = 1e-12;
  CHECK(Soil_Bgc::bnfInputLayer(1, 6, z) == 4);
  double t[MAX_SOI_LAY] = {0.0}; t[0] = 0.2; t[1] = 0.8;
  CHECK(Soil_Bgc::bnfInputLayer(1, 6, t) == 0);           // rooted top layer -> same as legacy
  CHECK(Soil_Bgc::bnfInputLayer(1, 1000, r) == 2);        // numsl clipped to MAX_SOI_LAY
}

TEST_CASE("deltastate: legacy puts avlninput in layer 0; mode-1 layer gets it instead; column N conserved") {
  const double in = 0.07;
  BlSoil base(4); base.sb.deltastate();                    // no input
  BlSoil leg(4);  leg.bd.m_a2soi.avlninput = in; leg.sb.deltastate();
  BlSoil m1(4);   m1.bd.m_a2soi.avlninput = in;
  m1.sb.bnf_input_layer_mode = 1;
  m1.sb.tk_ninput_layer = Soil_Bgc::bnfInputLayer(1, m1.cd.m_soil.numsl, m1.bd.m_v2soi.rtlfalfrac);
  REQUIRE(m1.sb.tk_ninput_layer == 1);
  m1.sb.deltastate();
  CHECK(leg.sb.del_sois.avln[0] - base.sb.del_sois.avln[0] == doctest::Approx(in).epsilon(1e-12));
  CHECK(m1.sb.del_sois.avln[0] == base.sb.del_sois.avln[0]);
  CHECK(m1.sb.del_sois.avln[1] - base.sb.del_sois.avln[1] == doctest::Approx(in).epsilon(1e-12));
  for (int i = 2; i < 4; ++i) { CHECK(m1.sb.del_sois.avln[i] == base.sb.del_sois.avln[i]); }
  CHECK(leg.dN() == doctest::Approx(leg.expected() + in).epsilon(1e-12));
  CHECK(m1.dN()  == doctest::Approx(m1.expected() + in).epsilon(1e-12));
  // mode 1 with the fallback layer 0 is bit-identical to legacy
  BlSoil fb(4); fb.bd.m_a2soi.avlninput = in; fb.sb.bnf_input_layer_mode = 1; fb.sb.tk_ninput_layer = 0;
  fb.sb.deltastate();
  for (int i = 0; i < 4; ++i) { CHECK(fb.sb.del_sois.avln[i] == leg.sb.del_sois.avln[i]); CHECK(fb.sb.del_sois.orgn[i] == leg.sb.del_sois.orgn[i]); }
}

TEST_CASE("safety net: legacy delivers the remaining input to layer 0; mode 1 to tk_ninput_layer") {
  for (int mode = 0; mode <= 1; ++mode) {
    CAPTURE(mode);
    CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb; Integrator ig;
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    ig.setBgcData(&bd); ig.setSoil_Bgc(&sb);
    cd.m_soil.numsl = 3;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      cd.m_soil.type[i] = 3; sb.ltrflc[i] = 0.; sb.ltrfln[i] = 0.; sb.rtnextract[i] = 0.; bd.m_v2soi.rtlfalfrac[i] = 0.;
    }
    bd.m_v2soi.rtlfalfrac[1] = 1.0;   // top layer rootless
    sb.d2wdebrisc = 0.; sb.d2wdebrisn = 0.; bd.m_a2soi.orgninput = 0.; bd.m_a2soi.avlninput = 0.08;
    sb.nfeed = 1; sb.n_rootless_fix = 2; sb.bnfp.scheme = 1;
    sb.bnf_input_layer_mode = mode;
    sb.tk_ninput_layer = Soil_Bgc::bnfInputLayer(mode, cd.m_soil.numsl, bd.m_v2soi.rtlfalfrac);
    for (int i = 0; i < NUMEQ; ++i) ig.y[i] = 0.f;
    ig.bh_t0 = 0.25f;
    ig.applySoilSafetyNet();
    CHECK(ig.safetynet_n == doctest::Approx(0.06));
    if (mode == 0) { CHECK(ig.y[Integrator::I_L_AVLN] == doctest::Approx(0.06)); CHECK(ig.y[Integrator::I_L_AVLN + 1] == 0.f); }
    else           { CHECK(ig.y[Integrator::I_L_AVLN] == 0.f); CHECK(ig.y[Integrator::I_L_AVLN + 1] == doctest::Approx(0.06)); }
  }
}

TEST_CASE("safety net: legacy mode ignores tk_ninput_layer (RTS-only routing unchanged)") {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb; Integrator ig;
  sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
  ig.setBgcData(&bd); ig.setSoil_Bgc(&sb);
  cd.m_soil.numsl = 3;
  for (int i = 0; i < MAX_SOI_LAY; ++i) {
    cd.m_soil.type[i] = 3; sb.ltrflc[i] = 0.; sb.ltrfln[i] = 0.; sb.rtnextract[i] = 0.; bd.m_v2soi.rtlfalfrac[i] = 0.;
  }
  bd.m_v2soi.rtlfalfrac[1] = 1.0;
  sb.d2wdebrisc = 0.; sb.d2wdebrisn = 0.; bd.m_a2soi.orgninput = 0.; bd.m_a2soi.avlninput = 0.08;
  sb.nfeed = 1; sb.n_rootless_fix = 2; sb.bnfp.scheme = 1; sb.tk_ninput_layer = 1;   // as an RTS regrow sets it
  for (int i = 0; i < NUMEQ; ++i) ig.y[i] = 0.f;
  ig.bh_t0 = 0.25f;
  ig.applySoilSafetyNet();
  CHECK(ig.y[Integrator::I_L_AVLN] == doctest::Approx(0.06));
  CHECK(ig.y[Integrator::I_L_AVLN + 1] == 0.f);
}

} // TEST_SUITE bnf_layer

// ---- generalised routing: bnf_rootzone_frac f, moss_avln_transfer_k k (2026-12-16 extension) ----
namespace {
Json::Value ms2(const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; }
Json::Value ms3(const char* k, Json::Value v, const char* k2, Json::Value v2) { Json::Value c; c["model_settings"][k] = v; c["model_settings"][k2] = v2; return c; }
}
TEST_SUITE("bnf_layer_general") {

TEST_CASE("bnf_rootzone_frac / moss_avln_transfer_k default 0; validation; f>0 with mode 1 FATAL") {
  ModelData md; CHECK(md.bnf_rootzone_frac == 0.0); CHECK(md.moss_avln_transfer_k == 0.0);
  ModelData mj(ms2("svp_ice_fix", 0)); CHECK(mj.bnf_rootzone_frac == 0.0); CHECK(mj.moss_avln_transfer_k == 0.0);
  Soil_Bgc sb; CHECK(sb.bnf_rootzone_frac == 0.0); CHECK(sb.bnf_rz_frac_eff == 0.0); CHECK(sb.moss_avln_transfer_k == 0.0);
  CHECK(ModelData(ms2("bnf_rootzone_frac", 0.5)).bnf_rootzone_frac == 0.5);
  CHECK(ModelData(ms2("bnf_rootzone_frac", 1)).bnf_rootzone_frac == 1.0);
  CHECK(ModelData(ms2("moss_avln_transfer_k", 0.2)).moss_avln_transfer_k == 0.2);
  CHECK(ModelData(ms2("moss_avln_transfer_k", 5)).moss_avln_transfer_k == 5.0);
  for (Json::Value bad : {Json::Value(-0.1), Json::Value(1.01), Json::Value(true), Json::Value("0.5"), Json::Value(Json::nullValue), Json::Value(1e300)}) {
    CAPTURE(bad.toStyledString());
    CHECK(ut::exit_status_of([bad] { ModelData m(ms2("bnf_rootzone_frac", bad)); }) == EXIT_FAILURE);
  }
  for (Json::Value bad : {Json::Value(-0.01), Json::Value(5.01), Json::Value(true), Json::Value("1"), Json::Value(Json::nullValue)}) {
    CAPTURE(bad.toStyledString());
    CHECK(ut::exit_status_of([bad] { ModelData m(ms2("moss_avln_transfer_k", bad)); }) == EXIT_FAILURE);
  }
  CHECK(ut::exit_status_of([] { ModelData m(ms3("bnf_rootzone_frac", 0.5, "bnf_input_layer_mode", 1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms3("bnf_rootzone_frac", 0.0, "bnf_input_layer_mode", 1)); }) == 0);
}

TEST_CASE("bnfInputSplit: f 0 / nothing rooted -> all into klayer; f>0 by root weight; conserves") {
  double r[MAX_SOI_LAY] = {0.0}, o[MAX_SOI_LAY];
  r[1] = 0.25; r[2] = 0.75;
  CHECK(Soil_Bgc::bnfInputSplit(5, 0.1, 0, 0.0, r, o) == 0.0); CHECK(o[0] == 0.1); CHECK(o[1] == 0.0);
  const double rz = Soil_Bgc::bnfInputSplit(5, 0.1, 0, 0.6, r, o);
  CHECK(rz == doctest::Approx(0.06)); CHECK(o[0] == doctest::Approx(0.04)); CHECK(o[1] == doctest::Approx(0.015)); CHECK(o[2] == doctest::Approx(0.045));
  CHECK(Soil_Bgc::bnfInputSplit(5, 0.1, 0, 1.0, r, o) == doctest::Approx(0.1)); CHECK(std::fabs(o[0]) < 1e-18);
  double z[MAX_SOI_LAY] = {0.0};
  CHECK(Soil_Bgc::bnfInputSplit(5, 0.1, 0, 0.6, z, o) == 0.0); CHECK(o[0] == 0.1);
  unsigned s = 12345u; auto rnd = [&s]() { s = s * 1103515245u + 12345u; return ((s >> 8) & 0xFFFF) / 65535.0; };
  for (int t = 0; t < 500; ++t) {
    const int n = 2 + (int)(rnd() * 20); double w[MAX_SOI_LAY] = {0.0};
    for (int i = 0; i < n; ++i) w[i] = (rnd() < 0.4) ? 0.0 : rnd();
    const double in = rnd() * 0.05, f = rnd(); const int k = (int)(rnd() * n);
    Soil_Bgc::bnfInputSplit(n, in, k, f, w, o);
    double sm = 0; for (int i = 0; i < n; ++i) { sm += o[i]; CHECK(o[i] >= 0.0); }
    CHECK(sm == doctest::Approx(in).epsilon(1e-12));
  }
}

TEST_CASE("mossTransferLayers: off / frozen / nothing rooted -> 0; rate; exact conservation") {
  double r[MAX_SOI_LAY] = {0.0}, d[MAX_SOI_LAY];
  r[1] = 0.5; r[3] = 0.5;
  CHECK(Soil_Bgc::mossTransferLayers(5, 1.6, 0.0, 0.0, r, d) == 0.0);
  CHECK(Soil_Bgc::mossTransferLayers(5, 1.6, 1.0, 0.2, r, d) == 0.0);    // fully frozen moss layer holds its N
  double z[MAX_SOI_LAY] = {0.0}; z[0] = 1.0;                               // rooted only in layer 0 -> no receiver
  CHECK(Soil_Bgc::mossTransferLayers(5, 1.6, 0.0, 0.2, z, d) == 0.0);
  const double m = Soil_Bgc::mossTransferLayers(5, 1.6, 0.25, 0.2, r, d);
  CHECK(m == doctest::Approx(1.6 * (1.0 - std::exp(-0.2 / 12.0)) * 0.75));
  CHECK(d[0] == -m); CHECK(d[1] == doctest::Approx(0.5 * m)); CHECK(d[2] == 0.0); CHECK(d[3] == doctest::Approx(0.5 * m));
  unsigned s = 777u; auto rnd = [&s]() { s = s * 1103515245u + 12345u; return ((s >> 8) & 0xFFFF) / 65535.0; };
  for (int t = 0; t < 500; ++t) {
    const int n = 2 + (int)(rnd() * 20); double w[MAX_SOI_LAY] = {0.0};
    for (int i = 0; i < n; ++i) w[i] = (rnd() < 0.4) ? 0.0 : rnd();
    const double a0 = rnd() * 3.0, k = rnd() * 5.0, ff = rnd();
    const double mv = Soil_Bgc::mossTransferLayers(n, a0, ff, k, w, d);
    double sm = 0; for (int i = 0; i < n; ++i) sm += d[i];
    CHECK(std::fabs(sm) <= 1e-15 * (1.0 + a0)); CHECK(mv <= a0); CHECK(mv >= 0.0);
  }
  Soil_Bgc sb; sb.mossAvlnTransfer(); CHECK(sb.mosstr_month == 0.0); CHECK(sb.mosstr_cum == 0.0);   // k = 0: returns at once
}

TEST_CASE("deltastate: f_eff 0 bit-identical to legacy; f 0.5 splits input, column N conserved") {
  const double in = 0.07;
  BlSoil leg(4); leg.bd.m_a2soi.avlninput = in; leg.sb.deltastate();
  BlSoil z(4); z.bd.m_a2soi.avlninput = in; z.sb.bnf_rootzone_frac = 0.5; z.sb.bnf_rz_frac_eff = 0.0; z.sb.deltastate();
  for (int i = 0; i < 4; ++i) { CHECK(z.sb.del_sois.avln[i] == leg.sb.del_sois.avln[i]); CHECK(z.sb.del_sois.orgn[i] == leg.sb.del_sois.orgn[i]); }
  BlSoil base(4); base.sb.deltastate();
  BlSoil h(4); h.bd.m_a2soi.avlninput = in; h.sb.bnf_rz_frac_eff = 0.5; h.sb.deltastate();
  CHECK(h.sb.del_sois.avln[0] - base.sb.del_sois.avln[0] == doctest::Approx(0.5 * in).epsilon(1e-12));
  for (int i = 1; i < 4; ++i) CHECK(h.sb.del_sois.avln[i] - base.sb.del_sois.avln[i] == doctest::Approx(0.5 * in / 3.0).epsilon(1e-12));
  CHECK(h.dN() == doctest::Approx(h.expected() + in).epsilon(1e-12));
}

TEST_CASE("safety net with f_eff 0.5: remaining input split like deltastate") {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb; Integrator ig;
  sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
  ig.setBgcData(&bd); ig.setSoil_Bgc(&sb);
  cd.m_soil.numsl = 3;
  for (int i = 0; i < MAX_SOI_LAY; ++i) { cd.m_soil.type[i] = 3; sb.ltrflc[i] = 0.; sb.ltrfln[i] = 0.; sb.rtnextract[i] = 0.; bd.m_v2soi.rtlfalfrac[i] = 0.; }
  bd.m_v2soi.rtlfalfrac[1] = 0.5; bd.m_v2soi.rtlfalfrac[2] = 0.5;
  sb.d2wdebrisc = 0.; sb.d2wdebrisn = 0.; bd.m_a2soi.orgninput = 0.; bd.m_a2soi.avlninput = 0.08;
  sb.nfeed = 1; sb.n_rootless_fix = 2; sb.bnfp.scheme = 1; sb.bnf_rz_frac_eff = 0.5;
  for (int i = 0; i < NUMEQ; ++i) ig.y[i] = 0.f;
  ig.bh_t0 = 0.25f;
  ig.applySoilSafetyNet();
  CHECK(ig.safetynet_n == doctest::Approx(0.06));
  CHECK(ig.y[Integrator::I_L_AVLN] == doctest::Approx(0.03));
  CHECK(ig.y[Integrator::I_L_AVLN + 1] == doctest::Approx(0.015));
  CHECK(ig.y[Integrator::I_L_AVLN + 2] == doctest::Approx(0.015));
}

} // TEST_SUITE bnf_layer_general
