// S98: gate 3 on the deep-C path (fixture copied from b85 test_deepc.cpp) + FRZRH helpers (include/FrozenGate98.h)
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/FrozenGate98.h"
#include <json/json.h>
#include <cmath>

namespace {
Json::Value msg(Json::Value v) { Json::Value c; c["model_settings"]["deep_carbon"] = v; return c; }

// Column as test_d2mgate_v5q: 0 fibric (0.05 m), 1-2 humic (0.05 m each, deepthick 0.10),
// 3.. mineral (0.10 m each; 6 layers = 0.6 m < deepc_xtopmlthick 5.2 -> all are receivers).
struct DcSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n;
  DcSoil(int dc, int gate, int nl = 9, double mdz = 0.1, int nfeed = 1) : n(nl) {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = nfeed; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = gate; sb.deep_carbon = dc; sb.n_som_move_fix = 1;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0; sb.bgcpar.nmincnsoil = 1.0; sb.calpar.micbnup = 0.5;
    cd.m_soil.numsl = nl; cd.m_soil.deepthick = 0.1;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < nl;
      int t = (i == 0) ? 1 : (i <= 2 ? 2 : 3);
      double dz = (i <= 2) ? 0.05 : mdz;
      cd.m_soil.type[i] = t; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.tmp_sois.rawc[i] = 100 + 3 * i; sb.tmp_sois.soma[i] = 50 + i; sb.tmp_sois.sompr[i] = 200 - 5 * i; sb.tmp_sois.somcr[i] = 300 + 7 * i;
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.del_soi2a.rhrawc[i] = 3.0 + 0.1 * i; sb.del_soi2a.rhsoma[i] = 0.5; sb.del_soi2a.rhsompr[i] = 0.1 + 0.01 * i; sb.del_soi2a.rhsomcr[i] = 0.01;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? 0.002 : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
      bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ts[i] = -1.0;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; sb.del_soi2a.rhwdeb = 0;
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
  DcSoil& ald(double runmax, double prev) { ed.y_soid.ald = runmax; cd.d2m_ald_prevyr = prev; return *this; }
  DcSoil& step() { sb.deltan(); sb.deltastate(); return *this; }
  double c(int i) const { return sb.del_sois.rawc[i] + sb.del_sois.soma[i] + sb.del_sois.sompr[i] + sb.del_sois.somcr[i]; }
  double sumc() const { double s = 0; for (int i = 0; i < n; ++i) s += c(i); return s; }
  double sumn() const { double s = 0; for (int i = 0; i < n; ++i) s += sb.del_sois.orgn[i]; return s; }
  DcSoil& noop() { for (int k = 0; k < 4; ++k) { sb.deepc_s2df[k] = 0.0; sb.deepc_d2mf[k] = 0.0; } return *this; }
  double p(int k, int i) const { return k == 0 ? sb.del_sois.rawc[i] : k == 1 ? sb.del_sois.soma[i] : k == 2 ? sb.del_sois.sompr[i] : sb.del_sois.somcr[i]; }
  double tc(int i) const { return sb.tmp_sois.rawc[i] + sb.tmp_sois.soma[i] + sb.tmp_sois.sompr[i] + sb.tmp_sois.somcr[i]; }
};
}

namespace {
Json::Value ms98(int tf, Json::Value d, Json::Value n) { Json::Value c; c["model_settings"]["thawfrac_decomp"] = tf; if (!d.isNull()) c["model_settings"]["rh_deep_frozen_mode"] = d; if (!n.isNull()) c["model_settings"]["rh_frozen_nrelease"] = n; return c; }
}
TEST_SUITE("frz98_s98") {
TEST_CASE("deep_carbon 1, gate 3 partial: moved C = gate-0 donor C (full); only thawed receivers 3, 4 get it; donors as gate 0") {
  DcSoil o(1, 0); o.step();
  DcSoil z(1, 2); z.step();
  DcSoil g(1, 3); g.ald(0.32, 0).step();
  CHECK(g.sb.d2m_f == doctest::Approx(0.17 / 5.2));
  CHECK(g.sb.d2m_moved_c == doctest::Approx(o.sb.d2m_moved_c).epsilon(1e-12));
  CHECK(g.sb.d2m_moved_n == doctest::Approx(o.sb.d2m_moved_n).epsilon(1e-12));
  for (int i = 1; i <= 2; ++i) { CHECK(g.c(i) == doctest::Approx(o.c(i)).epsilon(1e-12)); CHECK(g.sb.del_sois.orgn[i] == doctest::Approx(o.sb.del_sois.orgn[i]).epsilon(1e-12)); }
  CHECK(g.c(3) - z.c(3) == doctest::Approx(g.sb.d2m_moved_c * 0.1 / 0.17).epsilon(1e-10));
  CHECK(g.c(4) - z.c(4) == doctest::Approx(g.sb.d2m_moved_c * 0.07 / 0.17).epsilon(1e-10));
  for (int i = 5; i < g.n; ++i) { CHECK(g.c(i) == z.c(i)); CHECK(g.sb.del_sois.orgn[i] == z.sb.del_sois.orgn[i]); }   // frozen receivers: nothing
}
TEST_CASE("deep_carbon 1, gate 3: C and N conserved (open, partial, closed; nfeed 1/0; n_som_move_fix 1/0; nl 3/6/9); closed moves nothing") {
  for (int nf = 0; nf <= 1; ++nf) for (int sm = 0; sm <= 1; ++sm) for (int nl = 3; nl <= 9; nl += 3) for (double a : {2.0, 0.32, 0.0}) {
    CAPTURE(nf); CAPTURE(sm); CAPTURE(nl); CAPTURE(a);
    DcSoil z(1, 3, nl, 0.1, nf); z.sb.n_som_move_fix = sm; z.noop(); z.ald(a, 0).step();
    DcSoil g(1, 3, nl, 0.1, nf); g.sb.n_som_move_fix = sm; g.ald(a, 0).step();
    CHECK(g.sumc() == doctest::Approx(z.sumc()).epsilon(1e-13));
    if (nf == 1 && sm == 1) CHECK(g.sumn() == doctest::Approx(z.sumn()).epsilon(1e-13));
    if (nl == 3 || a == 0.0) { CHECK(g.sb.d2m_moved_c == 0.0); } else { CHECK(g.sb.d2m_moved_c > 0.0); }
  }
}
TEST_CASE("donorFactor / validGate") {
  CHECK(frzrh::donorFactor(3, 0.2) == 1.0); CHECK(frzrh::donorFactor(3, 0.0) == 0.0); CHECK(frzrh::donorFactor(1, 0.2) == 0.2);
  CHECK(frzrh::validGate(Json::Value(3))); CHECK(!frzrh::validGate(Json::Value(4))); CHECK(!frzrh::validGate(Json::Value(true))); CHECK(!frzrh::validGate(Json::Value(2.5)));
}
TEST_CASE("FRZRH parse: default 0; 1 needs thawfrac_decomp 1; 2 (steep) and bad values FATAL; ModelData wiring") {
  Json::Value ms(Json::objectValue); int d = 7, n = 7;
  CHECK(frzrh::parse(ms, 0, d, n).empty()); CHECK(d == 0); CHECK(n == 0);
  ms["rh_deep_frozen_mode"] = 1; CHECK(frzrh::parse(ms, 1, d, n).empty()); CHECK(d == 1); CHECK(n == 0);
  CHECK(frzrh::parse(ms, 0, d, n).find("FATAL") == 0); CHECK(d == 0);
  for (Json::Value bad : {Json::Value(2), Json::Value(-1), Json::Value(1.5), Json::Value(true), Json::Value("1")}) { ms["rh_deep_frozen_mode"] = bad; CHECK(frzrh::parse(ms, 1, d, n).find("FATAL") == 0); }
  ms["rh_deep_frozen_mode"] = 0; ms["rh_frozen_nrelease"] = 1; CHECK(frzrh::parse(ms, 1, d, n).empty()); CHECK(n == 1);
  CHECK(frzrh::parse(ms, 0, d, n).find("FATAL") == 0);
  ms["rh_frozen_nrelease"] = 2; CHECK(frzrh::parse(ms, 1, d, n).find("FATAL") == 0);
  { ModelData m(ms98(1, 1, 1)); CHECK(frzrh::deep_mode == 1); CHECK(frzrh::nrel == 1); }
  CHECK(ut::exit_status_of([] { ModelData m(ms98(0, 1, Json::Value())); }) == EXIT_FAILURE);
  { ModelData m(ms98(1, Json::Value(), Json::Value())); CHECK(frzrh::deep_mode == 0); CHECK(frzrh::nrel == 0); }   // absent -> 0 (also resets the globals)
}
TEST_CASE("stopBelow: below-table frozen term removed, thawed part unchanged") {
  double th = 0.0;
  CHECK(frzrh::stopBelow(0.3, 0.0, 0.0, 0.3, th) == 0.0); CHECK(th == 0.0);                       // fully frozen, fully below: zero
  th = 0.4; CHECK(frzrh::stopBelow(1.0, 0.5, 1.0, 0.3, th) == 1.0); CHECK(th == 0.4);              // fully above the table: unchanged
  th = 0.5 / 0.6; const double En = frzrh::stopBelow(0.6, 0.5, 0.25, 0.2, th);                     // E = 0.5*1 + 0.5*0.2; below = 0.5*0.75*0.2
  CHECK(En == doctest::Approx(0.525)); CHECK(th * En == doctest::Approx(0.5));
}
TEST_CASE("nrelLayer: N at pool N:C into hold, conserved; released to AVLN at thaw; nothing above-table-free or thawed-share 1") {
  frzrh::yin = frzrh::yout = 0.0;
  double orgn = 2.0, h = 0.0, avln = 0.1; const double c = 100.0;
  CHECK(frzrh::nrelLayer(5.0, 0.2, 1.0, c, orgn, h, avln, false) == doctest::Approx(4.0 * 0.02));
  CHECK(orgn + h == doctest::Approx(2.0)); CHECK(avln == 0.1);
  CHECK(frzrh::nrelLayer(5.0, 0.0, 0.0, c, orgn, h, avln, false) == 0.0);    // below the table: not option ii
  CHECK(frzrh::nrelLayer(5.0, 1.0, 1.0, c, orgn, h, avln, false) == 0.0);    // all thawed
  const double h0 = h; frzrh::nrelLayer(5.0, 0.2, 1.0, c, orgn, h, avln, true);
  CHECK(h == 0.0); CHECK(avln == doctest::Approx(0.1 + h0)); CHECK(orgn + avln == doctest::Approx(2.1));
  CHECK(frzrh::yin == doctest::Approx(h0)); CHECK(frzrh::yout == doctest::Approx(h0));
  double o2 = 0.01, h2 = 0.0, a2 = 0.0; frzrh::nrelLayer(1e6, 0.0, 1.0, 1.0, o2, h2, a2, false); CHECK(o2 == 0.0); CHECK(h2 == doctest::Approx(0.01));   // capped at ORGN
}
}
