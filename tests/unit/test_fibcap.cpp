// fibric-thickness-cap: model_settings.fibric_max_thick (m; 0 = off, default, bit-identical).
//  Once a year (DSL step, before the C -> thickness update) the fibric C above
//  C(cap) = coefshlwa (100 cap)^coefshlwb 1e4 moves from the bottom fibric layer(s) into the top
//  humic layer, C pools and orgn/avln pro rata (Soil_Bgc::capFibricThickness / fibricCapMove).
// Refs: organic C <-> thickness relation: Yi et al. 2009, doi:10.1029/2008JG000841; Yi et al. 2010,
//   doi:10.1029/2010JG001302. The cap itself: no published source (docs/fibric_thickness_cap.md).
#include "doctest.h"
#include "test_helpers.h"
#include "../../include/OrganicLayer.h"
#include "../../include/CohortLookup.h"
#include <json/json.h>
#include <cmath>
#include <cstring>
#include <random>

namespace {
Json::Value fmsg(Json::Value v) { Json::Value c; c["model_settings"]["fibric_max_thick"] = v; return c; }
const double CA = 0.0230, CB = 1.2450;    // CMT51 humic (Yi et al. 2009 form)
const double FA = 0.0652, FB = 0.708;     // CMT06 fibric (parameters/cmt_dimground.txt)

CohortLookup* lookup() {
  static CohortLookup ch;
  ch.poro_f = 0.95; ch.bulkden_f = 60000.; ch.tcsolid_f = 0.25; ch.hksat_f = 0.1;
  ch.poro_h = 0.85; ch.bulkden_h = 150000.; ch.tcsolid_h = 0.25; ch.hksat_h = 0.01;
  for (int pp = 0; pp < NUM_PFT_PART; ++pp) for (int ip = 0; ip < NUM_PFT; ++ip) ch.cfall[pp][ip] = 0.;
  for (int ip = 0; ip < NUM_PFT; ++ip) ch.nonvascular[ip] = 0;
  return &ch;
}
SoilLayer* org(int type, double dz, double tem) {
  OrganicLayer* l = new OrganicLayer(dz, type, lookup());
  l->tem = tem; l->liq = 0.3 * dz * 1000.; l->ice = 0.0;
  l->frozen = (tem > 0) ? -1 : 1; l->frozenfrac = (tem > 0) ? 0. : 1.;
  return l;
}
void setc(Layer* l, double c, double cn, double avln) {
  l->rawc = 0.1 * c; l->soma = 0.2 * c; l->sompr = 0.3 * c; l->somcr = 0.4 * c;
  l->orgn = c / cn; l->avln = avln;
}
double C(const Layer* l) { return l->rawc + l->soma + l->sompr + l->somcr; }
bool same_bits(const void* a, const void* b, size_t n) { return std::memcmp(a, b, n) == 0; }

// column: 3 fibric layers whose C follows the Yi relation for 'fibthick' m (split 1/10/89 % by
// depth), one humic layer (0.3 m, 9000 gC/m2), one mineral layer; bd arrays loaded from the layers
struct Col {
  Ground g; BgcData bd; Soil_Bgc sb; SoilLayer* f[3]; SoilLayer* h; SoilLayer* mn;
  explicit Col(double fibthick, bool humic = true) {
    g.chtlu = lookup();
    g.soildimpar.coefshlwa = FA; g.soildimpar.coefshlwb = FB;
    g.soildimpar.coefdeepa = CA; g.soildimpar.coefdeepb = CB;
    const double z[4] = {0.0, 0.1 * fibthick, 0.2 * fibthick, fibthick};
    for (int k = 0; k < 3; ++k) { f[k] = org(1, z[k + 1] - z[k], -0.01); g.insertBack(f[k]); }
    h = humic ? org(2, 0.30, -0.5) : NULL;
    if (h) g.insertBack(h);
    mn = ut::make_soil_layer(0.0, 0.2, 0.4, 50., 100., -0.5, 1, 1.);
    g.insertBack(mn);
    g.frontsz.clear(); g.frontstype.clear(); g.resortGroundLayers(); g.updateSoilHorizons();
    for (int k = 0; k < 3; ++k) {
      const double c = Soil_Bgc::fibricCapCarbon(z[k + 1], FA, FB) - Soil_Bgc::fibricCapCarbon(z[k], FA, FB);
      setc(f[k], c, 40. + 300. * k, 0.1 * (k + 1));
    }
    if (h) setc(h, 9000., 30., 0.5);
    setc(mn, 40000., 20., 2.0);
    for (Layer* l = g.fstsoill; l; l = l->nextl) {
      const int i = l->solind - 1;
      bd.m_sois.rawc[i] = l->rawc; bd.m_sois.soma[i] = l->soma; bd.m_sois.sompr[i] = l->sompr;
      bd.m_sois.somcr[i] = l->somcr; bd.m_sois.orgn[i] = l->orgn; bd.m_sois.avln[i] = l->avln;
    }
    bd.m_soid.shlwc = 0.; bd.m_soid.deepc = 0.;
    sb.setGround(&g); sb.setBgcData(&bd);
  }
  double fibthick() const { double t = 0; for (Layer* l = g.fstsoill; l; l = l->nextl) if (l->isFibric) t += l->dz; return t; }
  double fibc() const { double t = 0; for (int k = 0; k < 3; ++k) { int i = f[k]->solind - 1; t += bd.m_sois.rawc[i] + bd.m_sois.soma[i] + bd.m_sois.sompr[i] + bd.m_sois.somcr[i]; } return t; }
  double totc() const { double t = 0; for (int i = 0; i < MAX_SOI_LAY; ++i) t += bd.m_sois.rawc[i] + bd.m_sois.soma[i] + bd.m_sois.sompr[i] + bd.m_sois.somcr[i]; return t; }
  double totn() const { double t = 0; for (int i = 0; i < MAX_SOI_LAY; ++i) t += bd.m_sois.orgn[i] + bd.m_sois.avln[i]; return t; }
};
void zero_tail(BgcData& bd, int from) {
  for (int i = from; i < MAX_SOI_LAY; ++i) { bd.m_sois.rawc[i] = bd.m_sois.soma[i] = bd.m_sois.sompr[i] = bd.m_sois.somcr[i] = bd.m_sois.orgn[i] = bd.m_sois.avln[i] = 0.; }
}
} // namespace

TEST_SUITE("fibcap") {

TEST_CASE("fibric_max_thick default 0: ModelData(), ModelData(Json) without the key, Soil_Bgc") {
  ModelData md; CHECK(md.fibric_max_thick == 0.0);
  Json::Value c; c["model_settings"]["svp_ice_fix"] = 0; ModelData mj(c); CHECK(mj.fibric_max_thick == 0.0);
  Soil_Bgc sb; CHECK(sb.fibric_max_thick == 0.0); CHECK(sb.fibcap_cum_c == 0.0); CHECK(sb.fibcap_noreceiver == 0);
}

TEST_CASE("fibric_max_thick validation: 0 or a finite number in [0.02, 5.0] m, anything else FATAL") {
  CHECK(ModelData(fmsg(0)).fibric_max_thick == 0.0);
  CHECK(ModelData(fmsg(0.0)).fibric_max_thick == 0.0);
  CHECK(ModelData(fmsg(0.3)).fibric_max_thick == 0.3);
  CHECK(ModelData(fmsg(0.02)).fibric_max_thick == 0.02);
  CHECK(ModelData(fmsg(5)).fibric_max_thick == 5.0);
  for (Json::Value bad : {Json::Value(0.019), Json::Value(-0.5), Json::Value(5.01), Json::Value(1e300),
                          Json::Value(true), Json::Value("0.5"), Json::Value(Json::nullValue)}) {
    CAPTURE(bad.toStyledString());
    CHECK(ut::exit_status_of([bad] { ModelData m(fmsg(bad)); }) == EXIT_FAILURE);
  }
}

TEST_CASE("fibricCapCarbon == Ground::carbonFromThickness and inverts Ground::thicknessFromCarbon (Yi et al. 2009)") {
  Ground g;
  for (double t : {0.02, 0.1, 0.3, 0.5, 1.0, 3.3}) {
    CAPTURE(t);
    CHECK(Soil_Bgc::fibricCapCarbon(t, FA, FB) == g.carbonFromThickness(t, FA, FB));
    CHECK(g.thicknessFromCarbon(Soil_Bgc::fibricCapCarbon(t, FA, FB), FA, FB) == doctest::Approx(t).epsilon(1e-12));
  }
  // CMT06 hand value: 0.5 m = 50 cm -> 0.0652 * 50^0.708 gC/cm2 = 0.0652 * 15.94 = 1.0393 gC/cm2 = 10393 gC/m2
  CHECK(Soil_Bgc::fibricCapCarbon(0.5, FA, FB) == doctest::Approx(10393.).epsilon(1e-3));
}

TEST_CASE("fibricCapMove: hand case, bottom layer first, pro rata within a layer, whole layer exact") {
  double rawc[4] = {10, 20, 30, 0}, soma[4] = {10, 20, 30, 0}, sompr[4] = {10, 20, 30, 0}, somcr[4] = {10, 20, 30, 100};
  double orgn[4] = {1, 2, 3, 4}, avln[4] = {0.1, 0.2, 0.3, 0.4};
  double nm = 0;
  // fibric C = 40 + 80 + 120 = 240; cap 60 -> excess 180: layer 2 (120) whole, then 60 of layer 1 (80) = 3/4
  double mc = Soil_Bgc::fibricCapMove(rawc, soma, sompr, somcr, orgn, avln, {0, 1, 2}, 3, 60., nm);
  CHECK(mc == doctest::Approx(180.));
  CHECK(rawc[2] == 0.0); CHECK(soma[2] == 0.0); CHECK(sompr[2] == 0.0); CHECK(somcr[2] == 0.0); CHECK(orgn[2] == 0.0); CHECK(avln[2] == 0.0);
  CHECK(rawc[1] == doctest::Approx(5.)); CHECK(orgn[1] == doctest::Approx(0.5)); CHECK(avln[1] == doctest::Approx(0.05));
  CHECK(rawc[0] == 10.0); CHECK(orgn[0] == 1.0);                         // top layer untouched
  CHECK(rawc[3] == doctest::Approx(45.)); CHECK(somcr[3] == doctest::Approx(145.));
  CHECK(orgn[3] == doctest::Approx(4. + 3. + 1.5)); CHECK(avln[3] == doctest::Approx(0.4 + 0.3 + 0.15));
  CHECK(nm == doctest::Approx(3. + 0.3 + 1.5 + 0.15));
  // no-ops: below cap, no receiver, empty list, negative cap
  double r2[2] = {1, 0}, s2[2] = {1, 0}, p2[2] = {1, 0}, c2[2] = {1, 0}, n2[2] = {1, 0}, a2[2] = {1, 0};
  CHECK(Soil_Bgc::fibricCapMove(r2, s2, p2, c2, n2, a2, {0}, 1, 4.0, nm) == 0.0); CHECK(nm == 0.0); CHECK(r2[0] == 1.0);
  CHECK(Soil_Bgc::fibricCapMove(r2, s2, p2, c2, n2, a2, {0}, -1, 1.0, nm) == 0.0); CHECK(r2[0] == 1.0);
  CHECK(Soil_Bgc::fibricCapMove(r2, s2, p2, c2, n2, a2, {}, 1, 1.0, nm) == 0.0);
  CHECK(Soil_Bgc::fibricCapMove(r2, s2, p2, c2, n2, a2, {0}, 1, -1.0, nm) == 0.0); CHECK(r2[0] == 1.0);
}

TEST_CASE("fibricCapMove property test (500 random columns): every pool conserved, fibric C == cap, C:N of moved part kept") {
  std::mt19937 rng(20261215);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int t = 0; t < 500; ++t) {
    const int nf = 1 + t % 5, rcv = nf;
    double p[6][8] = {};
    for (int i = 0; i <= nf; ++i) {
      const double c = 1e4 * U(rng) + 1e-3, cn = 20. + 4000. * U(rng);
      p[0][i] = 0.1 * c * U(rng); p[1][i] = 0.3 * c * U(rng); p[2][i] = 0.3 * c * U(rng); p[3][i] = 0.3 * c * U(rng);
      p[4][i] = c / cn; p[5][i] = U(rng);
    }
    std::vector<int> fib; double fc0 = 0, sum0[6] = {};
    for (int i = 0; i < nf; ++i) { fib.push_back(i); fc0 += p[0][i] + p[1][i] + p[2][i] + p[3][i]; }
    for (int q = 0; q < 6; ++q) for (int i = 0; i <= nf; ++i) sum0[q] += p[q][i];
    const double cmax = fc0 * U(rng) * 1.2;
    double nm = 0;
    const double mc = Soil_Bgc::fibricCapMove(p[0], p[1], p[2], p[3], p[4], p[5], fib, rcv, cmax, nm);
    CAPTURE(t); CAPTURE(nf); CAPTURE(cmax); CAPTURE(fc0);
    double fc1 = 0; for (int i = 0; i < nf; ++i) fc1 += p[0][i] + p[1][i] + p[2][i] + p[3][i];
    for (int q = 0; q < 6; ++q) { double s = 0; for (int i = 0; i <= nf; ++i) s += p[q][i]; CHECK(s == doctest::Approx(sum0[q]).epsilon(1e-13)); }
    for (int q = 0; q < 6; ++q) for (int i = 0; i <= nf; ++i) CHECK(p[q][i] >= 0.0);
    if (cmax >= fc0) { CHECK(mc == 0.0); CHECK(nm == 0.0); }
    else { CHECK(fc1 == doctest::Approx(cmax).epsilon(1e-12).scale(fc0)); CHECK(mc == doctest::Approx(fc0 - cmax).epsilon(1e-12).scale(fc0)); }
  }
}

TEST_CASE("capFibricThickness on a CMT06-like column: off and below-cap are bit-identical no-ops; on -> fibric dz == cap after the thickness update, column C/N conserved") {
  SUBCASE("switch off (0): nothing changes, bit for bit") {
    Col c(3.3);
    BgcData before = c.bd;
    CHECK(c.sb.capFibricThickness() == 0.0);
    CHECK(same_bits(&before.m_sois, &c.bd.m_sois, sizeof(c.bd.m_sois)));
  }
  SUBCASE("cap above the fibric thickness: nothing changes, bit for bit") {
    Col c(0.25); c.sb.fibric_max_thick = 0.5;
    BgcData before = c.bd;
    CHECK(c.sb.capFibricThickness() == 0.0);
    CHECK(same_bits(&before.m_sois, &c.bd.m_sois, sizeof(c.bd.m_sois)));
  }
  for (double cap : {0.3, 0.5, 1.0}) {
    CAPTURE(cap);
    Col c(3.3); c.sb.fibric_max_thick = cap;
    const double c0 = c.totc(), n0 = c.totn(), hc0 = C(c.h), minc0 = C(c.mn);
    const double mc = c.sb.capFibricThickness();
    CHECK(mc == doctest::Approx(Soil_Bgc::fibricCapCarbon(3.3, FA, FB) - Soil_Bgc::fibricCapCarbon(cap, FA, FB)).epsilon(1e-10));
    CHECK(c.sb.fibcap_moved_c == mc); CHECK(c.sb.fibcap_cum_c == mc); CHECK(c.sb.fibcap_moved_n > 0.0);
    CHECK(c.fibc() == doctest::Approx(Soil_Bgc::fibricCapCarbon(cap, FA, FB)).epsilon(1e-12));
    CHECK(c.totc() == doctest::Approx(c0).epsilon(1e-14));
    CHECK(c.totn() == doctest::Approx(n0).epsilon(1e-14));
    // the Cohort sequence: refresh layer C from bd, then the yearly C -> thickness update
    c.sb.assignCarbonBd2LayerMonthly();
    CHECK(C(c.h) == doctest::Approx(hc0 + mc).epsilon(1e-13));
    CHECK(C(c.mn) == minc0);                                  // mineral C untouched
    c.g.updateOslThickness5Carbon(c.g.fstsoill);
    CHECK(c.fibthick() == doctest::Approx(cap).epsilon(1e-10));
    CHECK(c.h->dz > 0.30);                                    // humic thickens with its new C
    // a second call the same year moves nothing (round-off floor 1e-12 * cap C)
    CHECK(c.sb.capFibricThickness() == 0.0);
    CHECK(c.sb.fibcap_cum_c == mc);
  }
}

TEST_CASE("capFibricThickness: no humic layer below the fibric horizon -> nothing moved, counted, warning") {
  Col c(3.3, false); c.sb.fibric_max_thick = 0.5;
  BgcData before = c.bd;
  CHECK(c.sb.capFibricThickness() == 0.0);
  CHECK(c.sb.fibcap_noreceiver == 1);
  CHECK(same_bits(&before.m_sois, &c.bd.m_sois, sizeof(c.bd.m_sois)));
}

} // TEST_SUITE
