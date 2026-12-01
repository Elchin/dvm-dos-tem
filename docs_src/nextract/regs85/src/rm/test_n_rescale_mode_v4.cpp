// RESC (section 85): default-off n_rescale_mode (include/RescaleMode.h, Soil_Bgc::deltan, ModelData). 0 = legacy column-wide rescale of net N mineralisation
// (bit-identical), 1 = immobilising layers limited by their own AVLN (limitedExtraction), layers with net >= 0 never scaled. Tests: identity-off / legacy
// cases (a)-(d) of the rescale, the mode-1 behaviour in the same four cases, the pure helper, own-AVLN limit, ORGN+AVLN conservation, validation.
// Refs: Thornton et al. 2007, doi:10.1029/2006GB002868 (immobilisation limited by available mineral N); Schimel & Bennett 2004, doi:10.1890/03-8002.
#include "doctest.h"
#include "test_helpers.h"
#include "RescaleMode.h"
#include <json/json.h>
#include <array>
#include <cmath>
#include <memory>

namespace {
struct RmGuard { ~RmGuard() { resc::mode = 0; Soil_Bgc::n_netnmin_rescale_guard = 0; } };
struct RmSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  explicit RmSoil(int nl = 6) {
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
      bool on = i < nl; int t = (i == 0) ? 1 : (i <= 2 ? 2 : 3); double dz = (i <= 2) ? 0.05 : 0.1;
      cd.m_soil.type[i] = t; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
      sb.tmp_sois.rawc[i] = 100 + 3 * i; sb.tmp_sois.soma[i] = 50 + i; sb.tmp_sois.sompr[i] = 200 - 5 * i; sb.tmp_sois.somcr[i] = 300 + 7 * i;
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = 0.0; bd.m_soi2v.nextract[i] = 0.0;
      bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ice[i] = 0.0; ed.m_sois.ts[i] = 2.0; ed.m_sois.frozenfrac[i] = 0.0; ed.m_soid.sws[i] = 0.4;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0.0; sb.del_soi2l.avlnlost = 0;
    ed.m_sois.draindepth = 0.25; ed.m_soi2l.qdrain = 30.0; ed.m_soi2l.qover = 5.0;
    ed.y_soid.ald = 1.0; cd.d2m_ald_prevyr = 0.0;
  }
  void drain(bool empty) {   // drainage-zone totals as the model builds them (empty = frozen / no drainage zone)
    sb.totdzliq = 0; sb.totdzavln = 0;
    if (empty) return;
    for (int i = 0; i < cd.m_soil.numsl; i++) {
      double f = 0;
      if (cd.m_soil.z[i] + cd.m_soil.dz[i] <= ed.m_sois.draindepth) f = 1;
      else if (cd.m_soil.z[i] < ed.m_sois.draindepth) f = (ed.m_sois.draindepth - cd.m_soil.z[i]) / cd.m_soil.dz[i];
      else break;
      sb.totdzliq += ed.m_sois.liq[i] * f; sb.totdzavln += bd.m_sois.avln[i] * f;
    }
  }
  double totc(int i) const { return sb.tmp_sois.rawc[i] + sb.tmp_sois.soma[i] + sb.tmp_sois.sompr[i] + sb.tmp_sois.somcr[i]; }
  double rhsum(int i) const { return sb.del_soi2a.rhrawc[i] + sb.del_soi2a.rhsoma[i] + sb.del_soi2a.rhsompr[i] + sb.del_soi2a.rhsomcr[i]; }
  // the per-layer net N before any budget rescale / limit (same getNetmin inputs as deltan, nimmob as stored by deltan)
  double raw(int i) {
    const double gate = (sb.tfd_thawshare[i] > 0.0) ? 1.0 : ed.m_sois.ts[i];
    return sb.getNetmin(sb.del_soi2soi.nimmob[i], totc(i), sb.tmp_sois.orgn[i], rhsum(i) * sb.tfd_thawshare[i], sb.bgcpar.nmincnsoil, sb.decay, sb.calpar.micbnup, gate);
  }
  double netn(int i) const { return sb.del_soi2soi.netnmin[i]; }
  double dorgn(int i) const { return sb.del_sois.orgn[i]; }
  double davln(int i) const { return sb.del_sois.avln[i]; }
  double totraw() { double t = 0; for (int i = 0; i < cd.m_soil.numsl; i++) t += raw(i); return t; }
  double totrtx() { double t = 0; for (int i = 0; i < cd.m_soil.numsl; i++) t += sb.rtnextract[i]; return t; }
};
using V6 = std::array<double, 6>;
// mode: n_rescale_mode; orgn / avln per layer (low orgn -> immobilising); rtx per layer root N extraction; input AVLN input; empty drainage zone
std::unique_ptr<RmSoil> mk(int mode, V6 orgn, V6 avln, double rtx, double input, bool empty) {
  resc::mode = mode;
  auto p = std::make_unique<RmSoil>();
  for (int i = 0; i < 6; ++i) {
    p->sb.tmp_sois.orgn[i] = orgn[i]; p->sb.tmp_sois.avln[i] = avln[i]; p->bd.m_sois.avln[i] = avln[i];
    p->sb.rtnextract[i] = rtx; p->bd.m_soi2v.nextract[i] = rtx;
  }
  p->bd.m_a2soi.avlninput = input; p->drain(empty);
  p->sb.deltac(); p->sb.deltan(); p->sb.deltastate();
  return p;
}
const V6 MIN6 = {20, 20, 20, 20, 20, 20};      // all mineralising
const V6 IMM6 = {0.5, 0.5, 0.5, 0.5, 0.5, 0.5};  // all immobilising
const V6 MIX6 = {0.5, 0.5, 0.5, 0.5, 0.5, 20};   // layers 0-4 immobilising, layer 5 mineralising
const V6 A04 = {0.4, 0.4, 0.4, 0.4, 0.4, 0.4};
}

TEST_SUITE("rescale_mode_s85") {

TEST_CASE("identity-off: key absent / 0 parse to 0, static default 0; mode 0 reproduces the legacy rescale in the four cases (a)-(d)") {
  RmGuard g;
  CHECK(resc::mode == 0);
  resc::mode = 1;
  { Json::Value c; ModelData m(c); CHECK(resc::mode == 0); }   // key absent resets the process-wide switch
  resc::mode = 1;
  { Json::Value c; c["model_settings"]["n_rescale_mode"] = 0; ModelData m(c); CHECK(resc::mode == 0); }
  // (a) positive column, uptake not covered by the drainage-zone AVLN -> nscale > 1 (mineralisation scaled up)
  { auto p = mk(0, MIN6, A04, 0.5, 0.01, false);
    const double nadj = p->totrtx() - 0.01 - p->sb.totdzavln, tot = p->totraw(); const double ns = nadj / tot;
    REQUIRE(tot > 0.0); REQUIRE(tot + p->sb.totdzavln - p->totrtx() + 0.01 < 0.0); CHECK(ns > 1.0);
    for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p->netn(i) == doctest::Approx(p->raw(i) * ns).epsilon(1e-12)); }
    CHECK(p->sb.del_soi2l.avlnlost == 0.0); CHECK(p->sb.dg_nscale == doctest::Approx(ns).epsilon(1e-12)); }
  // (b) net-immobilising column, nminadj < 0 -> 0 < nscale < 1 (immobilisation scaled down, all layers)
  { auto p = mk(0, IMM6, A04, 0.01, 0.0, false);
    const double nadj = p->totrtx() - 0.0 - p->sb.totdzavln, tot = p->totraw(); const double ns = nadj / tot;
    REQUIRE(tot < 0.0); REQUIRE(nadj < 0.0); REQUIRE(tot < nadj); CHECK((ns > 0.0 && ns < 1.0));
    for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p->netn(i) == doctest::Approx(p->raw(i) * ns).epsilon(1e-12)); } }
  // (c) net-immobilising column, nminadj > 0 -> nscale < 0 (sign flip)
  { auto p = mk(0, IMM6, A04, 0.5, 0.01, false);
    const double nadj = p->totrtx() - 0.01 - p->sb.totdzavln, tot = p->totraw(); const double ns = nadj / tot;
    REQUIRE(tot < 0.0); REQUIRE(nadj > 0.0); CHECK(ns < 0.0);
    for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p->netn(i) == doctest::Approx(p->raw(i) * ns).epsilon(1e-12)); CHECK(p->netn(i) > 0.0); } }
  // (d) empty drainage zone, no uptake, no input, net-immobilising column -> nscale 0: every layer zeroed, the mineralising layer too
  { auto p = mk(0, MIX6, A04, 0.0, 0.0, true);
    REQUIRE(p->totraw() < 0.0); REQUIRE(p->raw(5) > 0.0);
    for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p->netn(i) == 0.0); } }
}

TEST_CASE("n_rescale_mode 1: no column rescale; immobilising layers limited by their own AVLN, layers with net >= 0 untouched, in the four cases") {
  RmGuard g;
  auto own = [](RmSoil& p, int i) { const double r = p.raw(i); return (r < 0.0) ? -Soil_Bgc::limitedExtraction(-r, p.sb.tmp_sois.avln[i], Soil_Bgc::n_extract_tau) : r; };
  struct C { const char* nm; V6 o; double rtx, in; bool empty; };
  const C cs[] = {{"a up", MIN6, 0.5, 0.01, false}, {"b down", IMM6, 0.01, 0.0, false}, {"c flip", IMM6, 0.5, 0.01, false}, {"d zero", MIX6, 0.0, 0.0, true}};
  for (const C& c : cs) {
    CAPTURE(c.nm);
    auto p = mk(1, c.o, A04, c.rtx, c.in, c.empty);
    for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p->netn(i) == doctest::Approx(own(*p, i)).epsilon(1e-12)); if (p->raw(i) >= 0.0) CHECK(p->netn(i) == p->raw(i)); else CHECK(p->netn(i) < 0.0); }
    CHECK(p->sb.dg_nscale == 1.0);
  }
  auto d = mk(1, MIX6, A04, 0.0, 0.0, true);   // case (d): the mineralising layer keeps its release, the immobilising layers keep their (own-AVLN limited) demand
  CHECK(d->netn(5) == d->raw(5)); CHECK(d->netn(5) > 0.0); for (int i = 0; i < 5; i++) { CHECK(d->netn(i) < 0.0); }
  CHECK(d->sb.del_soi2l.avlnlost == 0.0);   // the leaching cap is kept: no supply -> no loss
}

TEST_CASE("n_rescale_mode 1: identical to mode 0 when the legacy check does not trigger and nothing is limited") {
  RmGuard g;
  auto p0 = mk(0, MIN6, A04, 0.01, 0.0, false), p1 = mk(1, MIN6, A04, 0.01, 0.0, false);
  REQUIRE(p0->totraw() + p0->sb.totdzavln - p0->totrtx() > 0.0);
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(p1->netn(i) == p0->netn(i)); CHECK(p1->davln(i) == p0->davln(i)); CHECK(p1->dorgn(i) == p0->dorgn(i)); }
  CHECK(p1->sb.del_soi2l.avlnlost == p0->sb.del_soi2l.avlnlost);
  auto q0 = mk(0, MIX6, A04, 0.0, 0.0, false), q1 = mk(1, MIX6, A04, 0.0, 0.0, false);   // immobilising but supplied: AVLN large enough, no limit, no rescale
  if (q0->totraw() + q0->sb.totdzavln - q0->totrtx() >= 0.0) { for (int i = 0; i < 6; i++) { CHECK(q1->netn(i) == q0->netn(i)); } }
}

TEST_CASE("n_rescale_mode 1: an immobilising layer cannot demand more than AVLN / n_extract_tau; layers with net >= 0 are unaffected") {
  RmGuard g;
  const double tau = Soil_Bgc::n_extract_tau;
  auto p = mk(1, MIX6, A04, 0.0, 0.0, true);   // layers 0-4 demand about 16-18 g N m-2 (fixture rates), far above AVLN / tau = 2
  for (int i = 0; i < 5; i++) {
    CAPTURE(i);
    CHECK(p->raw(i) < -0.4 / tau);
    CHECK(p->netn(i) == doctest::Approx(-0.4 / tau).epsilon(1e-12));   // r * A / (tau r) = A / tau
    CHECK(p->netn(i) > p->raw(i));
  }
  CHECK(p->netn(5) == p->raw(5)); CHECK(p->netn(5) > 0.0);
  const V6 av = {0.4, 0.4, 0.05, 0.4, 0.4, 0.4};   // a layer with little AVLN: its demand is proportional to AVLN (getNimmob), here it turns net mineralising
  auto q = mk(1, IMM6, av, 0.0, 0.0, true);
  CHECK(q->netn(2) == q->raw(2));                    // not limited (net >= 0)
  CHECK(q->netn(0) == doctest::Approx(-0.4 / tau).epsilon(1e-12));
  Soil_Bgc::n_extract_tau = 1.0;                     // a larger tau lowers the cap: A / tau = 0.4
  auto r = mk(1, IMM6, A04, 0.0, 0.0, true);
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(r->netn(i) == doctest::Approx(-0.4).epsilon(1e-12)); }
  Soil_Bgc::n_extract_tau = tau;
}

TEST_CASE("n_rescale_mode 1: column ORGN + AVLN conserved (no extraction, no input): sum of d(ORGN) + d(AVLN) = - leached N") {
  RmGuard g;
  for (int mode : {0, 1}) {
    auto p = mk(mode, MIX6, A04, 0.0, 0.0, false);
    double s = 0.0; for (int i = 0; i < 6; i++) { s += p->dorgn(i) + p->davln(i); }
    CAPTURE(mode); CHECK(s == doctest::Approx(-p->sb.del_soi2l.avlnlost).epsilon(1e-9).scale(1.0));
  }
  auto q = mk(1, IMM6, A04, 0.0, 0.0, true);   // empty drainage zone: nothing leaves, so the column ORGN + AVLN is unchanged (SOM moves between layers, hence the sum)
  double sq = 0.0; for (int i = 0; i < 6; i++) { sq += q->dorgn(i) + q->davln(i); }
  CHECK(sq == doctest::Approx(0.0).epsilon(1e-12)); CHECK(q->sb.del_soi2l.avlnlost == 0.0);
}

TEST_CASE("limitImmobilisation helper: pure; net < 0 limited by the layer's own AVLN, net >= 0 unchanged, returns the column total") {
  double n[4] = {-5.0, 0.3, -0.1, 0.0}; const double a[4] = {0.2, 0.0, 10.0, 0.0}; const double tau = 0.2;
  const double tot = Soil_Bgc::limitImmobilisation(n, a, 4, tau);
  CHECK(n[0] == doctest::Approx(-0.2 / tau).epsilon(1e-12));   // r * A / (tau r) = A / tau
  CHECK(n[1] == 0.3); CHECK(n[2] == -0.1); CHECK(n[3] == 0.0);
  CHECK(tot == doctest::Approx(n[0] + n[1] + n[2] + n[3]).epsilon(1e-12));
  double m[2] = {-1.0, -2.0}; const double z[2] = {0.0, -1e-9};   // empty / negative AVLN: nothing can be immobilised
  CHECK(Soil_Bgc::limitImmobilisation(m, z, 2, tau) == 0.0); CHECK(m[0] == 0.0); CHECK(m[1] == 0.0);   // -0.0 == 0.0
}

TEST_CASE("validation: n_rescale_mode must be the integer 0 or 1") {
  RmGuard g;
  auto cfg = [](Json::Value v) { Json::Value c; c["model_settings"]["n_rescale_mode"] = v; return c; };
  { ModelData m(cfg(0)); CHECK(resc::mode == 0); }
  { ModelData m(cfg(1)); CHECK(resc::mode == 1); }
  int mm = 7; CHECK(resc::parse(Json::Value(Json::objectValue), mm) == ""); CHECK(mm == 0);
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_rescale_mode"] = 2; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_rescale_mode"] = -1; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_rescale_mode"] = 0.5; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_rescale_mode"] = true; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_rescale_mode"] = "1"; ModelData m(c); }) == EXIT_FAILURE);
}

}
