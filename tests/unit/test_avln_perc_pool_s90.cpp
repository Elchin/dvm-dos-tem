// Section 90: default-off / default-neutral switches T1 AVLNPERC (include/AvlnPerc.h), T2 AVLNPOOL (include/AvlnPool.h), T4 FNSPLIT
// (include/FnlossSplit.h), in Soil_Bgc::deltan / deltastate and ModelData. Tests: off identity (key absent, explicit defaults), r = 0 == off,
// per-step and per-layer N conservation, no AVLN flux into or out of frozen layers, single-column pulse arrival depth and timing,
// pool mask (layer 0 / mineral / frozen boundary), pool conservation, one-layer pool == n_rescale_mode 1, T4 factors separately, validation.
#include "doctest.h"
#include "test_helpers.h"
#include "RescaleMode.h"
#include "FnlossSplit.h"
#include "AvlnPerc.h"
#include "AvlnPool.h"
#include <json/json.h>
#include <array>
#include <cmath>
#include <memory>

namespace {
struct G90 { ~G90() { resc::mode = 0; avlnperc::mode = 0; avlnperc::r = 0.0; avlnperc::qmode = 1; avlnperc::maxdepth = 1e30;
                      avlnpool::mode = 0; avlnpool::maxdepth = 1e30; fnls::over = 1.0; fnls::drain = 1.0; } };
// 6 layers: 0 moss (type 0), 1 fibric, 2-3 humic, 4-5 mineral
struct S90 {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  S90() {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.avlnflg = 1; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = 2;
    sb.thawfrac_decomp = 1; sb.thawfrac_moist_mode = 0; sb.nimmob_thawshare = 0;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0; sb.bgcpar.nmincnsoil = 1.0; sb.calpar.micbnup = 0.5; sb.decay = 0.47;
    sb.bgcpar.rhq10 = 2.0; sb.bgcpar.rhmoistfrozen = 0.05;
    sb.bgcpar.moistmin = 0.0; sb.bgcpar.moistopt = 0.5; sb.bgcpar.moistmax = 1.0;
    cd.m_soil.numsl = 6; cd.m_soil.deepthick = 0.1;
    const int ty[6] = {0, 1, 2, 2, 3, 3}; const double dzs[6] = {0.01, 0.05, 0.05, 0.1, 0.1, 0.2};
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < 6; double dz = on ? dzs[i] : 0.1;
      cd.m_soil.type[i] = on ? ty[i] : 3; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
      sb.tmp_sois.rawc[i] = 100 + 3 * i; sb.tmp_sois.soma[i] = 50 + i; sb.tmp_sois.sompr[i] = 200 - 5 * i; sb.tmp_sois.somcr[i] = 300 + 7 * i;
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = 0.0; bd.m_soi2v.nextract[i] = 0.0;
      bd.m_v2soi.rtlfalfrac[i] = (on && i > 0) ? 0.2 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ice[i] = 0.0; ed.m_sois.ts[i] = 2.0; ed.m_sois.frozenfrac[i] = 0.0; ed.m_soid.sws[i] = 0.4;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0.0; sb.del_soi2l.avlnlost = 0;
    ed.m_sois.draindepth = 0.3; ed.m_soi2l.qdrain = 3.0; ed.m_soi2l.qover = 5.0; ed.m_soi2l.qinfl = 40.0;
    ed.y_soid.ald = 1.0; cd.d2m_ald_prevyr = 0.0;
  }
  void freeze(int i) { ed.m_sois.ts[i] = -2.0; ed.m_sois.frozenfrac[i] = 1.0; ed.m_sois.liq[i] = 0.0; ed.m_sois.ice[i] = 20.0; }
  void drain() {
    sb.totdzliq = 0; sb.totdzavln = 0;
    for (int i = 0; i < cd.m_soil.numsl; i++) {
      if (ed.m_sois.ts[i] <= 0.0) break;
      double f = 0;
      if (cd.m_soil.z[i] + cd.m_soil.dz[i] <= ed.m_sois.draindepth) f = 1;
      else if (cd.m_soil.z[i] < ed.m_sois.draindepth) f = (ed.m_sois.draindepth - cd.m_soil.z[i]) / cd.m_soil.dz[i];
      else break;
      sb.totdzliq += ed.m_sois.liq[i] * f; sb.totdzavln += sb.tmp_sois.avln[i] * f;
    }
  }
  double dorgn(int i) const { return sb.del_sois.orgn[i]; }
  double davln(int i) const { return sb.del_sois.avln[i]; }
  double netn(int i) const { return sb.del_soi2soi.netnmin[i]; }
};
using V6 = std::array<double, 6>;
struct Cfg { int resc = 0, perc = 0; double r = 0.0, over = 1.0, drain = 1.0; int pool = 0; };
std::unique_ptr<S90> run(const Cfg& c, V6 orgn, V6 avln, int frozen = -1, double input = 0.0, double rtx = 0.0) {
  resc::mode = c.resc; avlnperc::mode = c.perc; avlnperc::r = c.r; avlnpool::mode = c.pool; fnls::over = c.over; fnls::drain = c.drain;
  auto p = std::make_unique<S90>();
  for (int i = 0; i < 6; ++i) { p->sb.tmp_sois.orgn[i] = orgn[i]; p->sb.tmp_sois.avln[i] = avln[i]; p->bd.m_sois.avln[i] = avln[i];
                                p->sb.rtnextract[i] = (i > 0) ? rtx : 0.0; p->bd.m_soi2v.nextract[i] = p->sb.rtnextract[i]; }
  if (frozen >= 0) { for (int i = frozen; i < 6; i++) p->freeze(i); }
  p->bd.m_a2soi.avlninput = input; p->drain();
  p->sb.deltac(); p->sb.deltan(); p->sb.deltastate();
  return p;
}
const V6 MIN6 = {20, 20, 20, 20, 20, 20};
const V6 MIX6 = {20, 20, 20, 0.5, 20, 20};       // layer 3 (humic) immobilising, the rest mineralising
const V6 IMM6 = {20, 0.5, 0.5, 0.5, 20, 20};     // organic layers 1-3 immobilising
const V6 AMOSS = {2.0, 0.1, 0.1, 0.1, 0.1, 0.1}; // section 89 picture: AVLN piled in the moss layer
bool same(const S90& a, const S90& b) {
  for (int i = 0; i < 6; i++) { if (!(a.davln(i) == b.davln(i)) || !(a.dorgn(i) == b.dorgn(i)) || !(a.netn(i) == b.netn(i))) return false;
                                if (std::signbit(a.davln(i)) != std::signbit(b.davln(i))) return false; }
  return a.sb.del_soi2l.avlnlost == b.sb.del_soi2l.avlnlost && a.sb.leach_over == b.sb.leach_over && a.sb.leach_drain == b.sb.leach_drain;
}
double colsum(const S90& p) { double s = 0; for (int i = 0; i < 6; i++) s += p.dorgn(i) + p.davln(i); return s; }
}

TEST_SUITE("avln_perc_pool_s90") {

TEST_CASE("off identity: keys absent parse to off / 1.0; explicit defaults and r = 0 reproduce off bit for bit (deltas, leaching parts, signs)") {
  G90 g;
  avlnperc::mode = 1; avlnperc::r = 0.5; avlnpool::mode = 1; fnls::over = 3.0; fnls::drain = 0.0;
  { Json::Value c; ModelData m(c); CHECK(avlnperc::mode == 0); CHECK(avlnperc::r == 0.0); CHECK(avlnpool::mode == 0); CHECK(fnls::over == 1.0); CHECK(fnls::drain == 1.0); }
  for (int rm : {0, 1}) for (const V6* o : {&MIN6, &MIX6, &IMM6}) for (int fr : {-1, 3}) {
    CAPTURE(rm); CAPTURE(fr);
    Cfg off; off.resc = rm;
    auto a = run(off, *o, AMOSS, fr);
    Cfg f1 = off; f1.over = 1.0; f1.drain = 1.0; auto b = run(f1, *o, AMOSS, fr); CHECK(same(*a, *b));
    Cfg r0 = off; r0.perc = 1; r0.r = 0.0;       auto c = run(r0, *o, AMOSS, fr); CHECK(same(*a, *c));   // r = 0 == off
  }
}

TEST_CASE("T1: per-layer delta = F(i-1) - F(i) of the bounded form, column sum unchanged, ORGN and leaching untouched") {
  G90 g;
  Cfg off; off.resc = 1; Cfg on = off; on.perc = 1; on.r = 1.0;   // r = 1: test value only
  auto a = run(off, MIX6, AMOSS), b = run(on, MIX6, AMOSS);
  const double q = 40.0, qo = 5.0; double F[6];
  for (int i = 0; i < 6; i++) { F[i] = 0.0; }
  for (int i = 0; i < 5; i++) { const double den = 20.0 + q + (i == 0 ? qo : 0.0); F[i] = AMOSS[i] * q / den; }
  for (int i = 0; i < 6; i++) {
    CAPTURE(i);
    const double exp = (i > 0 ? F[i - 1] : 0.0) - F[i];
    CHECK(b->davln(i) - a->davln(i) == doctest::Approx(exp).epsilon(1e-12).scale(1.0));
    CHECK(b->dorgn(i) == a->dorgn(i)); CHECK(b->netn(i) == a->netn(i));
  }
  CHECK(F[0] / AMOSS[0] == doctest::Approx(40.0 / 65.0));   // layer-0 outflow shared with overland water
  CHECK(colsum(*b) == doctest::Approx(colsum(*a)).epsilon(1e-13).scale(1.0));     // pure transfer, nothing new leaves
  CHECK(b->sb.del_soi2l.avlnlost == a->sb.del_soi2l.avlnlost);                     // overland / drainage loss unchanged in the step
  CHECK(colsum(*b) == doctest::Approx(-b->sb.del_soi2l.avlnlost).epsilon(1e-12).scale(1.0));   // N closure (no input, no uptake)
  Cfg half = on; half.r = 0.5; auto h = run(half, MIX6, AMOSS);
  for (int i = 0; i < 6; i++) { CHECK(h->davln(i) - a->davln(i) == doctest::Approx(0.5 * (b->davln(i) - a->davln(i))).epsilon(1e-12).scale(1.0)); }
}

TEST_CASE("T1: no AVLN flux into (or out of) frozen layers; the bottom unfrozen layer passes nothing down") {
  G90 g;
  Cfg off; off.resc = 1; Cfg on = off; on.perc = 1; on.r = 1.0;
  auto a = run(off, MIX6, AMOSS, 3), b = run(on, MIX6, AMOSS, 3);   // layers 3-5 frozen
  for (int i = 3; i < 6; i++) { CAPTURE(i); CHECK(b->davln(i) == a->davln(i)); }
  CHECK(b->davln(2) > a->davln(2));   // layer 2 receives from 1 but passes nothing to the frozen layer 3
  CHECK(colsum(*b) == doctest::Approx(colsum(*a)).epsilon(1e-13).scale(1.0));
  // pure helper: a frozen layer in the middle blocks both interfaces around it
  const double av[5] = {1, 1, 1, 1, 1}, lq[5] = {10, 10, 10, 10, 10}, zt[5] = {0, .1, .2, .3, .4}; const bool uf[5] = {true, true, false, true, true};
  double Fh[5]; avlnperc::fluxes(5, av, lq, uf, zt, 10.0, 0.0, 1.0, 1e30, Fh);
  CHECK(Fh[0] == doctest::Approx(0.5)); CHECK(Fh[1] == 0.0); CHECK(Fh[2] == 0.0); CHECK(Fh[3] == doctest::Approx(0.5)); CHECK(Fh[4] == 0.0);
  double Fz[5]; avlnperc::fluxes(5, av, lq, uf, zt, 10.0, 0.0, 1.0, 0.25, Fz);   // maxdepth 0.25 m: no transfer into layers whose top is >= 0.25
  CHECK(Fz[0] > 0.0); CHECK(Fz[3] == 0.0);
}

TEST_CASE("T1: single-column pulse (pure flux, monthly steps): arrival depth and timing, mass conserved, frozen floor holds") {
  const int n = 8; double A[n] = {0}, lq[n], zt[n]; bool uf[n];
  for (int i = 0; i < n; i++) { lq[i] = 20.0; zt[i] = 0.05 * i; uf[i] = true; }
  A[0] = 1.0; const double q = 50.0, r = 1.0;
  int arrive[n]; for (int i = 0; i < n; i++) arrive[i] = -1; arrive[0] = 0;
  double com_prev = 0.0;
  for (int m = 1; m <= 6; m++) {
    double F[n], d[n]; avlnperc::fluxes(n, A, lq, uf, zt, q, 0.0, r, 1e30, F); avlnperc::layerDelta(n, F, d);
    double s = 0, com = 0; for (int i = 0; i < n; i++) { A[i] += d[i]; s += A[i]; com += A[i] * i; CHECK(A[i] >= 0.0); }
    CHECK(s == doctest::Approx(1.0).epsilon(1e-14));
    CHECK(com > com_prev); com_prev = com;
    for (int i = 0; i < n; i++) { if (arrive[i] < 0 && A[i] > 0.0) arrive[i] = m; }
  }
  for (int i = 0; i <= 6; i++) { CAPTURE(i); CHECK(arrive[i] == i); }   // explicit monthly step: the front moves one layer per month
  CHECK(arrive[7] == -1);
  CHECK(A[0] == doctest::Approx(std::pow(20.0 / 70.0, 6)).epsilon(1e-12));   // fraction kept per month = liq / (liq + q)
  // frozen at layer 3: nothing ever reaches layers 3..7 and the pulse piles in layer 2
  double B[n] = {1.0}; for (int i = 3; i < n; i++) uf[i] = false;
  for (int m = 0; m < 24; m++) { double F[n], d[n]; avlnperc::fluxes(n, B, lq, uf, zt, q, 0.0, r, 1e30, F); avlnperc::layerDelta(n, F, d); for (int i = 0; i < n; i++) B[i] += d[i]; }
  for (int i = 3; i < n; i++) CHECK(B[i] == 0.0);
  CHECK(B[2] > 0.99); CHECK(B[0] + B[1] + B[2] == doctest::Approx(1.0).epsilon(1e-14));
}

TEST_CASE("T2 pool mask: excludes layer 0 and mineral layers, never crosses a frozen layer, honours maxdepth") {
  const int ty[7] = {0, 1, 2, 2, 3, 2, 3}; const double zt[7] = {0, .01, .06, .11, .21, .31, .41}; bool uf[7], in[7];
  for (int i = 0; i < 7; i++) uf[i] = true;
  CHECK(avlnpool::poolMask(7, ty, uf, zt, 1e30, in) == 3);
  CHECK(!in[0]); CHECK(in[1]); CHECK(in[2]); CHECK(in[3]); CHECK(!in[4]); CHECK(!in[5]);   // stops at the first mineral layer
  uf[2] = false; CHECK(avlnpool::poolMask(7, ty, uf, zt, 1e30, in) == 1); CHECK(in[1]); CHECK(!in[3]);
  uf[2] = true; CHECK(avlnpool::poolMask(7, ty, uf, zt, 0.1, in) == 2);
  const int ty2[4] = {0, 0, 2, 3}; bool u4[4] = {true, true, true, true}; const double z4[4] = {0, .01, .02, .1}; bool in4[4];
  CHECK(avlnpool::poolMask(4, ty2, u4, z4, 1e30, in4) == 1); CHECK(in4[2]);   // two moss layers: pool starts at the first organic one
  const int ty3[3] = {0, 3, 3}; CHECK(avlnpool::poolMask(3, ty3, u4, z4, 1e30, in4) == 0);
  uf[1] = false; CHECK(avlnpool::poolMask(7, ty, uf, zt, 1e30, in) == 0);
}

TEST_CASE("T2: requires n_rescale_mode 1; pool conserves N per step; per layer d(ORGN + AVLN) changes only by the transfer x_i") {
  G90 g;
  Cfg m1; m1.resc = 1; Cfg pl = m1; pl.pool = 1;
  const V6 av = {0.4, 0.4, 0.4, 0.02, 0.4, 0.4};   // layer 3 short of AVLN, demand from layer 3
  auto a = run(m1, MIX6, av), b = run(pl, MIX6, av);
  double sx = 0; for (int i = 0; i < 6; i++) sx += avlnpool::xfer[i];
  CHECK(sx == doctest::Approx(0.0).epsilon(1e-14).scale(1.0));
  CHECK(avlnpool::xfer[0] == 0.0); CHECK(avlnpool::xfer[4] == 0.0); CHECK(avlnpool::xfer[5] == 0.0);
  REQUIRE(b->sb.del_soi2l.avlnlost == a->sb.del_soi2l.avlnlost);   // same leaching in this step (computed from the state)
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK((b->dorgn(i) + b->davln(i)) - (a->dorgn(i) + a->davln(i)) == doctest::Approx(avlnpool::xfer[i]).epsilon(1e-12).scale(1.0)); }
  // per-layer budget: dAVLN_i = net_i - leach_i + x_i (no input, no uptake)
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(b->dorgn(i) == doctest::Approx(a->dorgn(i) + a->netn(i) - b->netn(i)).epsilon(1e-12).scale(1.0)); }
  CHECK(colsum(*b) == doctest::Approx(-b->sb.del_soi2l.avlnlost).epsilon(1e-12).scale(1.0));
  CHECK(b->netn(3) <= a->netn(3) + 1e-15);   // layer 3 may immobilise at least as much as under its own AVLN
  for (int i : {0, 4, 5}) { CAPTURE(i); CHECK(b->netn(i) == a->netn(i)); }   // outside the pool: mode-1 values
  // pool draw is proportional to AVLN: d(AVLN_i) + leach_i ~ N * A_i / A for i in the pool
  double A = 0.4 + 0.4 + 0.02, N = b->netn(1) + b->netn(2) + b->netn(3);
  for (int i = 1; i <= 3; i++) { CAPTURE(i); CHECK(b->netn(i) + avlnpool::xfer[i] == doctest::Approx(N * av[i] / A).epsilon(1e-12).scale(1.0)); }
  CHECK(ut::exit_status_of([] { Json::Value c; c["model_settings"]["n_avln_pool"] = 1; ModelData m(c); }) == EXIT_FAILURE);   // needs n_rescale_mode 1
}

TEST_CASE("T2: severe shortfall shared in proportion to immobilisation demand; one-layer pool (frozen below layer 1) == n_rescale_mode 1") {
  G90 g;
  Cfg m1; m1.resc = 1; Cfg pl = m1; pl.pool = 1;
  const V6 lo = {0.4, 0.4, 0.4, 0.4, 0.4, 0.4};   // demand ~16-18 g N m-2 per layer (fixture rates) >> A / tau (nimmob grows with AVLN; at 0.1 the layers mineralise)
  auto b = run(pl, IMM6, lo);
  const double tau = Soil_Bgc::n_extract_tau; const double Atot = 1.2;
  const double Npool = b->netn(1) + b->netn(2) + b->netn(3);
  CHECK(Npool == doctest::Approx(-Atot / tau).epsilon(1e-10));   // pooled limit A / tau, as limitedExtraction
  CHECK(colsum(*b) == doctest::Approx(-b->sb.del_soi2l.avlnlost).epsilon(1e-12).scale(1.0));
  Soil_Bgc::n_extract_tau = 1e-9; auto u = run(m1, IMM6, lo); Soil_Bgc::n_extract_tau = tau;   // unlimited (raw) nets
  for (int i = 1; i <= 3; i++) { CAPTURE(i); REQUIRE(u->netn(i) < 0.0); CHECK(b->netn(i) > u->netn(i)); CHECK(b->netn(i) <= 0.0); }   // shortfall reduces each layer's immobilisation
  // one-layer pool: layers 2..5 frozen -> pool = {1} -> identical to mode 1 for every layer (x = N w - net = 0)
  auto a1 = run(m1, IMM6, lo, 2), b1 = run(pl, IMM6, lo, 2);
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(b1->netn(i) == doctest::Approx(a1->netn(i)).epsilon(1e-14).scale(1.0)); CHECK(b1->davln(i) == doctest::Approx(a1->davln(i)).epsilon(1e-14).scale(1.0)); CHECK(b1->dorgn(i) == doctest::Approx(a1->dorgn(i)).epsilon(1e-14).scale(1.0)); }
  // no limit anywhere (tiny tau): nets identical to mode 1, only the AVLN draw is redistributed inside the pool
  Soil_Bgc::n_extract_tau = 1e-9; auto ah = run(m1, IMM6, lo), bh = run(pl, IMM6, lo); Soil_Bgc::n_extract_tau = tau;
  for (int i = 0; i < 6; i++) { CAPTURE(i); CHECK(bh->netn(i) == doctest::Approx(ah->netn(i)).epsilon(1e-13).scale(1.0)); }
  CHECK(colsum(*bh) == doctest::Approx(colsum(*ah)).epsilon(1e-12).scale(1.0));
  // T1 and T2 independently switchable: both on still conserves
  Cfg both = pl; both.perc = 1; both.r = 1.0; auto c = run(both, IMM6, lo);
  CHECK(colsum(*c) == doctest::Approx(-c->sb.del_soi2l.avlnlost).epsilon(1e-12).scale(1.0));
}

TEST_CASE("T4: factors 1.0 identical; overland and drainage factors act on their own terms (leach_over / leach_drain reported separately)") {
  G90 g;
  Cfg base; base.resc = 1; auto a = run(base, MIN6, AMOSS);
  const double ov = AMOSS[0] / 20.0 * 0.1 * 5.0;   // overland term, layer 0
  REQUIRE(a->sb.leach_over == doctest::Approx(ov).epsilon(1e-12));
  REQUIRE(a->sb.leach_drain > 0.0);
  Cfg o2 = base; o2.over = 2.0; auto b = run(o2, MIN6, AMOSS);
  CHECK(b->sb.leach_over == doctest::Approx(2 * ov).epsilon(1e-12)); CHECK(b->sb.leach_drain == doctest::Approx(a->sb.leach_drain).epsilon(1e-12));
  Cfg d0 = base; d0.drain = 0.0; auto c = run(d0, MIN6, AMOSS);
  CHECK(c->sb.leach_drain == 0.0); CHECK(c->sb.leach_over == doctest::Approx(ov).epsilon(1e-12));
  Cfg d3 = base; d3.drain = 3.0; d3.over = 0.0; auto d = run(d3, MIN6, AMOSS);
  CHECK(d->sb.leach_over == 0.0); CHECK(d->sb.leach_drain == doctest::Approx(3 * a->sb.leach_drain).epsilon(1e-12));
  CHECK(colsum(*d) == doctest::Approx(-d->sb.del_soi2l.avlnlost).epsilon(1e-12).scale(1.0));
}

TEST_CASE("validation and parsing of the three switches") {
  G90 g;
  auto cfg = [](const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; };
  { Json::Value c; c["model_settings"]["fnloss_over_factor"] = 0.5; c["model_settings"]["fnloss_drain_factor"] = 2; ModelData m(c); CHECK(fnls::over == 0.5); CHECK(fnls::drain == 2.0); }
  { Json::Value c; c["model_settings"]["n_avln_perc"] = 1; c["model_settings"]["avln_perc_r"] = 0.3; ModelData m(c); CHECK(avlnperc::mode == 1); CHECK(avlnperc::r == 0.3); CHECK(avlnperc::qmode == 1); }
  { Json::Value c; c["model_settings"]["n_rescale_mode"] = 1; c["model_settings"]["n_avln_pool"] = 1; c["model_settings"]["avln_pool_maxdepth"] = 0.3; ModelData m(c); CHECK(avlnpool::mode == 1); CHECK(avlnpool::maxdepth == 0.3); }
  { Json::Value c; c["model_settings"]["n_avln_perc"] = 0; c["model_settings"]["avln_perc_r"] = 5; ModelData m(c); CHECK(avlnperc::mode == 0); CHECK(avlnperc::r == 0.0); }   // off ignores the rest
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("n_avln_perc", 1)); }) == EXIT_FAILURE);   // r required, no default chosen
  CHECK(ut::exit_status_of([&] { Json::Value c = cfg("n_avln_perc", 1); c["model_settings"]["avln_perc_r"] = 1.5; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { Json::Value c = cfg("n_avln_perc", 1); c["model_settings"]["avln_perc_r"] = -0.1; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { Json::Value c = cfg("n_avln_perc", 1); c["model_settings"]["avln_perc_r"] = 0.5; c["model_settings"]["avln_perc_qmode"] = 2; ModelData m(c); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("n_avln_perc", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("n_avln_perc", true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("n_avln_pool", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("fnloss_over_factor", -1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("fnloss_drain_factor", "1")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([&] { ModelData m(cfg("fnloss_drain_factor", true)); }) == EXIT_FAILURE);
  CHECK(fnls::report(1.0, 0.5).find("fnloss_over_factor = 1.0") != std::string::npos);
  CHECK(fnls::report(1.0, 0.5).find("fnloss_drain_factor = 0.5") != std::string::npos);
}

}
