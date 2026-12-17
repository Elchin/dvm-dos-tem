// tipmip-diag switches (TIPMIP spin restart problems, 2026-12-16): swe_cap_mm, front_null_guard, nonvasc_leafc_cap.
// swe_cap_mm and nonvasc_leafc_cap default off; front_null_guard default ON. See include/ModelData.h.
// front_order_guard (DEFAULT ON since 2026-12-16; 0 = legacy): unsorted Stefan fronts after an organic-layer thickness change (CMT50 NaN soil C).
#include "doctest.h"
#include "test_helpers.h"
#include <cmath>
#include <algorithm>

using ut::make_soil_layer;

namespace {
SnowLayer* snl2(double dz, double ice, double tem, double rho) {
  SnowLayer* s = new SnowLayer(); s->dz = dz; s->ice = ice; s->liq = 0.0; s->tem = tem; s->rho = rho; s->z = 0.0;
  s->frozen = 1; s->age = 10.0; return s;
}
std::vector<SoilLayer*> soil3b() {
  return {make_soil_layer(0.0, 0.05, 0.6, 15, 0, -2.0, 1, 1), make_soil_layer(0.05, 0.1, 0.5, 20, 0, -3.0, 1, 1),
          make_soil_layer(0.15, 0.2, 0.4, 30, 0, -4.0, 1, 1)};
}
struct CapCol {
  ut::Column col;
  explicit CapCol(const std::vector<SnowLayer*>& snow) : col(soil3b()) {
    for (size_t k = snow.size(); k-- > 0;) { col.g.insertFront(snow[k]); }
    col.reindex(); col.g.fstsoill = col.L.front(); col.g.resortGroundLayers();
  }
  double snowW() const { double w = 0; for (Layer* l = col.g.toplayer; l && l->isSnow; l = l->nextl) w += l->ice + l->liq; return w; }
};
}

TEST_SUITE("tipmip_diag") {

TEST_CASE("defaults: swe_cap_mm / nonvasc_leafc_cap off, front_null_guard on; values are read; invalid values are FATAL") {
  ModelData m0; CHECK(m0.swe_cap_mm == 0.0); CHECK(m0.front_null_guard == 1); CHECK(m0.nonvasc_leafc_cap == 0);
  Json::Value c0; c0["model_settings"]["svp_ice_fix"] = 0; ModelData mj0(c0);
  CHECK(mj0.swe_cap_mm == 0.0); CHECK(mj0.front_null_guard == 1); CHECK(mj0.nonvasc_leafc_cap == 0);
  Json::Value c1; c1["model_settings"]["swe_cap_mm"] = 5000.0; c1["model_settings"]["front_null_guard"] = 0;
  c1["model_settings"]["nonvasc_leafc_cap"] = 1; ModelData mj1(c1);
  CHECK(mj1.swe_cap_mm == 5000.0); CHECK(mj1.front_null_guard == 0); CHECK(mj1.nonvasc_leafc_cap == 1);
  Json::Value b1; b1["model_settings"]["swe_cap_mm"] = 10.0;  CHECK(ut::exit_status_of([&] { ModelData m(b1); }) == EXIT_FAILURE);
  Json::Value b2; b2["model_settings"]["swe_cap_mm"] = -1.0;  CHECK(ut::exit_status_of([&] { ModelData m(b2); }) == EXIT_FAILURE);
  Json::Value b3; b3["model_settings"]["front_null_guard"] = 2; CHECK(ut::exit_status_of([&] { ModelData m(b3); }) == EXIT_FAILURE);
  Json::Value b4; b4["model_settings"]["nonvasc_leafc_cap"] = 3; CHECK(ut::exit_status_of([&] { ModelData m(b4); }) == EXIT_FAILURE);
  Ground g; CHECK(g.swe_cap_mm == 0.0); CHECK(g.snow_icedisch_cum == 0.0);
  TemperatureUpdator tu; CHECK(tu.front_null_guard == 1); CHECK(tu.front_null_events == 0);
  Vegetation_Bgc vb; CHECK(vb.nonvasc_leafc_cap == 0);
}

TEST_CASE("capSnowSWE off: nothing changes") {
  CapCol c({snl2(0.1, 20.0, -20.0, 200.0), snl2(400.0, 100000.0, -20.0, 250.0)});
  const double W0 = c.snowW();
  CHECK(c.col.g.capSnowSWE() == 0.0);
  CHECK(c.snowW() == W0); CHECK(c.col.g.snow_icedisch == 0.0);
}

TEST_CASE("capSnowSWE on: SWE reduced to the cap from the bottom layer; removal booked; density kept") {
  SnowLayer* top = snl2(0.1, 20.0, -20.0, 200.0);
  SnowLayer* bot = snl2(400.0, 100000.0, -20.0, 250.0);
  CapCol c({top, bot});
  c.col.g.swe_cap_mm = 2000.0;
  const double W0 = c.snowW();
  const double r = c.col.g.capSnowSWE();
  CHECK(c.snowW() == doctest::Approx(2000.0));
  CHECK(r == doctest::Approx(W0 - 2000.0));
  CHECK(c.col.g.snow_icedisch == doctest::Approx(r));
  CHECK(c.col.g.snow_icedisch_cum == doctest::Approx(r));
  CHECK(c.col.g.snow_icedisch_days == 1);
  CHECK(top->ice == 20.0);                                    // top layer untouched
  CHECK(bot->ice / bot->dz == doctest::Approx(250.0));        // density unchanged
  CHECK(c.col.g.capSnowSWE() == 0.0);                         // at the cap: nothing more
  CHECK(c.col.g.snow_icedisch_days == 1);
}

TEST_CASE("capSnowSWE on: each layer keeps 1 cm of snow, then extramass is drawn") {
  SnowLayer* a = snl2(1.0, 300.0, -20.0, 300.0);
  SnowLayer* b = snl2(1.0, 300.0, -20.0, 300.0);
  CapCol c({a, b});
  c.col.g.snow.extramass = 1000.0;
  c.col.g.swe_cap_mm = 100.0;   // total 1600 -> 1500 to remove; layers give 297 + 297 (keep 3 = 1 cm x 300), extramass 906
  const double r = c.col.g.capSnowSWE();
  CHECK(r == doctest::Approx(1500.0));
  CHECK(a->ice == doctest::Approx(3.0)); CHECK(b->ice == doctest::Approx(3.0));
  CHECK(c.col.g.snow.extramass == doctest::Approx(94.0));
}

TEST_CASE("front_null_guard: fronts in Ground but no soil front layer -> no-front solve, no crash") {
  ut::Column c(soil3b());
  for (Layer* l : c.L) { l->pce_f = 0.0; l->pce_t = 0.0; l->frozen = 1; }
  c.g.frontsz.push_back(0.07); c.g.frontstype.push_back(1);   // a front, but no layer has frozen == 0
  TemperatureUpdator tu; tu.setGround(&c.g); tu.front_null_guard = 1;
  tu.updateTemps(-10.0, c.g.toplayer, c.g.botlayer, c.g.fstsoill, NULL, NULL, 3600.0, false);
  CHECK(tu.front_null_events == 1);
  for (Layer* l : c.L) { CHECK(std::isfinite(l->tem)); }
  // three fronts (> 2 branch), same guard
  c.g.frontsz.push_back(0.1); c.g.frontstype.push_back(-1); c.g.frontsz.push_back(0.2); c.g.frontstype.push_back(1);
  tu.updateTemps(-10.0, c.g.toplayer, c.g.botlayer, c.g.fstsoill, NULL, NULL, 3600.0, false);
  CHECK(tu.front_null_events == 2);
}

TEST_CASE("snapBoundaryFronts: a front on a layer boundary is moved into the upper layer, which becomes the front layer") {
  ut::Column c(soil3b());   // layers 0-0.05, 0.05-0.15, 0.15-0.35
  for (Layer* l : c.L) { l->frozen = 1; l->frozenfrac = 1.0; }
  c.L[2]->frozen = -1; c.L[2]->frozenfrac = 0.0;
  c.g.frontsz.push_back(0.15 + 3.0e-6); c.g.frontstype.push_back(1);   // freezing front 3 um below the 2nd layer bottom
  c.g.setFstLstFrontLayers();
  CHECK(c.g.fstfntl == NULL);             // the crash precondition
  CHECK(c.g.snapBoundaryFronts() == 1);
  c.g.setFstLstFrontLayers();
  REQUIRE(c.g.fstfntl == c.L[1]);
  CHECK(c.g.lstfntl == c.L[1]);
  CHECK(c.g.frontsz[0] == doctest::Approx(0.05 + 0.9999 * 0.1));
  CHECK(c.L[1]->frozenfrac == doctest::Approx(0.9999));
  CHECK(c.g.front_snaps == 1);
  CHECK(c.g.snapBoundaryFronts() == 0);   // nothing on a boundary any more
}

TEST_CASE("capLeafNpp (nonvasc_leafc_cap path b): positive leaf NPP limited to dleafc, losses untouched") {
  CHECK(Vegetation_Bgc::capLeafNpp(5.0, 2.0) == 2.0);
  CHECK(Vegetation_Bgc::capLeafNpp(1.5, 2.0) == 1.5);
  CHECK(Vegetation_Bgc::capLeafNpp(-3.0, 0.0) == -3.0);   // respiration loss passes through
  CHECK(Vegetation_Bgc::capLeafNpp(4.0, 0.0) == 0.0);     // at the cap: no growth
  // C closure of the cap: ingpp = innpp + rm + rg with rg = frg * innpp, so GPP drops by exactly (1 + frg) x the cut
  const double rm = 0.7, frg = 0.11, n0 = 5.0, n1 = Vegetation_Bgc::capLeafNpp(n0, 2.0);
  const double g0 = n0 + rm + frg * n0, g1 = n1 + rm + frg * n1;
  CHECK(g0 - g1 == doctest::Approx((1.0 + frg) * (n0 - n1)));
}

TEST_CASE("front_order_guard: DEFAULT ON (= explicit 1), explicit 0 = legacy, invalid value is FATAL") {
  ModelData m0; CHECK(m0.front_order_guard == 1);
  Json::Value c0; c0["model_settings"]["svp_ice_fix"] = 0; CHECK(ModelData(c0).front_order_guard == 1);   // key absent
  Json::Value ce; CHECK(ModelData(ce).front_order_guard == 1);                                             // no model_settings at all
  Json::Value c1; c1["model_settings"]["front_order_guard"] = 1; CHECK(ModelData(c1).front_order_guard == 1);
  CHECK(ModelData(c0).front_order_guard == ModelData(c1).front_order_guard);                               // default == explicit 1
  Json::Value cz; cz["model_settings"]["front_order_guard"] = 0; CHECK(ModelData(cz).front_order_guard == 0);
  Json::Value b1; b1["model_settings"]["front_order_guard"] = 2; CHECK(ut::exit_status_of([&] { ModelData m(b1); }) == EXIT_FAILURE);
  Json::Value bm; bm["model_settings"]["front_order_guard"] = -1; CHECK(ut::exit_status_of([&] { ModelData m(bm); }) == EXIT_FAILURE);
  Ground g; CHECK(g.front_order_guard == 1); CHECK(g.front_order_fixes == 0);
}

namespace {
// layers 0-0.05, 0.05-0.15, 0.15-0.35; fronts: freezing 0.04 (layer 1), thawing 0.06 and freezing 0.12 (layer 2)
void fronts3(Ground& g) {
  g.frontsz.clear(); g.frontstype.clear();
  g.frontsz.push_back(0.04); g.frontstype.push_back(1);
  g.frontsz.push_back(0.06); g.frontstype.push_back(-1);
  g.frontsz.push_back(0.12); g.frontstype.push_back(1);
}
bool sorted(const Ground& g) { for (size_t i = 1; i < g.frontsz.size(); i++) if (!(g.frontsz[i] > g.frontsz[i-1])) return false; return true; }
}

TEST_CASE("front_order_guard explicitly 0: legacy shift of a shrinking layer can unsort the fronts (the CMT50 NaN path)") {
  ut::Column c(soil3b());
  c.g.front_order_guard = 0;
  fronts3(c.g);
  c.g.adjustFrontsAfterThickchange(0.05, -0.05, 0.1);   // layer 2 shrinks from 0.10 to 0.05 m
  CHECK(c.g.frontsz[1] == doctest::Approx(0.01));       // moved above the layer top and above the 0.04 front
  CHECK(c.g.frontsz[2] == doctest::Approx(0.07));
  CHECK_FALSE(sorted(c.g));
  CHECK(c.g.front_order_fixes == 0);
}

TEST_CASE("front_order_guard on: fronts inside the shrinking layer are compressed with it, deque stays sorted") {
  ut::Column c(soil3b());
  c.g.front_order_guard = 1;   // explicit (the default is 1 as well, see the default-equals-explicit test below)
  fronts3(c.g);
  c.g.frontsz.push_back(0.30); c.g.frontstype.push_back(-1);   // a front below the layer
  c.g.adjustFrontsAfterThickchange(0.05, -0.05, 0.1);
  CHECK(c.g.frontsz[0] == doctest::Approx(0.04));                // above: unchanged
  CHECK(c.g.frontsz[1] == doctest::Approx(0.05 + 0.01 * 0.5));   // inside: compressed
  CHECK(c.g.frontsz[2] == doctest::Approx(0.05 + 0.07 * 0.5));
  CHECK(c.g.frontsz[3] == doctest::Approx(0.25));                // below: moved by the change
  CHECK(sorted(c.g));
  CHECK(c.g.front_order_fixes == 1);
}

TEST_CASE("front_order_guard on: an ordinary thickness change is bit-identical to the legacy shift") {
  for (double d : {-0.005, 0.03}) {   // small shrink (front stays in its layer) and growth
    ut::Column a(soil3b()), b(soil3b());
    a.g.front_order_guard = 0;
    b.g.front_order_guard = 1;
    fronts3(a.g); fronts3(b.g);
    a.g.adjustFrontsAfterThickchange(0.05, d, 0.1);
    b.g.adjustFrontsAfterThickchange(0.05, d, 0.1);
    REQUIRE(a.g.frontsz.size() == b.g.frontsz.size());
    for (size_t i = 0; i < a.g.frontsz.size(); i++) { CHECK(a.g.frontsz[i] == b.g.frontsz[i]); }
    CHECK(b.g.front_order_fixes == 0);
  }
  ut::Column a(soil3b()), b(soil3b());   // callers that pass no old thickness: always legacy
  a.g.front_order_guard = 0; b.g.front_order_guard = 1; fronts3(a.g); fronts3(b.g);
  a.g.adjustFrontsAfterThickchange(0.05, -0.05); b.g.adjustFrontsAfterThickchange(0.05, -0.05);
  for (size_t i = 0; i < a.g.frontsz.size(); i++) { CHECK(a.g.frontsz[i] == b.g.frontsz[i]); }
}

TEST_CASE("front_order_guard: frozenfrac from unsorted fronts is limited to [0, 1]; sorted fronts unchanged") {
  // the TIPMIP deque seen at the NaN onset: freezing 0.224 listed before thawing 0.130
  ut::Column c(soil3b());
  Layer* l = c.L[2];   // 0.15-0.35
  c.g.frontsz.push_back(0.30); c.g.frontstype.push_back(1);
  c.g.frontsz.push_back(0.17); c.g.frontstype.push_back(-1);
  c.g.frontsz.push_back(0.60); c.g.frontstype.push_back(1);
  c.g.front_order_guard = 0;
  c.g.getLayerFrozenstatusByFronts(l);
  CHECK(l->frozenfrac > 1.0);              // legacy (explicit 0): 1.65
  c.g.front_order_guard = 1;
  c.g.getLayerFrozenstatusByFronts(l);
  CHECK(l->frozenfrac == 1.0);
  c.g.frontsz.clear(); c.g.frontstype.clear();
  c.g.frontsz.push_back(0.20); c.g.frontstype.push_back(-1);   // sorted, one front: same value both ways
  c.g.getLayerFrozenstatusByFronts(l); const double on = l->frozenfrac;
  c.g.front_order_guard = 0; c.g.getLayerFrozenstatusByFronts(l);
  CHECK(on == l->frozenfrac); CHECK(on == doctest::Approx(0.75));
}

TEST_CASE("front_order_guard: a default Ground behaves exactly like explicit 1 and differs from explicit 0 only in the unsorted state") {
  // shrinking layer (unsorts under the legacy shift): default == explicit 1 (compressed, sorted), explicit 0 = legacy (unsorted)
  ut::Column d(soil3b()), e1(soil3b()), e0(soil3b());
  e1.g.front_order_guard = 1; e0.g.front_order_guard = 0;
  for (Ground* g : {&d.g, &e1.g, &e0.g}) { fronts3(*g); g->frontsz.push_back(0.30); g->frontstype.push_back(-1); g->adjustFrontsAfterThickchange(0.05, -0.05, 0.1); }
  REQUIRE(d.g.frontsz.size() == e1.g.frontsz.size());
  for (size_t i = 0; i < d.g.frontsz.size(); i++) { CHECK(d.g.frontsz[i] == e1.g.frontsz[i]); }
  CHECK(sorted(d.g)); CHECK(d.g.front_order_fixes == e1.g.front_order_fixes); CHECK(d.g.front_order_fixes == 1);
  CHECK_FALSE(sorted(e0.g)); CHECK(e0.g.front_order_fixes == 0);
  // ordinary changes (growth, small shrink, no old thickness): default == explicit 0 == explicit 1, bit for bit
  for (double dz : {-0.005, 0.03}) {
    ut::Column a(soil3b()), b(soil3b()), c(soil3b());
    a.g.front_order_guard = 0; c.g.front_order_guard = 1;
    fronts3(a.g); fronts3(b.g); fronts3(c.g);
    a.g.adjustFrontsAfterThickchange(0.05, dz, 0.1); b.g.adjustFrontsAfterThickchange(0.05, dz, 0.1); c.g.adjustFrontsAfterThickchange(0.05, dz, 0.1);
    for (size_t i = 0; i < a.g.frontsz.size(); i++) { CHECK(b.g.frontsz[i] == a.g.frontsz[i]); CHECK(b.g.frontsz[i] == c.g.frontsz[i]); }
  }
  // frozenfrac: default == explicit 1 (limited to 1.0); explicit 0 = legacy value > 1
  ut::Column f(soil3b()), f1(soil3b()), f0(soil3b());
  f1.g.front_order_guard = 1; f0.g.front_order_guard = 0;
  Layer* lf = f.L[2]; Layer* l1 = f1.L[2]; Layer* l0 = f0.L[2];
  for (Ground* g : {&f.g, &f1.g, &f0.g}) {
    g->frontsz.push_back(0.30); g->frontstype.push_back(1);
    g->frontsz.push_back(0.17); g->frontstype.push_back(-1);
    g->frontsz.push_back(0.60); g->frontstype.push_back(1);
  }
  f.g.getLayerFrozenstatusByFronts(lf); f1.g.getLayerFrozenstatusByFronts(l1); f0.g.getLayerFrozenstatusByFronts(l0);
  CHECK(lf->frozenfrac == l1->frozenfrac); CHECK(lf->frozenfrac == 1.0); CHECK(l0->frozenfrac > 1.0);
}

TEST_CASE("nonvasc_leafc_cap = 2: value read; 0/1/2 valid, 3 FATAL") {
  Json::Value c2; c2["model_settings"]["nonvasc_leafc_cap"] = 2; CHECK(ModelData(c2).nonvasc_leafc_cap == 2);
  Json::Value c1; c1["model_settings"]["nonvasc_leafc_cap"] = 1; CHECK(ModelData(c1).nonvasc_leafc_cap == 1);
  Json::Value b3; b3["model_settings"]["nonvasc_leafc_cap"] = 3; CHECK(ut::exit_status_of([&] { ModelData m(b3); }) == EXIT_FAILURE);
  Json::Value bm; bm["model_settings"]["nonvasc_leafc_cap"] = -1; CHECK(ut::exit_status_of([&] { ModelData m(bm); }) == EXIT_FAILURE);
}

TEST_CASE("allLeafCapNpp (nonvasc_leafc_cap 2): fixed ceiling leaf C <= max LAI / sla") {
  const double maxlai = 1.9, sla = 0.02;                       // CMT20 PFT3 (feathermoss): ceiling 95 gC m-2
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 10.0, maxlai, sla) == 3.0);              // far below: no cap
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 94.0, maxlai, sla) == doctest::Approx(1.0));   // capped at the room left
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 95.0, maxlai, sla) == 0.0);              // at the ceiling: no growth
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 120.0, maxlai, sla) == 0.0);             // above (legacy state): no growth, no forced loss
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 1.0e-6, maxlai, sla) == 3.0);            // nearly gone: full growth room
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 50.0, 0.0, sla) == 3.0);                 // no ceiling defined: legacy (uncapped)
  CHECK(Vegetation_Bgc::allLeafCapNpp(3.0, 50.0, maxlai, 0.0) == 3.0);
}

TEST_CASE("nonvasc_leafc_cap 2: an all-leaf PFT regrows from a trace and settles below the ceiling; runaway is capped") {
  const double maxlai = 1.9, sla = 0.02, cfall = 0.0258, ceil = maxlai / sla;
  // modest supply: steady state npp/cfall (77.5) is below the ceiling and is reached from a trace of leaf C
  double c = 1.0e-3;
  for (int m = 0; m < 12 * 300; m++) { c += Vegetation_Bgc::allLeafCapNpp(2.0, c, maxlai, sla) - cfall * c; }
  CHECK(c == doctest::Approx(2.0 / cfall).epsilon(1e-6));
  CHECK(c < ceil);
  // runaway supply (legacy would grow without bound): leaf C never exceeds the ceiling, LAI <= max LAI
  c = 1.0;
  double cmax = 0.0;
  for (int m = 0; m < 12 * 300; m++) { c += Vegetation_Bgc::allLeafCapNpp(500.0, c, maxlai, sla) - cfall * c; cmax = std::max(cmax, c); }
  CHECK(cmax <= ceil + 1e-9);
  CHECK(c * sla <= maxlai + 1e-9);
  CHECK(c > 0.9 * ceil);   // and it stays near the ceiling, not collapsing
}

TEST_CASE("nonvasc_leafc_cap 1 unchanged: path (b) helper") {
  CHECK(Vegetation_Bgc::capLeafNpp(5.0, 2.0) == 2.0);
  CHECK(Vegetation_Bgc::capLeafNpp(-3.0, 0.0) == -3.0);
  Vegetation_Bgc vb; CHECK(vb.nonvasc_leafc_cap == 0);
}

}
