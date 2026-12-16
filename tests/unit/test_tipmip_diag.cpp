// tipmip-diag switches (TIPMIP spin restart problems, 2026-12-16): swe_cap_mm, front_null_guard, nonvasc_leafc_cap.
// swe_cap_mm and nonvasc_leafc_cap default off; front_null_guard default ON. See include/ModelData.h.
#include "doctest.h"
#include "test_helpers.h"
#include <cmath>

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

}
