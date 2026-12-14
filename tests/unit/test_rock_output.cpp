// tipmip: rock (bedrock) layer outputs TROCK, ROCKDEPTH, ROCKDZ (output only).
// Expected values come from the model's own bookkeeping: the monthly TROCK is the mean of
// the days EnvData stores, the yearly TROCK the mean of the months, the geometry is the
// rock layers' own z/dz, and the NetCDF file gets a "rocklayer" dimension of MAX_ROC_LAY.
// Refs: no published source; rationale: output bookkeeping (see include/RockOutput.h and
// docs/tipmip_rock_temperature_output.md).
#include "doctest.h"
#include "test_helpers.h"
#include "RockOutput.h"
#include <cstdio>
#include <fstream>
#include <netcdf.h>

TEST_SUITE("rock_output") {

TEST_CASE("is_rock_var names exactly TROCK, ROCKDEPTH, ROCKDZ") {
  CHECK(rockout::is_rock_var("TROCK"));
  CHECK(rockout::is_rock_var("ROCKDEPTH"));
  CHECK(rockout::is_rock_var("ROCKDZ"));
  CHECK_FALSE(rockout::is_rock_var("TLAYER"));
  CHECK_FALSE(rockout::is_rock_var("LAYERDZ"));
  CHECK_FALSE(rockout::is_rock_var("trock"));
  CHECK_FALSE(rockout::is_rock_var(""));
}

TEST_CASE("layer constants: 5 rock layers of 2, 4, 8, 16, 20 m = 50 m (Ground soilparent.thick)") {
  CHECK(MAX_ROC_LAY == 5);
  double s = 0.0; for (int i = 0; i < MAX_ROC_LAY; ++i) s += ROCKTHICK[i];
  CHECK(s == 50.0);
  SoilParent sp; sp.updateThicknesses(50.0);
  CHECK(sp.num == MAX_ROC_LAY);
  for (int i = 0; i < MAX_ROC_LAY; ++i) CHECK(sp.dz[i] == ROCKTHICK[i]);
}

TEST_CASE("rock_geometry: z/dz of rock layers only, top to bottom; missing slots keep fill") {
  // soil-like layer (not rock) on top, then 3 rock layers
  ParentLayer soil(0.5); soil.isRock = false; soil.z = 0.0;
  ParentLayer r1(2.0), r2(4.0), r3(8.0);
  r1.z = 0.5; r2.z = 2.5; r3.z = 6.5;
  soil.nextl = &r1; r1.nextl = &r2; r2.nextl = &r3; r3.nextl = nullptr;
  double z[MAX_ROC_LAY], dz[MAX_ROC_LAY];
  CHECK(rockout::rock_geometry(&soil, z, dz, -9999.0) == 3);
  CHECK(z[0] == 0.5); CHECK(z[1] == 2.5); CHECK(z[2] == 6.5);
  CHECK(dz[0] == 2.0); CHECK(dz[1] == 4.0); CHECK(dz[2] == 8.0);
  CHECK(z[3] == -9999.0); CHECK(dz[4] == -9999.0);
  CHECK(rockout::rock_geometry(nullptr, z, dz, -9999.0) == 0);
  CHECK(z[0] == -9999.0);
}

TEST_CASE("EnvData: daily_trock stores the day, m_sois.trock = monthly mean, y_sois.trock = yearly mean") {
  CohortData cd; EnvData ed; ed.cd = &cd; cd.d_snow.numsnwl = 0; cd.m_soil.numsl = 0;
  ed.grnd_beginOfYear();
  double ysum[MAX_ROC_LAY] = {0};
  for (int m = 0; m < 12; ++m) {
    const int dinm = DINM[m];
    ed.grnd_beginOfMonth();
    double msum[MAX_ROC_LAY] = {0};
    for (int d = 0; d < dinm; ++d) {
      for (int i = 0; i < MAX_ROC_LAY; ++i) {
        ed.d_sois.trock[i] = -5.0 + (4.0 / (i + 1)) * std::sin(2 * M_PI * (DOYINDFST[m] + d) / 365.0) + 0.01 * i;
        msum[i] += ed.d_sois.trock[i] / dinm;
      }
      ed.grnd_endOfDay(dinm, DOYINDFST[m] + d);
      for (int i = 0; i < MAX_ROC_LAY; ++i) CHECK(ed.daily_trock[d][i] == ed.d_sois.trock[i]);
    }
    for (int i = 0; i < MAX_ROC_LAY; ++i) {
      CHECK(ed.m_sois.trock[i] == msum[i]);   // same order of operations -> bit-equal
      ysum[i] += ed.m_sois.trock[i] / 12.;
    }
    ed.grnd_endOfMonth(m);
  }
  for (int i = 0; i < MAX_ROC_LAY; ++i) CHECK(ed.y_sois.trock[i] == ysum[i]);
  // damped amplitude with depth in the synthetic signal is preserved by the means
  CHECK(std::fabs(ed.y_sois.trock[0] - ed.y_sois.trock[4]) < 1.0);
}

TEST_CASE("EnvData: a missing day makes the monthly and yearly TROCK missing (no -9999 averaging)") {
  CohortData cd; EnvData ed; ed.cd = &cd; cd.d_snow.numsnwl = 0; cd.m_soil.numsl = 0;
  ed.grnd_beginOfYear(); ed.grnd_beginOfMonth();
  for (int d = 0; d < 31; ++d) {
    for (int i = 0; i < MAX_ROC_LAY; ++i) ed.d_sois.trock[i] = (i == 4 && d == 10) ? MISSING_D : -3.0;
    ed.grnd_endOfDay(31, d);
  }
  for (int i = 0; i < 4; ++i) CHECK(ed.m_sois.trock[i] == doctest::Approx(-3.0).epsilon(1e-14));
  CHECK(ed.m_sois.trock[4] == MISSING_D);
  ed.grnd_endOfMonth(0);
  CHECK(ed.y_sois.trock[4] == MISSING_D);
  CHECK(ed.y_sois.trock[0] == doctest::Approx(-0.25).epsilon(1e-14));  // one month so far: -3/12
}

TEST_CASE("create_netCDF_output_files: TROCK/ROCKDEPTH/ROCKDZ get (time, rocklayer=5, y, x); TLAYER keeps layer") {
  char tmpl[] = "/tmp/ut_rock_XXXXXX";
  REQUIRE(mkdtemp(tmpl) != nullptr);
  const std::string dir = std::string(tmpl) + "/";
  {
    std::ofstream f(dir + "spec.csv");
    f << "Name,Description,Units,Yearly,Monthly,Daily,PFT,Compartments,Layers,Data Type,Placeholder\n"
      << "TROCK,Temperature by rock layer,degree_C,,m,,invalid,invalid,forced,double,\n"
      << "ROCKDEPTH,Depth to top of rock layer,m,y,,invalid,invalid,invalid,forced,double,\n"
      << "ROCKDZ,Rock layer thickness,m,,,invalid,invalid,invalid,forced,double,\n"   // off: no file
      << "TLAYER,Temperature by layer,degree_C,,m,invalid,invalid,invalid,forced,double,\n";
  }
  ModelData md;
  md.output_dir = dir; md.output_spec_file = dir + "spec.csv";
  md.create_netCDF_output_files(2, 3, "eq", 4, false);

  auto dims_of = [](const std::string& path, const char* var) {
    std::vector<std::pair<std::string, size_t>> out;
    int ncid, vid, nd, dimids[NC_MAX_VAR_DIMS];
    if (nc_open(path.c_str(), NC_NOWRITE, &ncid) != NC_NOERR) return out;
    if (nc_inq_varid(ncid, var, &vid) == NC_NOERR) {
      nc_inq_varndims(ncid, vid, &nd); nc_inq_vardimid(ncid, vid, dimids);
      for (int i = 0; i < nd; ++i) { char nm[NC_MAX_NAME + 1]; size_t len; nc_inq_dim(ncid, dimids[i], nm, &len); out.push_back({nm, len}); }
    }
    nc_close(ncid);
    return out;
  };
  auto tr = dims_of(dir + "TROCK_monthly_eq.nc", "TROCK");
  REQUIRE(tr.size() == 4);
  CHECK(tr[0].first == "time"); CHECK(tr[0].second == 48u);
  CHECK(tr[1].first == "rocklayer"); CHECK(tr[1].second == (size_t)MAX_ROC_LAY);
  CHECK(tr[2].second == 2u); CHECK(tr[3].second == 3u);
  auto rz = dims_of(dir + "ROCKDEPTH_yearly_eq.nc", "ROCKDEPTH");
  REQUIRE(rz.size() == 4);
  CHECK(rz[0].second == 4u); CHECK(rz[1].first == "rocklayer");
  auto tl = dims_of(dir + "TLAYER_monthly_eq.nc", "TLAYER");
  REQUIRE(tl.size() == 4);
  CHECK(tl[1].first == "layer"); CHECK(tl[1].second == (size_t)MAX_SOI_LAY);
  std::ifstream off(dir + "ROCKDZ_yearly_eq.nc"), off2(dir + "ROCKDZ_monthly_eq.nc");
  CHECK_FALSE(off.good()); CHECK_FALSE(off2.good());
}

} // TEST_SUITE
