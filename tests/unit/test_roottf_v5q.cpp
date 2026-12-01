// ROOTTF (section 74): model_settings.roottf_access (0 = off, default, bit-identical; a in (0,1] = N-uptake access of the PFTs in
// roottf_pft_mask to unrooted layers at the thaw front). See include/ModelData.h and include/Vegetation_Bgc.h.
// Refs: thaw-front roots and uptake: Keuper et al. 2017, doi:10.1111/gcb.13804. The weight form, gate and value: no published source.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>
#include <cstring>

namespace {
Json::Value rmsg(const char* k, Json::Value v, int rootless = 2) {
  Json::Value c; c["model_settings"]["n_rootless_fix"] = rootless; c["model_settings"][k] = v; return c;
}
struct RtfCol {   // 8 layers of 0.1 m: layers 0-2 rooted (frootfrac 0.5/0.3/0.2 for PFT 1 and 2), 3-7 unrooted
  CohortData cd; BgcData bd; EnvData ed; Vegetation_Bgc vb;
  double acc, fmin, lmin; int mask;   // the options are statics shared by all columns: each column syncs them before it calls the model
  void sync() { Vegetation_Bgc::roottf_access = acc; Vegetation_Bgc::roottf_pft_mask = mask; Vegetation_Bgc::roottf_fthaw_min = fmin; Vegetation_Bgc::roottf_liq_min = lmin; }
  void gate(bool* g) { sync(); vb.roottfGate(g); }
  ~RtfCol() { Vegetation_Bgc::roottf_access = 0.0; Vegetation_Bgc::roottf_pft_mask = 6; Vegetation_Bgc::roottf_fthaw_min = 0.05; Vegetation_Bgc::roottf_liq_min = 1.0; }
  RtfCol(double a, int ip = 1, int nl = 8) {
    vb.setCohortData(&cd); vb.setBgcData(&bd); vb.setEnvData(&ed); vb.set_nfeed(true);
    vb.ipft = ip; acc = a; mask = 6; fmin = 0.05; lmin = 1.0;
    vb.bgcpar.knuptake = 0.0042; vb.calpar.nmax = 2.5;
    cd.m_soil.numsl = nl; cd.m_veg.nonvascular[ip] = 0; cd.m_vegd.ffoliage[ip] = 1.0;
    const double fr[3] = {0.5, 0.3, 0.2};
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      cd.m_soil.type[i] = 3; cd.m_soil.dz[i] = 0.1; cd.m_soil.z[i] = 0.1 * i;
      for (int p = 0; p < NUM_PFT; ++p) { cd.m_soil.frootfrac[i][p] = (i < 3 && p != 0) ? fr[i] : 0.0; }
      bd.m_sois.avln[i] = (i < nl) ? 0.1 + 0.05 * i : 0.0; bd.m_soid.knmoist[i] = 0.3;
      ed.m_sois.liq[i] = (i < nl) ? 20.0 : 0.0; ed.m_sois.ts[i] = 3.0; ed.m_sois.frozenfrac[i] = 0.0;
      vb.fracnuptake[i] = 0.0;
    }
  }
  RtfCol& thaw(int i, double ts, double ff, double liq) { ed.m_sois.ts[i] = ts; ed.m_sois.frozenfrac[i] = ff; ed.m_sois.liq[i] = liq; return *this; }
  RtfCol& frozen_below(int first) {   // layers >= first fully frozen (no liquid)
    for (int i = first; i < MAX_SOI_LAY; ++i) { thaw(i, -2.0, 1.0, 0.0); } return *this; }
  double run() { sync(); return vb.getNuptake(1.0, 1.0, vb.bgcpar.knuptake, vb.calpar.nmax); }
  double sumfrac() const { double s = 0; for (int i = 0; i < MAX_SOI_LAY; ++i) s += vb.fracnuptake[i]; return s; }
};
struct RtfRestore { double a, f, l; int m; RtfRestore() : a(Vegetation_Bgc::roottf_access), f(Vegetation_Bgc::roottf_fthaw_min), l(Vegetation_Bgc::roottf_liq_min), m(Vegetation_Bgc::roottf_pft_mask) {}
  ~RtfRestore() { Vegetation_Bgc::roottf_access = a; Vegetation_Bgc::roottf_fthaw_min = f; Vegetation_Bgc::roottf_liq_min = l; Vegetation_Bgc::roottf_pft_mask = m; } };
}

TEST_SUITE("roottf_v5q") {

TEST_CASE("defaults: off, mask 6, thresholds, both ModelData constructors") {
  CHECK(Vegetation_Bgc::roottf_access == 0.0); CHECK(Vegetation_Bgc::roottf_pft_mask == 6);
  CHECK(Vegetation_Bgc::roottf_fthaw_min == 0.05); CHECK(Vegetation_Bgc::roottf_liq_min == 1.0);
  ModelData m; CHECK(m.roottf_access == 0.0); CHECK(m.roottf_pft_mask == 6);
  Json::Value c; c["model_settings"]["n_rootless_fix"] = 2; ModelData mj(c);
  CHECK(mj.roottf_access == 0.0); CHECK(mj.roottf_pft_mask == 6); CHECK(mj.roottf_fthaw_min == 0.05); CHECK(mj.roottf_liq_min == 1.0);
}

TEST_CASE("parsing and validation: valid values parse, invalid and rootless-fix mismatch are FATAL") {
  CHECK(ModelData(rmsg("roottf_access", 0.05)).roottf_access == 0.05);
  CHECK(ModelData(rmsg("roottf_access", 1)).roottf_access == 1.0);
  CHECK(ModelData(rmsg("roottf_access", 0)).roottf_access == 0.0);
  CHECK(ModelData(rmsg("roottf_access", 0, 0)).roottf_access == 0.0);   // off with n_rootless_fix 0 is fine
  CHECK(ModelData(rmsg("roottf_pft_mask", 2)).roottf_pft_mask == 2);
  CHECK(ModelData(rmsg("roottf_fthaw_min", 0.2)).roottf_fthaw_min == 0.2);
  CHECK(ModelData(rmsg("roottf_liq_min", 0)).roottf_liq_min == 0.0);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", -0.1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", 1.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", "0.1")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", 0.1, 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_access", 0.1, 1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_pft_mask", -1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_pft_mask", 1024)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_pft_mask", 1.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_fthaw_min", 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_fthaw_min", 1.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(rmsg("roottf_liq_min", -1)); }) == EXIT_FAILURE);
}

TEST_CASE("off (a = 0): getNuptake and fracnuptake bit-identical to a column that never heard of the option; gate empty") {
  RtfCol off(0.0), ref(0.0);
  ref.mask = 0; ref.fmin = 0.9; ref.lmin = 1e9;   // irrelevant when a = 0
  const double u0 = off.run(), u1 = ref.run();
  CHECK(std::memcmp(&u0, &u1, sizeof(double)) == 0);
  for (int i = 0; i < MAX_SOI_LAY; ++i) { CHECK(std::memcmp(&off.vb.fracnuptake[i], &ref.vb.fracnuptake[i], sizeof(double)) == 0); CHECK(!off.vb.rtf_gate[i]); }
  off.thaw(3, 0.0, 0.5, 5.0); bool g[MAX_SOI_LAY]; off.gate(g); for (int i = 0; i < MAX_SOI_LAY; ++i) CHECK(!g[i]);
}

TEST_CASE("gate: unrooted layers at the front only (front layer and the layer above), state based") {
  RtfRestore rs; bool g[MAX_SOI_LAY];
  // fully thawed to layer 4, layer 5 partly thawed (f 0.4), 6+ frozen: front = 5, gate = {4, 5}
  { RtfCol c(0.1); c.frozen_below(6); c.thaw(5, 0.0, 0.6, 8.0); c.gate(g);
    for (int i = 0; i < 8; ++i) { CAPTURE(i); CHECK(g[i] == (i == 4 || i == 5)); } }
  // thaw shallower than the roots (layers 0-1 thawed only): no gate
  { RtfCol c(0.1); c.frozen_below(2); c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  // thaw front inside the rooted zone (layer 2 partly thawed, 3+ frozen): no gate (layer 2 is rooted)
  { RtfCol c(0.1); c.frozen_below(3); c.thaw(2, 0.0, 0.5, 5.0); c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  // fully thawed column: front = last layer (7), gate = {6, 7}
  { RtfCol c(0.1); c.gate(g); for (int i = 0; i < 8; ++i) CHECK(g[i] == (i == 6 || i == 7)); }
  // thawed fraction below the threshold and liquid below the minimum do not count
  { RtfCol c(0.1); c.frozen_below(6); c.thaw(5, 0.0, 0.97, 8.0); c.gate(g); CHECK(!g[5]); CHECK(g[4]); CHECK(g[3]); CHECK(!g[2]); }   // front = 4: {3, 4}
  { RtfCol c(0.1); c.frozen_below(6); c.thaw(5, 0.0, 0.5, 0.5); c.gate(g); CHECK(!g[5]); CHECK(g[4]); CHECK(g[3]); }
  // PFT mask: PFT 0 (not in mask 6), PFT 3 (not in mask), PFT 2 in mask; nonvascular excluded
  { RtfCol c(0.1, 0); c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  { RtfCol c(0.1, 3); c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  { RtfCol c(0.1, 2); c.gate(g); CHECK(g[7]); }
  { RtfCol c(0.1, 1); c.cd.m_veg.nonvascular[1] = 1; c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  // a PFT with no roots at all gets no access
  { RtfCol c(0.1, 1); for (int i = 0; i < MAX_SOI_LAY; ++i) c.cd.m_soil.frootfrac[i][1] = 0.0; c.gate(g); for (int i = 0; i < 8; ++i) CHECK(!g[i]); }
  // missing frozenfrac (MISSING_D): legacy indicator from ts
  { RtfCol c(0.1); c.frozen_below(6); c.thaw(5, 1.0, MISSING_D, 8.0); c.gate(g); CHECK(g[5]); CHECK(g[4]); }
}

TEST_CASE("weights: demand unchanged, normalised, deep share = a AVLN liq / (rooted weights + deep weights), cap by AVLN = 0 weight") {
  RtfCol off(0.0), on(0.05);
  off.frozen_below(6); on.frozen_below(6); off.thaw(5, 0.0, 0.6, 8.0); on.thaw(5, 0.0, 0.6, 8.0);
  const double d0 = off.run(), d1 = on.run();
  CHECK(d0 == d1);   // demand uses the root zone only: unchanged
  CHECK(off.sumfrac() == doctest::Approx(1.0)); CHECK(on.sumfrac() == doctest::Approx(1.0));
  double wr = 0; for (int i = 0; i < 3; ++i) wr += 0.5 * 0 + off.cd.m_soil.frootfrac[i][1] * off.bd.m_sois.avln[i] * off.ed.m_sois.liq[i];
  const double wd = 0.05 * (on.bd.m_sois.avln[4] * on.ed.m_sois.liq[4] + on.bd.m_sois.avln[5] * on.ed.m_sois.liq[5]);
  CHECK(on.vb.fracnuptake[4] + on.vb.fracnuptake[5] == doctest::Approx(wd / (wr + wd)));
  CHECK(on.vb.fracnuptake[0] == doctest::Approx(off.vb.fracnuptake[0] * wr / (wr + wd)));
  CHECK(on.vb.rtf_gate[4]); CHECK(on.vb.rtf_gate[5]); CHECK(!on.vb.rtf_gate[3]); CHECK(!on.vb.rtf_gate[0]);
  for (int i = 0; i < 4; ++i) CHECK(off.vb.fracnuptake[i + 4] == 0.0);
  // a gated layer without AVLN or liquid gets weight 0 (no negative or NaN weight)
  RtfCol z(0.05); z.frozen_below(6); z.thaw(5, 0.0, 0.6, 8.0); z.bd.m_sois.avln[5] = 0.0; z.bd.m_sois.avln[4] = -1e-12;
  z.run(); CHECK(z.vb.fracnuptake[5] == 0.0); CHECK(z.vb.fracnuptake[4] == 0.0); CHECK(z.sumfrac() == doctest::Approx(1.0));
  // linearity: a x 2 doubles the deep weight relative to the rooted weights
  RtfCol on2(0.10); on2.frozen_below(6); on2.thaw(5, 0.0, 0.6, 8.0); on2.run();
  const double r1 = on.vb.fracnuptake[5] / on.vb.fracnuptake[0], r2 = on2.vb.fracnuptake[5] / on2.vb.fracnuptake[0];
  CHECK(r2 == doctest::Approx(2.0 * r1));
}

TEST_CASE("N conservation: sum of the layer extraction = uptake with and without the access; deep layer receives its share") {
  for (double a : {0.0, 0.02, 0.5, 1.0}) {
    CAPTURE(a);
    RtfCol c(a); c.frozen_below(6); c.thaw(5, 0.0, 0.6, 8.0);
    for (int i = 0; i < NUM_PFT_PART; ++i) { c.bd.m_vegs.c[i] = 1; c.bd.m_vegs.strn[i] = 0.1; c.bd.m_soi2v.snuptake[i] = 0; c.bd.m_v2soi.ltrfalc[i] = 0; c.bd.m_v2soi.ltrfaln[i] = 0; c.bd.m_a2v.ingpp[i] = 0; c.bd.m_a2v.innpp[i] = 0; c.bd.m_a2v.gpp[i] = 0; c.bd.m_a2v.npp[i] = 0; c.bd.m_v2a.rg[i] = 0; c.bd.m_v2a.rm[i] = 0; c.bd.m_v2v.nmobil[i] = 0; c.bd.m_v2v.nresorb[i] = 0; }
    c.bd.m_vegs.labn = 0.1; c.bd.m_soi2v.lnuptake = 0.3;
    c.run();
    c.sync(); c.vb.afterIntegration();
    double tot = 0; for (int i = 0; i < 8; ++i) tot += c.bd.m_soi2v.nextract[i];
    CHECK(tot == doctest::Approx(0.3).epsilon(1e-12));
    double deep = c.bd.m_soi2v.nextract[4] + c.bd.m_soi2v.nextract[5];
    if (a == 0.0) { CHECK(deep == 0.0); } else { CHECK(deep > 0.0); }
    for (int i = 6; i < 8; ++i) CHECK(c.bd.m_soi2v.nextract[i] == 0.0);   // frozen, not gated
  }
}

TEST_CASE("access never touches root C, root fractions or the demand: frootfrac and getNuptake inputs unchanged") {
  RtfCol on(0.3); on.frozen_below(6); on.thaw(5, 0.0, 0.6, 8.0);
  double before[MAX_SOI_LAY][NUM_PFT]; std::memcpy(before, on.cd.m_soil.frootfrac, sizeof(before));
  on.run();
  CHECK(std::memcmp(before, on.cd.m_soil.frootfrac, sizeof(before)) == 0);
}

}
