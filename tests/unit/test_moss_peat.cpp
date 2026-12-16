// tipmip-moss-peat: moss offset code-change plan, first patch C1+C2+C3 (default off, bit-identical when off).
// C1 peat_moss_decomp (slow moss-litter decay in fibric), C2 peat_nmin_decouple (N mineralization without the
// new peat limits, layer C:N cap peat_nmin_cnmax), C3 peat_anoxia (water table / depth attenuation).
// See include/Soil_Bgc.h and docs/tipmip_moss_peat_C1C2C3.md.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>
#include <cstring>

namespace {
Json::Value pms(const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; }

// Column: 0 moss (no C), 1-2 fibric, 3-5 humic, 6-7 mineral. ts > 0 everywhere unless set.
struct PeatSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n = 8;
  PeatSoil() {
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    // avlnflg 0 / baseline 0: no column-wide netnmin rescale (avlnlost < 0) and no baseline C:N forcing,
    // so per-layer N fluxes can be compared exactly
    sb.nfeed = 1; sb.avlnflg = 0; sb.baseline = 0; sb.n_leach_fix = 1; sb.n_rootless_fix = 2; sb.d2m_transfer_gate = 2;
    sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.bgcpar.fnloss = 0.1; sb.bgcpar.kn2 = 1.0; sb.bgcpar.nmincnsoil = 20.0; sb.calpar.micbnup = 0.5; sb.decay = 0.3;
    sb.bgcpar.rhq10 = 2.0; sb.bgcpar.rhmoistfrozen = 0.01;
    sb.bgcpar.moistmin = 0.0; sb.bgcpar.moistopt = 0.5; sb.bgcpar.moistmax = 1.0;
    cd.m_soil.numsl = n; cd.m_soil.deepthick = 0.1;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < n;
      int t = (i == 0) ? 0 : (i <= 2 ? 1 : (i <= 5 ? 2 : 3));
      double dz = (i == 0) ? 0.02 : (i <= 5 ? 0.04 : 0.1);
      cd.m_soil.type[i] = t; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
      double c = (t == 0) ? 0.0 : 1.0;
      sb.tmp_sois.rawc[i] = c * (100 + 3 * i); sb.tmp_sois.soma[i] = c * (50 + i); sb.tmp_sois.sompr[i] = c * (200 - 5 * i);
      sb.tmp_sois.somcr[i] = c * (300 + 7 * i); sb.tmp_sois.orgn[i] = c * (25 + 0.5 * i);
      sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? 0.002 : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
      bd.m_v2soi.rtlfalfrac[i] = (on && t > 0) ? 0.1 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ts[i] = 3.0; ed.m_sois.frozenfrac[i] = 0.0; ed.m_soid.sws[i] = 0.4;
    }
    sb.tmp_sois.wdebrisc = 40; sb.tmp_sois.wdebrisn = 0.4; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0.0; sb.del_soi2l.avlnlost = 0;
    ed.m_sois.draindepth = 0.0; ed.m_soi2l.qdrain = 0.0; ed.m_soi2l.qover = 0.0; ed.m_sois.watertab = 0.10;
    ed.y_soid.ald = 1.0; cd.d2m_ald_prevyr = 0.0;
    sb.totdzliq = 0; sb.totdzavln = 0;
  }
  PeatSoil& step() { sb.deltac(); sb.deltan(); sb.deltastate(); return *this; }
};
// exact (==) equality of every soil derivative the step produces, per active layer
bool same_dels(const PeatSoil& a, const PeatSoil& b) {
  const auto& x = a.sb; const auto& y = b.sb;
  bool ok = x.del_soi2a.rhwdeb == y.del_soi2a.rhwdeb && x.del_soi2l.avlnlost == y.del_soi2l.avlnlost &&
            x.del_sois.wdebrisc == y.del_sois.wdebrisc && x.del_sois.wdebrisn == y.del_sois.wdebrisn;
  for (int i = 0; i < a.n; ++i) {
    ok = ok && x.del_soi2a.rhrawc[i] == y.del_soi2a.rhrawc[i] && x.del_soi2a.rhsoma[i] == y.del_soi2a.rhsoma[i] &&
         x.del_soi2a.rhsompr[i] == y.del_soi2a.rhsompr[i] && x.del_soi2a.rhsomcr[i] == y.del_soi2a.rhsomcr[i] &&
         x.del_soi2soi.netnmin[i] == y.del_soi2soi.netnmin[i] && x.del_soi2soi.nimmob[i] == y.del_soi2soi.nimmob[i] &&
         x.del_sois.rawc[i] == y.del_sois.rawc[i] && x.del_sois.soma[i] == y.del_sois.soma[i] &&
         x.del_sois.sompr[i] == y.del_sois.sompr[i] && x.del_sois.somcr[i] == y.del_sois.somcr[i] &&
         x.del_sois.orgn[i] == y.del_sois.orgn[i] && x.del_sois.avln[i] == y.del_sois.avln[i] &&
         a.bd.m_soid.rhmoist[i] == b.bd.m_soid.rhmoist[i];
  }
  return ok;
}
}

TEST_SUITE("moss_peat") {

TEST_CASE("peat settings: defaults off, values read, invalid values FATAL") {
  ModelData m0;
  CHECK(m0.peat_moss_decomp == 0); CHECK(m0.peat_moss_kfac == 0.25); CHECK(m0.peat_moss_pools == 1);
  CHECK(m0.peat_nmin_decouple == 0); CHECK(m0.peat_nmin_fdec == 1.0); CHECK(m0.peat_nmin_cnmax == 60.0);
  CHECK(m0.peat_anoxia == 0); CHECK(m0.peat_anox_f == 0.3); CHECK(m0.peat_anox_layers == 1); CHECK(m0.peat_kz == 0.2);
  CHECK(m0.peat_kz_floor == 0.1); CHECK(m0.peat_nmin_cnbase_fib == 0.0); CHECK(m0.peat_nmin_cnbase_hum == 0.0);
  ModelData mj(pms("svp_ice_fix", 0));
  CHECK(mj.peat_moss_decomp == 0); CHECK(mj.peat_nmin_decouple == 0); CHECK(mj.peat_anoxia == 0);
  CHECK(mj.peat_moss_kfac == 0.25); CHECK(mj.peat_nmin_cnmax == 60.0); CHECK(mj.peat_kz == 0.2);
  Soil_Bgc sb; CHECK(sb.peat_moss_decomp == 0); CHECK(sb.peat_nmin_decouple == 0); CHECK(sb.peat_anoxia == 0); CHECK(!sb.peatOn());
  Json::Value c; auto& ms = c["model_settings"];
  ms["peat_moss_decomp"] = 1; ms["peat_moss_kfac"] = 0.1; ms["peat_moss_pools"] = 2; ms["peat_nmin_decouple"] = 1;
  ms["peat_nmin_fdec"] = 0.5; ms["peat_nmin_cnmax"] = 45.0; ms["peat_anoxia"] = 3; ms["peat_anox_f"] = 0.2;
  ms["peat_anox_layers"] = 2; ms["peat_kz"] = 0.35;
  ms["peat_kz_floor"] = 0.05; ms["peat_nmin_cnbase_fib"] = 75.5; ms["peat_nmin_cnbase_hum"] = 31.0;
  ModelData m1(c);
  CHECK(m1.peat_moss_decomp == 1); CHECK(m1.peat_moss_kfac == 0.1); CHECK(m1.peat_moss_pools == 2);
  CHECK(m1.peat_nmin_decouple == 1); CHECK(m1.peat_nmin_fdec == 0.5); CHECK(m1.peat_nmin_cnmax == 45.0);
  CHECK(m1.peat_anoxia == 3); CHECK(m1.peat_anox_f == 0.2); CHECK(m1.peat_anox_layers == 2); CHECK(m1.peat_kz == 0.35);
  CHECK(m1.peat_kz_floor == 0.05); CHECK(m1.peat_nmin_cnbase_fib == 75.5); CHECK(m1.peat_nmin_cnbase_hum == 31.0);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_moss_decomp", 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_moss_decomp", true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_moss_kfac", 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_moss_kfac", 1.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_moss_pools", 3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_nmin_decouple", 0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_nmin_fdec", -0.1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_nmin_cnmax", 5.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_anoxia", 4)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_anox_f", 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_anox_layers", 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_kz", 0.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_kz", "0.2")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_kz_floor", 1.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_kz_floor", -0.1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_nmin_cnbase_fib", -1.0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(pms("peat_nmin_cnbase_hum", 600.0)); }) == EXIT_FAILURE);
}

TEST_CASE("peat helpers: moss factor, water-table factor, depth factor, C:N taper") {
  CHECK(Soil_Bgc::peatMossFactor(0.0, 0.25) == 1.0);
  CHECK(Soil_Bgc::peatMossFactor(0.6, 1.0) == 1.0);
  CHECK(Soil_Bgc::peatMossFactor(1.0, 0.25) == 0.25);
  CHECK(Soil_Bgc::peatMossFactor(0.5, 0.25) == doctest::Approx(1.0 / (0.5 / 0.25 + 0.5)));   // stock-share weighting: 0.4
  CHECK(Soil_Bgc::peatMossFactor(0.5, 0.1) == doctest::Approx(1.0 / 5.5));     // two-pool steady state, gain 5.5 (020ec070: 1.82)
  for (double f : {0.1, 0.35, 0.5, 0.9}) {   // m = stock-weighted k: s*kfac + (1-s), s = two-pool steady-state stock share
    const double kf = 0.1, sm = f / kf, sv = 1.0 - f, sh = sm / (sm + sv);
    CHECK(Soil_Bgc::peatMossFactor(f, kf) == doctest::Approx(sh * kf + (1.0 - sh)).epsilon(1e-14));
    CHECK(Soil_Bgc::peatMossFactor(f, kf) < 1.0 - f * (1.0 - kf));            // always stronger than the flux weighting
  }
  CHECK(Soil_Bgc::peatMossFactor(2.0, 0.25) == 0.25);   // clamped
  CHECK(Soil_Bgc::peatMossFactor(-1.0, 0.25) == 1.0);
  // layer 0.10-0.14 m
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.30, 1.0, 0.3) == 1.0);    // water table below the layer
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.05, 1.0, 0.3) == doctest::Approx(0.3)); // layer below it
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.12, 1.0, 0.3) == doctest::Approx(0.65)); // half below
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.05, 0.0, 0.3) == 1.0);    // frozen (th 0)
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.05, 0.5, 0.3) == doctest::Approx(0.65));
  CHECK(Soil_Bgc::peatWtFactor(0.10, 0.04, 0.05, 1.0, 1.0) == 1.0);    // neutral anox_f
  CHECK(Soil_Bgc::peatDepthFactor(0.0, 0.2, 0.1) == 1.0);
  CHECK(Soil_Bgc::peatDepthFactor(-0.1, 0.2, 0.1) == 1.0);
  CHECK(Soil_Bgc::peatDepthFactor(0.2, 0.2, 0.1) == doctest::Approx(std::exp(-1.0)));
  CHECK(Soil_Bgc::peatDepthFactor(0.2, 0.2, 0.0) == doctest::Approx(std::exp(-1.0)));
  CHECK(Soil_Bgc::peatDepthFactor(0.2, 0.04, 0.1) == 0.1);                    // floor (exp(-5) = 0.0067)
  CHECK(Soil_Bgc::peatDepthFactor(0.2, 0.04, 0.0) == doctest::Approx(std::exp(-5.0)));
  CHECK(Soil_Bgc::peatDepthFactor(0.1, 1e6, 0.1) == doctest::Approx(1.0).epsilon(1e-6));
  CHECK(Soil_Bgc::peatCnTaper(100, 5, 60, 0) == 1.0);        // C:N 20
  CHECK(Soil_Bgc::peatCnTaper(540, 10, 60, 0) == doctest::Approx(1.0)); // C:N 54 = 0.9 cnmax
  CHECK(Soil_Bgc::peatCnTaper(570, 10, 60, 0) == doctest::Approx(0.5)); // C:N 57
  CHECK(Soil_Bgc::peatCnTaper(600, 10, 60, 0) == 0.0);       // at cnmax
  CHECK(Soil_Bgc::peatCnTaper(900, 10, 60, 0) == 0.0);
  CHECK(Soil_Bgc::peatCnTaper(100, 0, 60, 0) == 0.0);        // no orgn: no extra mineralization
  // relative to the base C:N (tipmip-w3): ceiling max(cnmax, base), fade from min(base, 0.9 ceiling) to ceiling
  CHECK(Soil_Bgc::peatCnCeiling(60, 75) == 75.0); CHECK(Soil_Bgc::peatCnCeiling(60, 30) == 60.0); CHECK(Soil_Bgc::peatCnCeiling(60, 0) == 60.0);
  CHECK(Soil_Bgc::peatCnTaper(650, 10, 60, 75) == 1.0);                         // fibric base 75: C:N 65 -> full
  CHECK(Soil_Bgc::peatCnTaper(700, 10, 60, 75) == doctest::Approx(5.0 / 7.5)); // C:N 70, band 67.5-75
  CHECK(Soil_Bgc::peatCnTaper(750, 10, 60, 75) == 0.0);                         // at the base: none
  CHECK(Soil_Bgc::peatCnTaper(300, 10, 60, 30) == 1.0);                         // humic base 30: full at base
  CHECK(Soil_Bgc::peatCnTaper(450, 10, 60, 30) == doctest::Approx(0.5));       // half-way 30-60
  CHECK(Soil_Bgc::peatCnTaper(600, 10, 60, 30) == 0.0);
  CHECK(Soil_Bgc::peatCnTaper(570, 10, 60, 58) == doctest::Approx(0.5));       // base inside the 0.9 band: band 54-60
}

TEST_CASE("switches off, and on with neutral values (kfac 1, anox_f 1), are byte-identical to legacy") {
  PeatSoil a; a.step();
  PeatSoil b; b.sb.peat_nmin_decouple = 1; b.step();               // C2 alone: m = 1, nothing changes
  CHECK(same_dels(a, b));
  PeatSoil c; c.sb.peat_moss_decomp = 1; c.sb.peat_moss_kfac = 1.0; c.sb.peat_moss_pools = 2; c.sb.peat_fmoss = 0.7;
  c.sb.peat_anoxia = 1; c.sb.peat_anox_f = 1.0; c.sb.peat_anox_layers = 2; c.sb.peat_nmin_decouple = 1; c.step();
  CHECK(same_dels(a, c));
  PeatSoil d; d.sb.peat_moss_decomp = 1; d.sb.peat_fmoss = 0.0; d.step();   // no moss litter this month
  CHECK(same_dels(a, d));
  PeatSoil e; e.sb.peat_anoxia = 2; e.sb.peat_kz = 1e6; e.step();          // large kz: equal to 1e-6
  for (int i = 0; i < a.n; ++i) CHECK(e.sb.del_soi2a.rhsomcr[i] == doctest::Approx(a.sb.del_soi2a.rhsomcr[i]).epsilon(1e-6));
}

TEST_CASE("C1: fibric rawc (and soma with pools 2) decays at m_moss x the legacy rate; humic, mineral, wood debris unchanged") {
  PeatSoil a; a.step();
  for (int pools : {1, 2}) {
    CAPTURE(pools);
    PeatSoil b; b.sb.peat_moss_decomp = 1; b.sb.peat_moss_kfac = 0.25; b.sb.peat_moss_pools = pools; b.sb.peat_fmoss = 0.6;
    b.step();
    const double m = Soil_Bgc::peatMossFactor(0.6, 0.25);   // stock-share weighting
    CHECK(m == doctest::Approx(1.0 / (0.6 / 0.25 + 0.4)));
    for (int i = 0; i < a.n; ++i) {
      CAPTURE(i);
      if (a.cd.m_soil.type[i] == 1) {
        CHECK(b.sb.del_soi2a.rhrawc[i] == doctest::Approx(m * a.sb.del_soi2a.rhrawc[i]).epsilon(1e-14));
        CHECK(b.sb.del_soi2a.rhsoma[i] == doctest::Approx((pools == 2 ? m : 1.0) * a.sb.del_soi2a.rhsoma[i]).epsilon(1e-14));
      } else {
        CHECK(b.sb.del_soi2a.rhrawc[i] == a.sb.del_soi2a.rhrawc[i]);
        CHECK(b.sb.del_soi2a.rhsoma[i] == a.sb.del_soi2a.rhsoma[i]);
      }
      CHECK(b.sb.del_soi2a.rhsompr[i] == a.sb.del_soi2a.rhsompr[i]);
      CHECK(b.sb.del_soi2a.rhsomcr[i] == a.sb.del_soi2a.rhsomcr[i]);
      CHECK(b.bd.m_soid.rhmoist[i] == a.bd.m_soid.rhmoist[i]);
    }
    CHECK(b.sb.del_soi2a.rhwdeb == a.sb.del_soi2a.rhwdeb);
    CHECK(b.sb.del_soi2a.rhrawc[1] < a.sb.del_soi2a.rhrawc[1]);
  }
}

TEST_CASE("C1: prepareIntegration sets f_moss from moss death C / first fibric layer litter C") {
  PeatSoil a; a.sb.peat_moss_decomp = 1;
  a.bd.m_v2soi.mossdeathc = 3.0; a.bd.m_v2soi.mossdeathn = 0.03;
  a.bd.m_v2soi.ltrfalcall = 7.0; a.bd.m_v2soi.ltrfalc[I_root] = 2.0; a.bd.m_v2soi.ltrfalnall = 0.2; a.bd.m_v2soi.ltrfaln[I_root] = 0.05;
  a.sb.prepareIntegration(false, false, false);
  // first fibric layer (1): abvlfc 5 + moss 3 + rtlfalfrac 0.1 x 2 = 8.2
  CHECK(a.sb.ltrflc[1] == doctest::Approx(8.2));
  CHECK(a.sb.peat_fmoss == doctest::Approx(3.0 / 8.2));
  PeatSoil b; b.bd.m_v2soi.mossdeathc = 3.0; b.bd.m_v2soi.ltrfalcall = 7.0; b.bd.m_v2soi.ltrfalc[I_root] = 2.0;
  b.sb.prepareIntegration(false, false, false);
  CHECK(b.sb.peat_fmoss == 0.0);   // switch off: never set
}

TEST_CASE("C3 mode 1: thawed organic layers below the water table x anox_f; above, frozen, mineral unchanged") {
  // layers: 0 moss 0-0.02, 1 fib 0.02-0.06, 2 fib 0.06-0.10, 3-5 humic 0.10-0.22, 6-7 mineral
  for (int lays : {1, 2}) {
    CAPTURE(lays);
    PeatSoil a; a.ed.m_sois.watertab = 0.08; a.ed.m_sois.ts[4] = -1.0; a.step();
    PeatSoil b; b.ed.m_sois.watertab = 0.08; b.ed.m_sois.ts[4] = -1.0;
    b.sb.peat_anoxia = 1; b.sb.peat_anox_f = 0.3; b.sb.peat_anox_layers = lays; b.step();
    const double f[8] = {1.0, 1.0, 1.0 - 0.5 * 0.7, 0.3, 1.0, 0.3, lays == 2 ? 0.3 : 1.0, lays == 2 ? 0.3 : 1.0};
    for (int i = 0; i < a.n; ++i) {
      CAPTURE(i);
      CHECK(b.sb.del_soi2a.rhrawc[i] == doctest::Approx(f[i] * a.sb.del_soi2a.rhrawc[i]).epsilon(1e-14));
      CHECK(b.sb.del_soi2a.rhsoma[i] == doctest::Approx(f[i] * a.sb.del_soi2a.rhsoma[i]).epsilon(1e-14));
      CHECK(b.sb.del_soi2a.rhsompr[i] == doctest::Approx(f[i] * a.sb.del_soi2a.rhsompr[i]).epsilon(1e-14));
      CHECK(b.sb.del_soi2a.rhsomcr[i] == doctest::Approx(f[i] * a.sb.del_soi2a.rhsomcr[i]).epsilon(1e-14));
      CHECK(b.bd.m_soid.rhmoist[i] == a.bd.m_soid.rhmoist[i]);
    }
    CHECK(b.sb.del_soi2a.rhwdeb == a.sb.del_soi2a.rhwdeb);   // wood debris keeps the legacy rate
  }
  // water table below the column: factor 1 everywhere (byte-identical)
  PeatSoil a; a.ed.m_sois.watertab = 0.9; a.step();
  PeatSoil b; b.ed.m_sois.watertab = 0.9; b.sb.peat_anoxia = 1; b.sb.peat_anox_layers = 2; b.step();
  CHECK(same_dels(a, b));
}

TEST_CASE("C3 mode 2: humic k x exp(-z_org/kz), fibric and mineral unchanged; mode 3 multiplies both") {
  PeatSoil a; a.ed.m_sois.watertab = 0.08; a.step();
  PeatSoil b; b.ed.m_sois.watertab = 0.08; b.sb.peat_anoxia = 2; b.sb.peat_kz = 0.2; b.step();
  PeatSoil c; c.ed.m_sois.watertab = 0.08; c.sb.peat_anoxia = 3; c.sb.peat_kz = 0.2; c.sb.peat_anox_f = 0.3; c.step();
  const double ztop = 0.02;
  for (int i = 0; i < a.n; ++i) {
    CAPTURE(i);
    const double zm = a.cd.m_soil.z[i] + 0.5 * a.cd.m_soil.dz[i];
    const double f2 = (a.cd.m_soil.type[i] == 2) ? std::exp(-(zm - ztop) / 0.2) : 1.0;
    const double f1 = (i == 2) ? 0.65 : ((a.cd.m_soil.type[i] == 2) ? 0.3 : 1.0);
    CHECK(b.sb.del_soi2a.rhsompr[i] == doctest::Approx(f2 * a.sb.del_soi2a.rhsompr[i]).epsilon(1e-14));
    CHECK(b.sb.del_soi2a.rhrawc[i] == doctest::Approx(f2 * a.sb.del_soi2a.rhrawc[i]).epsilon(1e-14));
    CHECK(c.sb.del_soi2a.rhsomcr[i] == doctest::Approx(f1 * f2 * a.sb.del_soi2a.rhsomcr[i]).epsilon(1e-14));
  }
  CHECK(b.sb.del_soi2a.rhsompr[5] < b.sb.del_soi2a.rhsompr[3] * 1.2);   // deeper humic decays slower per unit C
  CHECK(b.sb.del_soi2a.rhwdeb == a.sb.del_soi2a.rhwdeb);
  // floor (tipmip-w3): kz 0.04, floor 0.1: layers 3-5 at z_org 0.10/0.14/0.18 m -> exp(-2.5)=0.082, 0.030, 0.011 -> all 0.1
  PeatSoil f; f.ed.m_sois.watertab = 0.08; f.sb.peat_anoxia = 2; f.sb.peat_kz = 0.04; f.sb.peat_kz_floor = 0.1; f.step();
  PeatSoil g; g.ed.m_sois.watertab = 0.08; g.sb.peat_anoxia = 2; g.sb.peat_kz = 0.04; g.sb.peat_kz_floor = 0.0; g.step();
  for (int i = 3; i <= 5; ++i) {
    CAPTURE(i);
    const double zo = a.cd.m_soil.z[i] + 0.5 * a.cd.m_soil.dz[i] - ztop;
    CHECK(f.sb.del_soi2a.rhsompr[i] == doctest::Approx(0.1 * a.sb.del_soi2a.rhsompr[i]).epsilon(1e-14));
    CHECK(g.sb.del_soi2a.rhsompr[i] == doctest::Approx(std::exp(-zo / 0.04) * a.sb.del_soi2a.rhsompr[i]).epsilon(1e-12));
  }
  for (int i : {1, 2, 6, 7}) CHECK(f.sb.del_soi2a.rhsompr[i] == a.sb.del_soi2a.rhsompr[i]);
}

TEST_CASE("C2: with C1 on, fibric net N mineralization equals the unlimited (legacy) value; the C:N taper stops it at cnmax") {
  PeatSoil a; a.step();                                                         // legacy
  PeatSoil b; b.sb.peat_moss_decomp = 1; b.sb.peat_fmoss = 1.0; b.step();     // C1 only
  PeatSoil c; c.sb.peat_moss_decomp = 1; c.sb.peat_fmoss = 1.0; c.sb.peat_nmin_decouple = 1; c.step();   // C1 + C2
  PeatSoil h; h.sb.peat_moss_decomp = 1; h.sb.peat_fmoss = 1.0; h.sb.peat_nmin_decouple = 1; h.sb.peat_nmin_fdec = 0.5; h.step();
  for (int i = 1; i <= 2; ++i) {
    CAPTURE(i);
    CHECK(a.sb.del_soi2soi.netnmin[i] > 0.0);
    CHECK(b.sb.del_soi2soi.netnmin[i] < a.sb.del_soi2soi.netnmin[i]);          // C1 alone starves N
    CHECK(c.sb.del_soi2soi.netnmin[i] == doctest::Approx(a.sb.del_soi2soi.netnmin[i]).epsilon(1e-12));
    CHECK(c.sb.del_soi2a.rhrawc[i] == b.sb.del_soi2a.rhrawc[i]);              // C stays slowed
    CHECK(h.sb.del_soi2soi.netnmin[i] > b.sb.del_soi2soi.netnmin[i]);
    CHECK(h.sb.del_soi2soi.netnmin[i] < a.sb.del_soi2soi.netnmin[i]);
  }
  for (int i = 3; i < a.n; ++i) CHECK(c.sb.del_soi2soi.netnmin[i] == a.sb.del_soi2soi.netnmin[i]);  // no C1 there
  // taper: layer 1 at C:N 57 -> half the extra; at C:N 60 and above -> none
  for (double cn : {57.0, 60.0, 75.0}) {
    CAPTURE(cn);
    auto setcn = [cn](PeatSoil& s) { double tc = s.sb.tmp_sois.rawc[1] + s.sb.tmp_sois.soma[1] + s.sb.tmp_sois.sompr[1] + s.sb.tmp_sois.somcr[1];
                                     s.sb.tmp_sois.orgn[1] = tc / cn; };
    PeatSoil b2; setcn(b2); b2.sb.peat_moss_decomp = 1; b2.sb.peat_fmoss = 1.0; b2.step();
    PeatSoil c2; setcn(c2); c2.sb.peat_moss_decomp = 1; c2.sb.peat_fmoss = 1.0; c2.sb.peat_nmin_decouple = 1; c2.step();
    PeatSoil a2; setcn(a2); a2.step();
    const double g = std::max(0.0, std::min(1.0, (60.0 - cn) / 6.0));
    if (a2.sb.del_soi2soi.netnmin[1] > b2.sb.del_soi2soi.netnmin[1]) {
      CHECK(c2.sb.del_soi2soi.netnmin[1] == doctest::Approx(b2.sb.del_soi2soi.netnmin[1]
            + g * (a2.sb.del_soi2soi.netnmin[1] - b2.sb.del_soi2soi.netnmin[1])).epsilon(1e-12));
    } else {
      CHECK(c2.sb.del_soi2soi.netnmin[1] == b2.sb.del_soi2soi.netnmin[1]);
    }
  }
  // immobilization (negative legacy netnmin) is never increased by C2
  PeatSoil bi; for (int i = 0; i < bi.n; ++i) bi.sb.tmp_sois.avln[i] = 100.0;
  bi.sb.peat_moss_decomp = 1; bi.sb.peat_fmoss = 1.0; bi.step();
  PeatSoil ci; for (int i = 0; i < ci.n; ++i) ci.sb.tmp_sois.avln[i] = 100.0;
  ci.sb.peat_moss_decomp = 1; ci.sb.peat_fmoss = 1.0; ci.sb.peat_nmin_decouple = 1; ci.step();
  CHECK(bi.sb.del_soi2soi.netnmin[1] < 0.0);
  CHECK(ci.sb.del_soi2soi.netnmin[1] == bi.sb.del_soi2soi.netnmin[1]);
}

TEST_CASE("C2 N guard: extreme kfac 0.05, N-poor litter, 3000 steps: orgn > 0 and the extra mineralization never takes C:N above cnmax") {
  PeatSoil s;
  s.sb.peat_moss_decomp = 1; s.sb.peat_moss_kfac = 0.05; s.sb.peat_moss_pools = 2; s.sb.peat_fmoss = 1.0;
  s.sb.peat_anoxia = 3; s.sb.peat_anox_f = 0.1; s.sb.peat_kz = 0.05; s.ed.m_sois.watertab = 0.05;
  s.sb.peat_nmin_decouple = 1; s.sb.peat_nmin_cnmax = 60.0;
  s.sb.ltrflc[1] = 4.0; s.sb.ltrfln[1] = 0.04;   // moss litter C:N 100
  for (int i = 1; i <= 2; ++i) {                  // fibric starts at C:N 50, close to the cap
    s.sb.tmp_sois.orgn[i] = (s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i]) / 50.0;
  }
  const double dt = 0.2;
  int capped = 0, extra_steps = 0; double cnmax_seen = 0.0; bool ok_orgn = true, ok_extra = true, ok_cap = true;
  for (int k = 0; k < 3000; ++k) {
    s.step();
    for (int i = 1; i < s.n; ++i) {
      const double tc = s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i];
      const double rhs = s.sb.del_soi2a.rhrawc[i] + s.sb.del_soi2a.rhsoma[i] + s.sb.del_soi2a.rhsompr[i] + s.sb.del_soi2a.rhsomcr[i];
      const double leg = s.sb.getNetmin(s.sb.del_soi2soi.nimmob[i], tc, s.sb.tmp_sois.orgn[i], rhs, s.sb.bgcpar.nmincnsoil,
                                        s.sb.decay, s.sb.calpar.micbnup, s.ed.m_sois.ts[i]);
      const double extra = s.sb.del_soi2soi.netnmin[i] - leg;
      const double cn = tc / s.sb.tmp_sois.orgn[i];
      if (extra < -1e-15) ok_extra = false;
      if (extra > 0.0) extra_steps++;
      if (cn >= 60.0 && extra != 0.0) ok_cap = false;
      if (cn >= 54.0) capped++;
      cnmax_seen = std::max(cnmax_seen, cn);
    }
    for (int i = 0; i < s.n; ++i) {
      s.sb.tmp_sois.rawc[i] += dt * s.sb.del_sois.rawc[i]; s.sb.tmp_sois.soma[i] += dt * s.sb.del_sois.soma[i];
      s.sb.tmp_sois.sompr[i] += dt * s.sb.del_sois.sompr[i]; s.sb.tmp_sois.somcr[i] += dt * s.sb.del_sois.somcr[i];
      s.sb.tmp_sois.orgn[i] += dt * s.sb.del_sois.orgn[i]; s.sb.tmp_sois.avln[i] = std::max(0.0, s.sb.tmp_sois.avln[i] + dt * s.sb.del_sois.avln[i]);
      if (s.cd.m_soil.type[i] > 0 && !(s.sb.tmp_sois.orgn[i] > 0.0)) ok_orgn = false;
    }
  }
  MESSAGE("N guard: max layer C:N " << cnmax_seen << ", layer-steps at >= 0.9 cnmax " << capped << ", layer-steps with extra N min " << extra_steps);
  CHECK(ok_orgn); CHECK(ok_extra); CHECK(ok_cap);
  CHECK(extra_steps > 0);
  CHECK(capped > 0);   // the run reaches the taper, so the cap is exercised
}


TEST_CASE("C2 relative cap (tipmip-w3): fibric base 75 is not shut off above cnmax 60; no extra at or above the ceiling; never below C/ceiling") {
  // fibric (1-2) at C:N 65 (> cnmax 60, < base 75), humic (3-5) at C:N 40 (base 30)
  auto prep = [](PeatSoil& s, bool c2, double bfib, double bhum) {
    for (int i = 1; i < s.n; ++i) {
      const double tc = s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i];
      const int t = s.cd.m_soil.type[i];
      if (t == 1) s.sb.tmp_sois.orgn[i] = tc / 65.0; else if (t == 2) s.sb.tmp_sois.orgn[i] = tc / 40.0;
    }
    s.sb.peat_moss_decomp = 1; s.sb.peat_moss_kfac = 0.1; s.sb.peat_moss_pools = 2; s.sb.peat_fmoss = 0.5;
    s.sb.peat_anoxia = 2; s.sb.peat_kz = 0.08; s.ed.m_sois.watertab = 0.9;
    s.sb.peat_nmin_decouple = c2 ? 1 : 0; s.sb.peat_nmin_cnmax = 60.0;
    s.sb.peat_nmin_cnbase_fib = bfib; s.sb.peat_nmin_cnbase_hum = bhum;
  };
  PeatSoil off; prep(off, false, 0, 0); off.step();
  PeatSoil old; prep(old, true, 0, 0); old.step();        // 020ec070 behaviour: absolute 54-60
  PeatSoil rel; prep(rel, true, 75, 30); rel.step();      // relative cap
  for (int i = 1; i <= 2; ++i) {
    CAPTURE(i);
    CHECK(old.sb.del_soi2soi.netnmin[i] == off.sb.del_soi2soi.netnmin[i]);   // fibric shut off at C:N 65 > 60
    CHECK(rel.sb.del_soi2soi.netnmin[i] > off.sb.del_soi2soi.netnmin[i]);    // relative cap: C2 acts
  }
  for (int i = 3; i <= 5; ++i) {
    CAPTURE(i);
    // humic C:N 40, base 30: weight (60-40)/(60-30) = 2/3 of the excess (old: full, 40 < 54)
    const double ex_old = old.sb.del_soi2soi.netnmin[i] - off.sb.del_soi2soi.netnmin[i];
    const double ex_rel = rel.sb.del_soi2soi.netnmin[i] - off.sb.del_soi2soi.netnmin[i];
    CHECK(ex_old > 0.0);
    CHECK(ex_rel == doctest::Approx(ex_old * 2.0 / 3.0).epsilon(1e-10));
  }
  for (int i = 6; i < rel.n; ++i) CHECK(rel.sb.del_soi2soi.netnmin[i] == off.sb.del_soi2soi.netnmin[i]);   // mineral: m = 1
  // at / above the ceiling: no extra
  PeatSoil hi; prep(hi, true, 75, 30);
  for (int i = 1; i <= 2; ++i) { double tc = hi.sb.tmp_sois.rawc[i] + hi.sb.tmp_sois.soma[i] + hi.sb.tmp_sois.sompr[i] + hi.sb.tmp_sois.somcr[i]; hi.sb.tmp_sois.orgn[i] = tc / 80.0; }
  PeatSoil hioff; prep(hioff, false, 75, 30);
  for (int i = 1; i <= 2; ++i) hioff.sb.tmp_sois.orgn[i] = hi.sb.tmp_sois.orgn[i];
  hi.step(); hioff.step();
  for (int i = 1; i <= 2; ++i) CHECK(hi.sb.del_soi2soi.netnmin[i] == hioff.sb.del_soi2soi.netnmin[i]);
  // long run: extra never takes orgn below totc/ceiling (no N drain), orgn > 0
  PeatSoil s; prep(s, true, 75, 30); s.sb.peat_fmoss = 1.0; s.sb.peat_moss_kfac = 0.05; s.sb.peat_kz = 0.04;
  s.sb.ltrflc[1] = 4.0; s.sb.ltrfln[1] = 0.04;
  const double dt = 0.2; bool ok_room = true, ok_orgn = true; int extra_fib = 0;
  for (int k = 0; k < 3000; ++k) {
    s.step();
    for (int i = 1; i < s.n; ++i) {
      const double tc = s.sb.tmp_sois.rawc[i] + s.sb.tmp_sois.soma[i] + s.sb.tmp_sois.sompr[i] + s.sb.tmp_sois.somcr[i];
      const double rhs = s.sb.del_soi2a.rhrawc[i] + s.sb.del_soi2a.rhsoma[i] + s.sb.del_soi2a.rhsompr[i] + s.sb.del_soi2a.rhsomcr[i];
      const double leg = s.sb.getNetmin(s.sb.del_soi2soi.nimmob[i], tc, s.sb.tmp_sois.orgn[i], rhs, s.sb.bgcpar.nmincnsoil,
                                        s.sb.decay, s.sb.calpar.micbnup, s.ed.m_sois.ts[i]);
      const double extra = s.sb.del_soi2soi.netnmin[i] - leg;
      const double ceil = Soil_Bgc::peatCnCeiling(60.0, s.sb.peatCnBase(i));
      const double room = s.sb.tmp_sois.orgn[i] - tc / ceil;
      if (extra > 1e-15 && extra > room + 1e-12) ok_room = false;
      if (extra > 0.0 && s.cd.m_soil.type[i] == 1) extra_fib++;
    }
    for (int i = 0; i < s.n; ++i) {
      s.sb.tmp_sois.rawc[i] += dt * s.sb.del_sois.rawc[i]; s.sb.tmp_sois.soma[i] += dt * s.sb.del_sois.soma[i];
      s.sb.tmp_sois.sompr[i] += dt * s.sb.del_sois.sompr[i]; s.sb.tmp_sois.somcr[i] += dt * s.sb.del_sois.somcr[i];
      s.sb.tmp_sois.orgn[i] += dt * s.sb.del_sois.orgn[i]; s.sb.tmp_sois.avln[i] = std::max(0.0, s.sb.tmp_sois.avln[i] + dt * s.sb.del_sois.avln[i]);
      if (s.cd.m_soil.type[i] > 0 && !(s.sb.tmp_sois.orgn[i] > 0.0)) ok_orgn = false;
    }
  }
  MESSAGE("relative cap: fibric layer-steps with extra N min " << extra_fib);
  CHECK(ok_room); CHECK(ok_orgn); CHECK(extra_fib > 0);
}

}
