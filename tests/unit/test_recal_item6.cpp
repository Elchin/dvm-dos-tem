// recal item 6 (2026-12-12): AVLN negative-pool fixes F1 and F3 (both default OFF = legacy).
//   F1 model_settings.n_netnmin_rescale_guard 2 -> Soil_Bgc::n_netnmin_rescale_guard (deltan rescale)
//   F3 model_settings.n_extract_limiter 2       -> Soil_Bgc::n_extract_limiter (joint limiter, capped ORGN draw)
// Diagnosis: ~/tem-dev/recal_baseline_prod_20261212/AVLN_NEG_DIAGNOSIS.md; notes:
//   docs_src/RECAL_ITEM6_AVLN_F1F3_2026-12-12.md.
// Refs: as G1/G3 (test_fixes_v5n.cpp): Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992,
//   doi:10.1029/92GB00219; Schimel & Bennett 2004, doi:10.1890/03-8002.
#include "doctest.h"
#include "test_helpers.h"
#include <json/json.h>
#include <cmath>

namespace {
struct Sw6 {   // static switches: always restore legacy after a test
  Sw6(int lim, int guard, double tau) { Soil_Bgc::n_extract_limiter = lim; Soil_Bgc::n_netnmin_rescale_guard = guard; Soil_Bgc::n_extract_tau = tau; }
  ~Sw6() { Soil_Bgc::n_extract_limiter = 0; Soil_Bgc::n_netnmin_rescale_guard = 0; Soil_Bgc::n_extract_tau = 0.2; }
};
struct SoilFix6 {   // same set-up as test_fixes_v5n.cpp SoilNFix5n
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  explicit SoilFix6(double avln, double orgn = 20.0) {
    const int types[6] = {1, 1, 2, 2, 3, 3}; const double dz[6] = {0.05, 0.05, 0.05, 0.05, 0.1, 0.1};
    sb.setCohortData(&cd); sb.setBgcData(&bd); sb.setEnvData(&ed); sb.setFirData(&fd);
    sb.nfeed = 1; sb.bgcpar.som2co2 = 0.2; sb.bgcpar.fsoma = 0.3; sb.bgcpar.fsompr = 0.5; sb.bgcpar.fsomcr = 0.2;
    sb.n_som_move_fix = 1; sb.n_rootless_fix = 0;
    cd.m_soil.numsl = 6; cd.m_soil.deepthick = 0.1; sb.totdzliq = 0.0;
    double z = 0;
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      bool on = i < 6;
      cd.m_soil.type[i] = on ? types[i] : 3; cd.m_soil.dz[i] = on ? dz[i] : 0.1; cd.m_soil.z[i] = z; z += cd.m_soil.dz[i];
      sb.tmp_sois.rawc[i] = 100; sb.tmp_sois.soma[i] = 50; sb.tmp_sois.sompr[i] = 200; sb.tmp_sois.somcr[i] = 300;
      sb.tmp_sois.orgn[i] = orgn; sb.tmp_sois.avln[i] = avln;
      sb.del_soi2a.rhrawc[i] = 3.0; sb.del_soi2a.rhsoma[i] = 0.5; sb.del_soi2a.rhsompr[i] = 0.1; sb.del_soi2a.rhsomcr[i] = 0.01;
      sb.ltrflc[i] = on ? 2.0 : 0.0; sb.ltrfln[i] = on ? 0.1 : 0.0; sb.rtnextract[i] = on ? 0.2 : 0.0;
      sb.del_soi2soi.netnmin[i] = on ? 0.05 : 0.0; bd.m_v2soi.rtlfalfrac[i] = on ? 0.2 : 0.0;
      ed.m_sois.liq[i] = 10.0;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0; sb.del_soi2a.rhwdeb = 0;
    bd.m_a2soi.orgninput = 0; bd.m_a2soi.avlninput = 0; sb.del_soi2l.avlnlost = 0; ed.m_sois.draindepth = 0;
  }
  double dN() { double s = 0; for (int i = 0; i < cd.m_soil.numsl; ++i) s += sb.del_sois.orgn[i] + sb.del_sois.avln[i]; return s; }
  double expected() { double s = 0; for (int i = 0; i < cd.m_soil.numsl; ++i) s += sb.ltrfln[i] - sb.rtnextract[i]; return s; }
};
Json::Value ms(const char* k, Json::Value v) { Json::Value c; c["model_settings"][k] = v; return c; }
}

TEST_SUITE("recal_item6_f1f3") {

TEST_CASE("F1/F3 defaults are legacy (0); value 2 parses; 3 and -1 exit") {
  CHECK(Soil_Bgc::n_extract_limiter == 0); CHECK(Soil_Bgc::n_netnmin_rescale_guard == 0);
  ModelData md; CHECK(md.n_extract_limiter == 0); CHECK(md.n_netnmin_rescale_guard == 0);
  CHECK(ModelData(ms("n_extract_limiter", 2)).n_extract_limiter == 2);
  CHECK(ModelData(ms("n_netnmin_rescale_guard", 2)).n_netnmin_rescale_guard == 2);
  CHECK(ut::exit_status_of([] { ModelData m(ms("n_extract_limiter", 3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms("n_netnmin_rescale_guard", 3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(ms("n_netnmin_rescale_guard", -1)); }) == EXIT_FAILURE);
}

TEST_CASE("F1 rescaleNetNmin guard 2: applies only 0 <= nscale <= 1 (no sign flip, no inflation)") {
  double a[3] = {0.02, -0.08, 0.01};
  CHECK(Soil_Bgc::rescaleNetNmin(a, 3, 0.04, -0.05, 2) < 0.0);       // negative: not applied
  CHECK(a[0] == 0.02); CHECK(a[1] == -0.08); CHECK(a[2] == 0.01);
  double b[2] = {0.03, 0.02};
  CHECK(Soil_Bgc::rescaleNetNmin(b, 2, 0.2, 0.05, 2) == doctest::Approx(4.0));   // > 1: not applied
  CHECK(b[0] == 0.03); CHECK(b[1] == 0.02);
  double c[3] = {0.02, -0.08, 0.01}, l[3] = {0.02, -0.08, 0.01};
  Soil_Bgc::rescaleNetNmin(c, 3, -0.03, -0.05, 2); Soil_Bgc::rescaleNetNmin(l, 3, -0.03, -0.05, 0);
  for (int i = 0; i < 3; ++i) { CHECK(c[i] == l[i]); }               // 0.6: as legacy
}

TEST_CASE("F1 in deltan: fnloss 0, supply short -> legacy rescales (sign flip), guard 2 keeps raw netnmin") {
  auto run = [](int guard, double fnloss, double out[6], double& lost) {
    Sw6 s(0, guard, 0.2);
    SoilFix6 f(0.001);
    f.sb.avlnflg = 1; f.sb.bgcpar.fnloss = fnloss; f.sb.bgcpar.kn2 = 0.004; f.sb.bgcpar.nmincnsoil = 20;
    f.sb.calpar.micbnup = 0.5; f.sb.decay = 0.26; f.sb.totdzavln = 0.0; f.sb.totdzliq = 0.0;
    for (int i = 0; i < 6; ++i) { f.bd.m_soid.knmoist[i] = 1.0; f.ed.m_sois.ts[i] = 5.0; f.sb.rtnextract[i] = 0.5; }
    f.sb.deltan();
    for (int i = 0; i < 6; ++i) out[i] = f.sb.del_soi2soi.netnmin[i];
    lost = f.sb.del_soi2l.avlnlost;
    return f.sb.dg_totnetnmin_raw;
  };
  double l0[6], g2[6], lost0, lost2;
  double tot0 = run(0, 0.0, l0, lost0);
  double tot2 = run(2, 0.0, g2, lost2);
  CHECK(tot0 == tot2);
  double s2 = 0; for (int i = 0; i < 6; ++i) s2 += g2[i];
  CHECK(s2 == doctest::Approx(tot2).epsilon(1e-12));               // guard 2: net mineralisation unchanged
  bool changed = false; for (int i = 0; i < 6; ++i) changed |= (l0[i] != g2[i]);
  CHECK(changed);                                                   // legacy rescaled this case
  CHECK(lost0 == 0.0); CHECK(lost2 == 0.0);
  for (int i = 0; i < 6; ++i) { if (g2[i] != 0.0 && l0[i] != 0.0 && tot2 < 0.0) { CHECK((l0[i] > 0) != (g2[i] > 0)); } }
  double g2b[6], lostb;   // fnloss > 0: never flips sign
  run(2, 0.3, g2b, lostb);
  for (int i = 0; i < 6; ++i) { CHECK(g2b[i] * g2[i] >= 0.0); }
  CHECK(lostb >= 0.0);
}

TEST_CASE("F3 f3JointLimit: ample AVLN -> exact pass-through (bit-identical)") {
  bool act[3] = {true, true, false}; double r[3] = {0.2, 0.3, 0.4}, nm[3] = {-0.05, 0.02, -0.1};
  double A[3] = {5, 5, 0}, O[3] = {10, 10, 10}, rx[3], ro[3];
  CHECK(Soil_Bgc::f3JointLimit(3, act, r, nm, A, O, 0.2, rx, ro) == 0.0);
  for (int i = 0; i < 3; ++i) { CHECK(rx[i] == r[i]); CHECK(ro[i] == 0.0); }
  CHECK(nm[0] == -0.05); CHECK(nm[1] == 0.02); CHECK(nm[2] == -0.1);
}

TEST_CASE("F3 f3JointLimit: AVLN short -> joint sink = G1 knee on extraction + immobilisation; N conserved") {
  const double tau = 0.2;
  bool act[2] = {true, true}; double r[2] = {0.4, 0.1}, nm[2] = {-0.1, -0.1}, A[2] = {0.02, 1.0}, O[2] = {10, 10}, rx[2], ro[2];
  const double s0 = 0.5, k = Soil_Bgc::limitedExtraction(s0, 0.02, tau) / s0;
  CHECK(Soil_Bgc::f3JointLimit(2, act, r, nm, A, O, tau, rx, ro) == 0.0);
  CHECK(rx[0] == doctest::Approx(0.4 * k)); CHECK(nm[0] == doctest::Approx(-0.1 * k));
  CHECK(rx[0] - nm[0] == doctest::Approx(0.02 / tau));               // total AVLN sink at the knee A/tau
  CHECK(rx[0] + ro[0] == doctest::Approx(0.4).epsilon(1e-14));       // extraction unchanged
  CHECK(rx[1] == 0.1); CHECK(nm[1] == -0.1); CHECK(ro[1] == 0.0);    // layer with ample AVLN untouched
}

TEST_CASE("F3 f3JointLimit: empty ORGN in a layer -> moved to other layers within their caps; residual only if column empty") {
  const double tau = 0.2;
  bool act[3] = {true, true, true}; double r[3] = {0.5, 0.0, 0.0}, nm[3] = {0, 0, 0}, A[3] = {0, 0, 0}, O[3] = {0.0, 0.05, 1.0}, rx[3], ro[3];
  CHECK(Soil_Bgc::f3JointLimit(3, act, r, nm, A, O, tau, rx, ro) == 0.0);
  CHECK(rx[0] == 0.0); CHECK(ro[0] == 0.0);
  CHECK(ro[1] <= O[1] / tau + 1e-15); CHECK(ro[2] <= O[2] / tau + 1e-15);
  CHECK(ro[0] + ro[1] + ro[2] == doctest::Approx(0.5).epsilon(1e-14));
  double O2[3] = {0.0, 0.01, 0.02}, r2[3] = {0.5, 0, 0}, nm2[3] = {0, 0, 0};   // headroom 0.15 < 0.5
  double res = Soil_Bgc::f3JointLimit(3, act, r2, nm2, A, O2, tau, rx, ro);
  CHECK(res == doctest::Approx(0.35)); CHECK(rx[0] == doctest::Approx(0.35));
  CHECK(rx[0] + ro[0] + ro[1] + ro[2] == doctest::Approx(0.5).epsilon(1e-14));
}

TEST_CASE("F3 deltastate: off and on-with-ample-AVLN bit-identical to legacy; short AVLN conserves N") {
  SoilFix6 a(5.0); a.sb.deltastate();
  { Sw6 s(2, 0, 0.05); SoilFix6 b(5.0); b.sb.deltastate();
    for (int i = 0; i < 6; ++i) { CHECK(a.sb.del_sois.avln[i] == b.sb.del_sois.avln[i]); CHECK(a.sb.del_sois.orgn[i] == b.sb.del_sois.orgn[i]); } }
  SoilFix6 c(0.004); for (int i = 0; i < 6; ++i) c.sb.del_soi2soi.netnmin[i] = -0.05; c.sb.deltastate();
  Sw6 s(2, 0, 0.05);
  SoilFix6 d(0.004); for (int i = 0; i < 6; ++i) d.sb.del_soi2soi.netnmin[i] = -0.05; d.sb.deltastate();
  CHECK(d.dN() == doctest::Approx(c.dN()).epsilon(1e-12));          // same soil N change as legacy
  for (int i = 0; i < 6; ++i) {
    CAPTURE(i);
    CHECK(d.sb.del_sois.avln[i] >= -(0.004 / 0.05) - 1e-12);         // AVLN sink bounded by A/tau
    CHECK(d.sb.del_sois.avln[i] > c.sb.del_sois.avln[i]);
  }
}

TEST_CASE("F3 mechanism: AVLN and ORGN of a moss-like layer (ORGN 0) never go negative; G1 drives ORGN negative") {
  // two active layers: layer 0 AVLN small, ORGN 0; layer 1 ORGN ample. Extraction in layer 0 only.
  const double tau = 0.2; const int n = 20000; const double h = 1.0 / n;
  double A0 = 0.01, O0 = 0.0, O1 = 50.0, Ag1 = 0.01, Og1 = 0.0, taken = 0;
  for (int k = 0; k < n; ++k) {
    bool act[2] = {true, true}; double r[2] = {0.4, 0.0}, nm[2] = {-0.05, 0.0}, A[2] = {A0, 1.0}, O[2] = {O0, O1}, rx[2], ro[2];
    Soil_Bgc::f3JointLimit(2, act, r, nm, A, O, tau, rx, ro);
    A0 += (nm[0] - rx[0]) * h; O0 += (-nm[0] - ro[0]) * h; O1 -= ro[1] * h; taken += (rx[0] + ro[0] + ro[1]) * h;
    CHECK(A0 >= 0.0); CHECK(O0 >= 0.0);
    double x = Soil_Bgc::limitedExtraction(0.4, Ag1, tau);         // G1: rest from the same layer's ORGN
    Ag1 += (-0.05 * (Ag1 > 0 ? 1 : 0) - x) * h; Og1 += (0.05 * (Ag1 > 0 ? 1 : 0) - (0.4 - x)) * h;
  }
  CHECK(taken == doctest::Approx(0.4).epsilon(1e-9));               // full extraction delivered
  CHECK(Og1 < 0.0);                                                 // G1 has no ORGN cap
}

} // TEST_SUITE
