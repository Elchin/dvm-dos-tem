// WINTERN (section 83): default-off winter (frozen-layer) N mineralisation, v1 (include/WinterNmin.h, Soil_Bgc::deltan).
// model_settings.winter_nmin (0 off, 1 frozen part of all layers, 2 seasonally frozen layers only), winter_nimmob_mode (0 frozen scalar =
// rhmoistfrozen, 1 as-is knmoist/liquid = max release). Tests: identity-off, validation, per-layer N conservation, no AVLN accumulation
// below the max thaw depth, frozen immobilisation uses the rhmoistfrozen scalar.
// Refs: Natali et al. 2019, doi:10.1038/s41558-019-0592-8 (winter respiration); Schimel & Bennett 2004, doi:10.1890/03-8002.
#include "doctest.h"
#include "test_helpers.h"
#include "WinterNmin.h"
#include <json/json.h>
#include <cmath>
#include <memory>

namespace {
struct WinnGuard { ~WinnGuard() { winn::mode = 0; winn::nimmob_mode = 0; } };
struct WnSoil {
  CohortData cd; BgcData bd; EnvData ed; FirData fd; Soil_Bgc sb;
  int n;
  explicit WnSoil(int nl = 6) : n(nl) {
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
      bool on = i < nl;
      int t = (i == 0) ? 1 : (i <= 2 ? 2 : 3);
      double dz = (i <= 2) ? 0.05 : 0.1;
      cd.m_soil.type[i] = t; cd.m_soil.dz[i] = dz; cd.m_soil.z[i] = z; z += dz;
      sb.bgcpar.kdrawc[i] = 0.05; sb.bgcpar.kdsoma[i] = 0.02; sb.bgcpar.kdsompr[i] = 0.005; sb.bgcpar.kdsomcr[i] = 0.0005;
      sb.tmp_sois.rawc[i] = 100 + 3 * i; sb.tmp_sois.soma[i] = 50 + i; sb.tmp_sois.sompr[i] = 200 - 5 * i; sb.tmp_sois.somcr[i] = 300 + 7 * i;
      sb.tmp_sois.orgn[i] = 20 + 0.5 * i; sb.tmp_sois.avln[i] = on ? 0.4 : 0.0; bd.m_sois.avln[i] = on ? 0.4 : 0.0;
      sb.ltrflc[i] = 0; sb.ltrfln[i] = 0; sb.rtnextract[i] = on ? 0.002 : 0.0; bd.m_soi2v.nextract[i] = sb.rtnextract[i];
      bd.m_v2soi.rtlfalfrac[i] = on ? 0.5 : 0.0; bd.m_soid.knmoist[i] = 0.5;
      ed.m_sois.liq[i] = on ? 20.0 : 0.0; ed.m_sois.ts[i] = 2.0; ed.m_sois.frozenfrac[i] = 0.0; ed.m_soid.sws[i] = 0.4;
    }
    sb.tmp_sois.wdebrisc = 0; sb.tmp_sois.wdebrisn = 0; sb.d2wdebrisc = 0; sb.d2wdebrisn = 0;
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
  WnSoil& lay(int i, double ts, double ff, double sws) { ed.m_sois.ts[i] = ts; ed.m_sois.frozenfrac[i] = ff; ed.m_soid.sws[i] = sws; return *this; }
  double totc(int i) const { return sb.tmp_sois.rawc[i] + sb.tmp_sois.soma[i] + sb.tmp_sois.sompr[i] + sb.tmp_sois.somcr[i]; }
  double rhsum(int i) const { return sb.del_soi2a.rhrawc[i] + sb.del_soi2a.rhsoma[i] + sb.del_soi2a.rhsompr[i] + sb.del_soi2a.rhsomcr[i]; }
  double netn(int i) const { return sb.del_soi2soi.netnmin[i]; }
  double dorgn(int i) const { return sb.del_sois.orgn[i]; }
  double davln(int i) const { return sb.del_sois.avln[i]; }
  // expected frozen-part net N of layer i (weight w, demand mode nm) from the pure helpers and the unchanged getNimmob/getNetmin
  double expFz(int i, double w, int nm) {
    const double rh = rhsum(i) * (1.0 - sb.tfd_thawshare[i]) * w;
    const double nimm = sb.getNimmob(winn::nimmobWater(nm, ed.m_sois.liq[i], ed.m_sois.ice[i]), totc(i), sb.tmp_sois.orgn[i], sb.tmp_sois.avln[i],
                                     winn::nimmobKsoil(nm, bd.m_soid.knmoist[i], sb.bgcpar.rhmoistfrozen), sb.bgcpar.kn2);
    return sb.getNetmin(nimm, totc(i), sb.tmp_sois.orgn[i], rh, sb.bgcpar.nmincnsoil, sb.decay, sb.calpar.micbnup, 1.0);
  }
};
// layers 0,1 thawed; 2..5 fully frozen (liq 0, ice 20); permafrost table (ALD) at zt
std::unique_ptr<WnSoil> mk(int m, int nm, double zt = 0.2, double rmf = 0.05) {
  winn::mode = m; winn::nimmob_mode = nm;
  auto p = std::make_unique<WnSoil>();
  p->sb.bgcpar.rhmoistfrozen = rmf; p->ed.y_soid.ald = zt; p->cd.d2m_ald_prevyr = 0.0;
  for (int i = 0; i < 6; ++i) {
    const bool fz = i >= 2;
    p->lay(i, fz ? -5.0 : 2.0, fz ? 1.0 : 0.0, 0.3);
    p->ed.m_sois.liq[i] = fz ? 0.0 : 20.0; p->ed.m_sois.ice[i] = fz ? 20.0 : 0.0;
  }
  p->sb.deltac(); p->sb.deltan(); p->sb.deltastate();
  return p;
}
Json::Value cfg(Json::Value m, Json::Value nm = Json::nullValue, int tfd = 1, int nts = 0) {
  Json::Value c; c["model_settings"]["thawfrac_decomp"] = tfd; c["model_settings"]["nimmob_thawshare"] = nts;
  if (!m.isNull()) c["model_settings"]["winter_nmin"] = m;
  if (!nm.isNull()) c["model_settings"]["winter_nimmob_mode"] = nm;
  return c;
}
}

TEST_SUITE("winter_nmin_s83") {

TEST_CASE("identity-off: key absent / 0 leave deltan exactly legacy (frozen layers 0, thawed layers the legacy getNetmin), defaults 0") {
  WinnGuard g;
  winn::mode = 2; winn::nimmob_mode = 1;
  { Json::Value c; c["model_settings"]["thawfrac_decomp"] = 1; ModelData m(c); }   // key absent resets the process-wide switches
  CHECK(winn::mode == 0); CHECK(winn::nimmob_mode == 0);
  { ModelData m(cfg(0)); CHECK(winn::mode == 0); CHECK(winn::nimmob_mode == 0); }
  for (int nmv : {0, 1}) {   // winter_nimmob_mode alone does nothing while winter_nmin is 0
    auto p = mk(0, nmv);
    for (int i = 0; i < 6; ++i) {
      CAPTURE(i);
      const double ts_gate = (p->sb.tfd_thawshare[i] > 0.0) ? 1.0 : p->ed.m_sois.ts[i];
      const double legacy = p->sb.getNetmin(p->sb.del_soi2soi.nimmob[i], p->totc(i), p->sb.tmp_sois.orgn[i], p->rhsum(i) * p->sb.tfd_thawshare[i],
                                            p->sb.bgcpar.nmincnsoil, p->sb.decay, p->sb.calpar.micbnup, ts_gate);
      CHECK(p->netn(i) == legacy);
      if (i >= 2) { CHECK(p->netn(i) == 0.0); CHECK(p->rhsum(i) > 0.0); CHECK(p->sb.tfd_thawshare[i] == 0.0); }   // frozen C is respired, its N is not mineralised (legacy)
    }
  }
}

TEST_CASE("validation: winter_nmin integer 0/1/2, winter_nimmob_mode 0/1, thawfrac_decomp 1 needed, nimmob_thawshare 2 incompatible with demand mode 0") {
  WinnGuard g;
  for (int v : {0, 1, 2}) { ModelData m(cfg(v)); CHECK(winn::mode == v); CHECK(winn::nimmob_mode == 0); }
  { ModelData m(cfg(2, 1)); CHECK(winn::mode == 2); CHECK(winn::nimmob_mode == 1); }
  { ModelData m(cfg(2, 1, 1, 2)); CHECK(winn::mode == 2); CHECK(winn::nimmob_mode == 1); }   // max-release bound may combine with nimmob_thawshare 2
  { ModelData m(cfg(0, 1, 0)); CHECK(winn::mode == 0); }                                      // off: nothing else is required
  CHECK(ut::exit_status_of([] { ModelData m(cfg(1, Json::nullValue, 0)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(2, Json::nullValue, 1, 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(3)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(-1)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(0.5)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(true)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg("1")); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(1, 2)); }) == EXIT_FAILURE);
  CHECK(ut::exit_status_of([] { ModelData m(cfg(1, "0")); }) == EXIT_FAILURE);
  int m = 7, nm = 7;
  CHECK(winn::parse(Json::Value(Json::objectValue), 0, 0, m, nm) == "");   // pure parse: absent = off
  CHECK(m == 0); CHECK(nm == 0);
  CHECK(winn::layerWeight(0, 1.0) == 0.0); CHECK(winn::layerWeight(1, 0.0) == 1.0);
  CHECK(winn::layerWeight(2, 0.25) == 0.25); CHECK(winn::layerWeight(2, -0.5) == 0.0); CHECK(winn::layerWeight(2, 3.0) == 1.0);
}

TEST_CASE("winter_nmin 1: frozen layers get the specified net N (rhmoistfrozen scalar); thawed layers unchanged; per-layer N conserved") {
  WinnGuard g;
  auto off = mk(0, 0), on = mk(1, 0);
  for (int i = 0; i < 6; ++i) {
    CAPTURE(i);
    if (i < 2) { CHECK(on->netn(i) == off->netn(i)); CHECK(on->davln(i) == off->davln(i)); CHECK(on->dorgn(i) == off->dorgn(i)); continue; }
    const double fz = on->expFz(i, 1.0, 0);
    CHECK(fz > 0.0);   // net mineralisation (ORGN N:C 0.05 above the microbial demand)
    CHECK(on->netn(i) == off->netn(i) + fz);
    CHECK(on->davln(i) - off->davln(i) == doctest::Approx(fz).epsilon(1e-9));
    CHECK(on->dorgn(i) - off->dorgn(i) == doctest::Approx(-fz).epsilon(1e-9));
    CHECK((on->dorgn(i) - off->dorgn(i)) + (on->davln(i) - off->davln(i)) == doctest::Approx(0.0).epsilon(1e-12));   // ORGN + AVLN of the layer unchanged
  }
}

TEST_CASE("winter_nmin 2: layer weight = fraction above the permafrost table; no AVLN accumulation below the max thaw depth") {
  WinnGuard g;
  const double zt = 0.2;   // layers: 2 = [0.10,0.15] above, 3 = [0.15,0.25] half, 4 = [0.25,0.35] and 5 = [0.35,0.45] below
  auto off = mk(0, 0, zt), on = mk(2, 0, zt), all = mk(1, 0, zt);
  CHECK(on->netn(2) == all->netn(2));                                         // fully above the table: weight 1 = winter_nmin 1
  const double w3 = Soil_Bgc::fracAboveDepth(on->cd.m_soil.z[3], on->cd.m_soil.dz[3], zt);
  CHECK(w3 == doctest::Approx(0.5).epsilon(1e-12));
  const double fz3 = on->expFz(3, w3, 0);
  CHECK(on->netn(3) == off->netn(3) + fz3);                                   // straddling layer: half
  CHECK(fz3 == doctest::Approx(w3 * all->expFz(3, 1.0, 0)).epsilon(1e-12));  // getNetmin is linear in rh
  for (int i : {4, 5}) {
    CAPTURE(i);
    CHECK(on->netn(i) == off->netn(i));
    CHECK(on->davln(i) == off->davln(i));   // no AVLN gain below the max thaw depth
    CHECK(on->dorgn(i) == off->dorgn(i));
    CHECK(all->davln(i) > off->davln(i));   // winter_nmin 1 would have mineralised there (the TRAP of section 82)
  }
  for (int i : {2, 3}) { CHECK(on->davln(i) > off->davln(i)); CHECK((on->dorgn(i) - off->dorgn(i)) + (on->davln(i) - off->davln(i)) == doctest::Approx(0.0).epsilon(1e-12)); }
  auto deep = mk(2, 0, 0.0);   // table at the surface: nothing is seasonally thawed -> no winter N at all
  for (int i = 2; i < 6; ++i) { CHECK(deep->netn(i) == off->netn(i)); CHECK(deep->davln(i) == off->davln(i)); }
}

TEST_CASE("frozen immobilisation: demand mode 0 uses the rhmoistfrozen scalar (liq+ice); mode 1 = as-is knmoist/liquid = max release") {
  WinnGuard g;
  CHECK(winn::nimmobKsoil(0, 0.5, 0.05) == 0.05); CHECK(winn::nimmobKsoil(1, 0.5, 0.05) == 0.5);
  CHECK(winn::nimmobWater(0, 0.0, 20.0) == 20.0); CHECK(winn::nimmobWater(1, 0.0, 20.0) == 0.0);
  auto off = mk(0, 0), v1 = mk(1, 0), v1b = mk(1, 0, 0.2, 0.4), mx = mk(1, 1);
  for (int i = 2; i < 6; ++i) {
    CAPTURE(i);
    const double f0 = v1->netn(i) - off->netn(i), f0b = v1b->netn(i) - off->netn(i), fm = mx->netn(i) - off->netn(i);
    CHECK(f0 == doctest::Approx(v1->expFz(i, 1.0, 0)).epsilon(1e-12));
    CHECK(f0b == doctest::Approx(v1b->expFz(i, 1.0, 0)).epsilon(1e-12));
    CHECK(f0b != f0);                                                  // the frozen demand follows rhmoistfrozen (0.05 -> 0.4)
    CHECK(fm == doctest::Approx(mx->expFz(i, 1.0, 1)).epsilon(1e-12));
    CHECK(mx->sb.getNimmob(winn::nimmobWater(1, 0.0, 20.0), mx->totc(i), mx->sb.tmp_sois.orgn[i], mx->sb.tmp_sois.avln[i], 0.5, 1.0) == 0.0);   // liq = 0 -> no immobilisation
    CHECK(fm > f0);                                                    // max release > v1
    CHECK(fm > 0.0);
  }
}

TEST_CASE("frozen term survives the legacy AVLN-budget rescale (empty drainage zone, net immobilising layer) and is limited by the layer's own AVLN") {
  WinnGuard g;
  // frozen: no drainage zone (totdzavln = totdzliq = 0), no AVLN input, no extraction -> the legacy check "avlnlost > totdzavln - nextract + totnetnmin + input"
  // is true as soon as the total net is negative, and its rescale (nminadj = 0) multiplies every layer's netnmin by 0 (the section 83 smoke finding).
  auto build = [](int m, double avln_fz, double orgn2 = 1.0) {
    winn::mode = m; winn::nimmob_mode = 0;
    auto p = std::make_unique<WnSoil>();
    p->ed.y_soid.ald = 0.5; p->cd.d2m_ald_prevyr = 0.0; p->sb.totdzliq = 0.0; p->sb.totdzavln = 0.0; p->bd.m_a2soi.avlninput = 0.0;
    for (int i = 0; i < 6; ++i) {
      const bool fz = i >= 2;
      p->lay(i, fz ? -5.0 : 2.0, fz ? 1.0 : 0.0, 0.3);
      p->ed.m_sois.liq[i] = fz ? 0.0 : 20.0; p->ed.m_sois.ice[i] = fz ? 20.0 : 0.0;
      p->sb.rtnextract[i] = 0.0; p->bd.m_soi2v.nextract[i] = 0.0;
      p->sb.tmp_sois.avln[i] = fz ? avln_fz : 0.4; p->bd.m_sois.avln[i] = p->sb.tmp_sois.avln[i];
      if (i == 2) { p->sb.tmp_sois.orgn[i] = orgn2; }   // low N:C: the microbial demand exceeds the gross release -> net immobilisation
    }
    p->sb.deltac(); p->sb.deltan(); p->sb.deltastate();
    return p;
  };
  auto off = build(0, 10.0), on = build(2, 10.0);
  const double fz2 = on->expFz(2, 1.0, 0);
  CHECK(fz2 < 0.0);                                     // an immobilising frozen layer
  CHECK(off->netn(2) == 0.0);
  CHECK(on->netn(2) == doctest::Approx(fz2).epsilon(1e-12));   // NOT zeroed by the rescale (AVLN 10 >> demand, so unlimited)
  CHECK(on->davln(2) - off->davln(2) == doctest::Approx(fz2).epsilon(1e-9));
  CHECK((on->dorgn(2) - off->dorgn(2)) + (on->davln(2) - off->davln(2)) == doctest::Approx(0.0).epsilon(1e-12));
  for (int i : {0, 1}) { CHECK(on->netn(i) == off->netn(i)); }   // thawed layers untouched
  const double A = 0.1;   // AVLN below tau x demand: the immobilisation is limited to A / n_extract_tau and cannot exhaust the pool
  auto lim = build(2, A, 1e-3);
  CHECK(lim->expFz(2, 1.0, 0) < -A / Soil_Bgc::n_extract_tau);   // the unlimited demand is above the cap
  const double want = -Soil_Bgc::limitedExtraction(-lim->expFz(2, 1.0, 0), A, Soil_Bgc::n_extract_tau);
  CHECK(lim->netn(2) == doctest::Approx(want).epsilon(1e-12));
  CHECK(lim->netn(2) > lim->expFz(2, 1.0, 0));         // limited relative to the unlimited demand
  CHECK(lim->netn(2) >= -A / Soil_Bgc::n_extract_tau - 1e-15);
}

}
