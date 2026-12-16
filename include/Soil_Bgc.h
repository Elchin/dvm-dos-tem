#ifndef SOIL_BGC_H_
#define SOIL_BGC_H_

#include "Bnf.h"
#include "errorcode.h"

#include "CohortData.h"
#include "EnvData.h"
#include "FireData.h"
#include "ThermokarstData.h"
#include "RTSFloor.h"
#include "BgcData.h"
#include "RestartData.h"

#include "CohortLookup.h"
#include "ModelData.h"

#include "parameters.h"

#include "Ground.h"

#include <cmath>

using namespace std;

class Soil_Bgc {
  friend class Integrator; // soil safety net reads the monthly inputs
public:
  // RTS NBAL_DIAG (Cohort): this month's soil-side litter C input (non-moss layers + woody debris), g/m2
  double diag_litterc_in() const { double c = d2wdebrisc; for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) { if (cd->m_soil.type[il] > 0) { c += ltrflc[il]; } } return c; }
  // ---- RTS (model_settings.thermokarst; port of rts-regrow). All inert at their defaults.
  // RTS floor (RTSFloor.h); tk_floor_on=false -> code path untouched (bitwise v0.1)
  bool tk_floor_on = false;
  bool tk_cap_on = false;
  int tk_months = -1;
  RTSFloorParams tk_floorpar;
  double tk_rhmult[MAX_SOI_LAY];   // anoxia multiplier per layer (1 = none)
  bool tk_capmask[MAX_SOI_LAY];    // layer subject to the mineralization cap (mineral layers)
  int tk_ninput_layer = 0;          // layer receiving m_a2soi.avlninput (0 = legacy; RTS regrow: first rooted layer)
  // bnf-input-rooted-layer: model_settings.bnf_input_layer_mode (0 = legacy, default). With 1, Cohort sets
  //  tk_ninput_layer = bnfInputLayer(1, ...) every month (outside an active RTS regrow) and the soil
  //  integrator safety net delivers the remaining input to that same layer. See ModelData.h.
  int bnf_input_layer_mode = 0;
  // pure helper (unit-tested): layer that receives avlninput. mode 0 -> 0; mode 1 -> first layer
  //  il < numsl with rtlfalfrac[il] > 0 (vascular fine roots), 0 if there is none (legacy fallback).
  static int bnfInputLayer(const int mode, const int numsl, const double rtlfalfrac[]);
  // generalised routing (ModelData.h): bnf_rootzone_frac (config), bnf_rz_frac_eff (this month's value,
  //  set by Cohort: 0 while an RTS regrow is active), moss_avln_transfer_k (1/yr). Diagnostics (g N/m2,
  //  cumulative over the run): bnfrz_cum (input sent to the rooted layers), mosstr_cum (moss-layer
  //  transfer); mosstr_month = this month's transfer.
  double bnf_rootzone_frac = 0.0;
  double bnf_rz_frac_eff = 0.0;
  double moss_avln_transfer_k = 0.0;
  double bnfrz_cum = 0.0, mosstr_cum = 0.0, mosstr_month = 0.0;
  // pure helper (unit-tested): per-layer split out[0..numsl-1] of 'input': f*input over layers with
  //  rtlfalfrac > 0 (weights rtlfalfrac), the rest into klayer; f <= 0 or nothing rooted -> all into
  //  klayer. Returns the part sent to the rooted layers. sum(out) == input up to round-off.
  static double bnfInputSplit(const int numsl, const double input, const int klayer, const double f,
                              const double rtlfalfrac[], double out[]);
  // pure helper (unit-tested): moss-layer transfer. dN = max(0, avln0) (1 - exp(-k/12)) (1 - frozen0) to
  //  layers il >= 1 with rtlfalfrac > 0 (weights rtlfalfrac); dn[il] = gain (dn[0] = -dN). None rooted or
  //  k <= 0 -> 0. Returns dN.
  static double mossTransferLayers(const int numsl, const double avln0, const double frozen0, const double k,
                                   const double rtlfalfrac[], double dn[]);
  void mossAvlnTransfer();   // moss_avln_transfer_k > 0 only (called by Cohort after afterIntegration)
  bool tk_navln_exempt = false;    // RTS regrow: net N mineralization from the uncapped RH (RTSRegrow.h (6))
  double tk_rh_precap[MAX_SOI_LAY]; // layer RH before the floor cap (valid when tk_navln_exempt && tk_floor_on)
  double tk_rmin_target = -1.0;    // minimum column RHSOM this month, g/month (<0: off)
  // RTS: route above-ground litter to the first non-moss layer when no fibric layer is left and
  //   root litter with no receiving layer with it (rts-regrow c5f4c45e/bc19d300); only after an RTS.
  bool tk_litter_fix = false;

  Soil_Bgc();
  ~Soil_Bgc();

  soistate_bgc tmp_sois;   // the previous soistate_bgc
  soistate_bgc del_sois;   // the change of soistate_bgc

  soi2soi_bgc del_soi2soi;
  soi2atm_bgc del_soi2a;
  soi2lnd_bgc del_soi2l;

  atm2soi_bgc del_a2soi;

  soipar_bgc bgcpar;
  soipar_cal calpar;

  void setCohortData(CohortData* cdp);
  void setEnvData(EnvData* edp);
  void setBgcData(BgcData* bdp);
  void setFirData(FirData* fdp);
  void setCohortLookup(CohortLookup* chtlup);

  void setGround(Ground * ground);

  void initializeParameter();

  void initializeState();
  void set_state_from_restartdata(const RestartData & resdata);

  void assignCarbonBd2LayerMonthly();
  void assignCarbonLayer2BdMonthly();
  // v5q-layern-fix (layer_n_remap_fix 1 only): carry layer orgn/avln with the C pools around
  // Ground::redivideSoilLayers (legacy copies only C, so after a layer split/combine the bd N
  // stays at the old layer index while C moves). Refs: see Ground.h.
  void assignNitrogenBd2LayerMonthly();
  void assignNitrogenLayer2BdMonthly();

  void deltac();
  void deltan();
  void deltastate();

  void prepareIntegration(const bool &mdnfeedback, const bool &mdavlnflg,
                          const bool &mdbaseline);
  void afterIntegration();
  void clear_del_structs();

  int get_nfeed();
  void set_nfeed(int);

  int get_avlnflg();
  void set_avlnflg(int);

  int get_baseline();
  void set_baseline(int);

  // Fix N1 (v5k), ON by default since v5o (default 2; 0 = legacy, still selectable):
  // model_settings.n_rootless_fix. In soil layers
  // without roots (rtlfalfrac == 0) deltastate() sets the inorganic N change and
  // net mineralisation to 0, but only after the organic N change was computed with
  // the net mineralisation removed, so that N leaves ORGN and is never added to
  // AVLN (lost from the column; unreported N sink). 0 = legacy;
  // 1 = no net mineralisation in rootless layers (the N stays in ORGN, consistent
  //     with the zeroed NETNMIN and AVLN changes);
  // 2 = the mineralised N goes to AVLN of that layer (no root extraction there;
  //     leaching as for other layers).
  int n_rootless_fix = 2;   // v5o default (was 0)
  // Refs (N1): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 29d72af8); restores N mass conservation.
  // Fix N2 (v5k), ON by default since v5o (default 1; 0 = legacy, still selectable):
  // model_settings.n_som_move_fix. deltastate()
  // moves organic N with the SOM C that is moved down the profile, but (a) the N
  // added to the top humic layer(s) is overwritten ('=' instead of '+=') when the
  // mobile part of the humic layer's own decomposition products is exported, so
  // the shallow->deep N transfer disappears every step (the dominant unreported
  // N sink at HPC nfeed), (b) a humic receiving layer gets the full shallow N
  // transfer instead of its thickness share (dcaddfrac, as for C) and (c) each
  // fibric donor gives N in proportion to the CUMULATIVE C moved from all fibric
  // layers above it, not its own. 1 = N moves with C: per-layer donor share,
  // dcaddfrac share to receivers, export accumulated (+=).
  int n_som_move_fix = 1;   // v5o default (was 0)
  // v5q-d2m-gate: deep(humic)->mineral SOM transfer of deltastate() step (II)3)-4),
  // model_settings.d2m_transfer_gate (FATAL unless integer 0/1/2):
  //  0 = legacy (default; code path unchanged): the mobile part rh*fsoma*som2co2 of the
  //      decomposition of the type-2 layers in the top xtopdlthick (0.10 m) of the humic horizon
  //      moves to the top xtopmlthick (0.20 m) of the mineral horizon, frozen or not; receiver N
  //      is assigned (=); C/N is lost where the mineral column is thinner than 0.20 m.
  //  1 = gated: receiver thickness counts only where it lies above zgate = max(this year's
  //      running max ALD, last year's ALD) (d2mGateDepth; no transfer if zgate <= 0).
  //      f = eligible receiver thickness / 0.20 (d2mGateReceivers) scales the donor removal
  //      (C and N, N at the donor C:N); a donor layer either gives C and N together or nothing;
  //      receivers get it in proportion to their eligible thickness (weights sum to 1, so
  //      nothing is lost), N with +=. f = 0 (no thawed receiver) = no transfer at all.
  //  2 = transfer off (physics-only / no-transfer spin-up phase).
  // Refs: Koven et al. 2009, doi:10.1029/2009GL040150 (no advective SOM transport in
  //   permafrost); Koven et al. 2013, doi:10.5194/bg-10-7109-2013 and Lawrence et al. 2019 (CLM5),
  //   doi:10.1029/2018MS001583: vertical SOM transport only within the active layer, gated on
  //   max(altmax, altmax_lastyear), none where ALT = 0 (CTSM SoilBiogeochemLittVertTransp code).
  //   The f-scaling of the dvmdostem transfer and the restart variable: no published source.
  int d2m_transfer_gate = 0;
  // deep-C (wetland_deep_C phase 2): model_settings.deep_carbon (FATAL unless integer 0/1;
  // ModelData default 1, this member defaults to 0 so code that builds a Soil_Bgc by hand,
  // e.g. the unit tests, keeps the legacy path unless it asks for deep C):
  //  0 = v5q-gpp-fleaf2 burial code path, unchanged (bit-identical).
  //  1 = deep soil C burial scheme of upstream deep_carbon_v2 (7f607479, H. Genet; commits
  //      b8f142f6, a3afec59, d2b679a2, 2c1e2b78, 7f607479): in deltastate() step (II)
  //      1) fibric/moss -> humic: fraction deepc_s2df[k] of the positive increment of each pool
  //         k = rawc, soma, sompr, somcr (legacy: sompr and somcr only, fraction 1) moves into the
  //         whole humic horizon (xtopdlthick = deepthick; legacy min(0.10 m, deepthick)) by
  //         thickness share;
  //      2) humic -> mineral: fraction deepc_d2mf[k] of the positive increment of each pool of the
  //         humic layers (after step 1) moves into the top deepc_xtopmlthick (5.2 m = the whole
  //         standard mineral column; legacy 0.20 m) by thickness share, pool to pool (legacy: the
  //         mobile part rh*fsoma*som2co2 of the humic RH, spread over the receiver pool split);
  //      3) initMslayerCarbon() initialises mineral SOM down to 5 m (legacy 2 m).
  //      Conservation (fork a59ce891, generalised): N leaves each donor layer with that layer's
  //      own buried C at its C:N (subtracted, never assigned over N received from above) when
  //      n_som_move_fix = 1 (n_som_move_fix = 0 reproduces the deep_carbon_v2 cumulative '='
  //      N bookkeeping); every mineral receiver gets its share before the depth check, and the
  //      receiver weights are normalised by the receiving thickness actually present
  //      (min(deepc_xtopmlthick, mineral column)), so no C/N is lost; no mineral layer = no
  //      humic->mineral transfer. d2m_transfer_gate applies to step 2: 0 = as above, 1 = the
  //      v5q thaw gate (donor removal scaled by f = eligible receiver thickness above zgate /
  //      deepc_xtopmlthick, receivers by eligible-thickness weight, C and N together or nothing),
  //      2 = no humic->mineral transfer.
  //  The fractions are the deep_carbon_v2 hard-coded values ("sensitivity analysis required");
  //  regional_wetland_deepc (f96d4cce) moves them to cmt_calparbgc.txt (wetland phase).
  // Refs: deep_carbon_v2 commit messages (no published source for the fractions); vertical SOM
  //   redistribution in TEM: Yi et al. 2010, doi:10.1029/2010JG001302; deep permafrost C stocks
  //   motivating the deeper column: Hugelius et al. 2014, doi:10.5194/bg-11-6573-2014;
  //   active-layer-only transport (gate 1): Koven et al. 2013, doi:10.5194/bg-10-7109-2013.
  int deep_carbon = 0;
  // model_settings.rhmoistfrozen_override for this cohort CMT (set by Cohort; 0 = file value, default).
  int rmf_override_on = 0;
  double rmf_override_val = 0.0;
  double deepc_s2df[4] = {0.5, 1.0, 1.0, 1.0};   // rawc, soma, sompr, somcr (deep_carbon_v2 s2df_*)
  double deepc_d2mf[4] = {0.5, 1.0, 1.0, 1.0};   // rawc, soma, sompr, somcr (deep_carbon_v2 d2mf_*)
  double deepc_xtopmlthick = 5.2;                // m (deep_carbon_v2 xtopmlthick)
  double deepc_minec_maxdepth = 5.0;             // m, initMslayerCarbon (legacy 2.0)
  // recal-fixes item 5: set the four s2df and four d2mf fractions (order rawc, soma, sompr, somcr).
  // Returns false (and changes nothing) unless every value is a finite number in [0, 1].
  bool setDeepCarbonFractions(const double s2df[4], const double d2mf[4]);
  // deep_carbon 1: the burial part of deltastate() step (II); adds the moved organic N to del_orgn.
  void deepCarbonTransfer(double del_orgn[]);
  double d2m_moved_c = 0.0, d2m_moved_n = 0.0, d2m_f = 0.0;   // gate 1: last deltastate() (diagnostic)
  // pure helpers (unit-tested). Gate depth: max(running max ALD, previous-year ALD), MISSING -> 0.
  static double d2mGateDepth(const double ald_runmax, const double ald_prevyr);
  // receiver weights w[0..n-1] (type-3 layers inside the top xtopmlthick, eligible part above
  // zgate; sum 1 if any eligible, else all 0); returns f = eligible thickness / xtopmlthick.
  static double d2mGateReceivers(const int n, const int type[], const double z[], const double dz[],
                                 const double xtopmlthick, const double zgate, double w[]);
  // Refs (N2): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 20b2723e); restores N mass conservation (N moves with C).
  // v5q-thawfrac-decomp: model_settings.thawfrac_decomp (FATAL unless integer 0/1).
  //  0 = legacy (default; code path unchanged): deltac() treats a layer as wholly frozen when its
  //      monthly mean ts < 0 (rhmoist = rhmoistfrozen) and wholly thawed otherwise, so a layer that
  //      is half thawed but whose mean ts is pinned just below 0 C by latent heat has no RH where
  //      rhmoistfrozen = 0 (CMT51); deltan() mineralizes N only where ts > 0.
  //  1 = for each soil layer, with f = 1 - m_sois.frozenfrac (the frozen thickness fraction set from
  //      the Stefan freeze/thaw fronts, Ground::getLayerFrozenstatusByFronts, monthly mean; clamped
  //      to [0,1]; legacy ts sign if not finite/missing):
  //        E = f * rhmoist(sws_th) * Q10^(max(ts,0)/10) + (1-f) * rhmoistfrozen * Q10^(min(ts,0)/10)
  //      thawed part: temperature max(ts, 0) (>= 0 C, the fronts are the 0 C isotherm; the layer-mean
  //      ts of a partly frozen layer sits at ~0 C) and liquid saturation sws_th = min(1, sws/f) for f < 1 (the
  //      liquid of a partly frozen layer is held in its unfrozen part, as in Soil_Env / Richards
  //      liq = dz*(1-frozenfrac)*lwc); frozen part: the legacy frozen path at min(ts, 0).
  //      E multiplies kd*C of every pool (rawc, soma, sompr, somcr; wood debris inherits the first
  //      non-moss layer's E as in legacy); bd rhmoist[il] = E/rhq10[il] (rhq10 diagnostic legacy).
  //      N: net mineralization/immobilization (getNetmin) uses the thawed-part RH share
  //      f*E_th/E of the layer RH with the thaw gate open, the frozen part keeps the legacy closed
  //      gate, so at f = 1 (ts > 0) and f = 0 (ts < 0) deltan() equals legacy. f = 0 / 1 give
  //      the legacy frozen / thawed rate; linear in f in between. No calibrated parameter changed.
  // Refs: vertically resolved, per-layer decomposition with frozen-soil limitation: Koven et al. 2013,
  //   doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019 (CLM5), doi:10.1029/2018MS001583. Layer
  //   frozen fraction from the two-directional Stefan freeze/thaw fronts: Yi et al. 2009,
  //   doi:10.1029/2008JG000841. The linear thawed-fraction blend of the dvmdostem modifier
  //   (sub-layer mixing of the thawed and frozen parts): no published source.
  int thawfrac_decomp = 0;
  // v5q-thawfrac-lmoist: model_settings.thawfrac_moist_mode (FATAL unless integer 0/1; 1 requires
  //   thawfrac_decomp = 1). Thawed-part liquid saturation sws_th used by thawfracModifier:
  //   0 = min(1, sws/f) for f < 1, sws for f = 1 (default; v5q-thawfrac-decomp unchanged: the layer
  //       liquid is assumed to sit in the unfrozen part);
  //   1 = layer-mean sws for every f (no sub-layer redistribution of the layer liquid).
  //   Only the moisture argument of rhmoist() in the thawed part changes; f, the temperatures, the
  //   frozen part, the N thawed share and all parameters are as thawfrac_decomp 1. Equal at f = 1.
  // Refs: layer-resolved decomposition with a per-layer moisture scalar from the layer liquid-water
  //   state and frozen-soil limitation: Koven et al. 2013, doi:10.5194/bg-10-7109-2013; Lawrence et
  //   al. 2019 (CLM5), doi:10.1029/2018MS001583. Layer frozen fraction from the Stefan freeze/thaw
  //   fronts: Yi et al. 2009, doi:10.1029/2008JG000841. The choice between thawed-part (sws/f) and
  //   layer-mean moisture for a partly frozen layer: no published source.
  int thawfrac_moist_mode = 0;
  // pure helper (unit-tested): thawed-part saturation for fthaw in (0,1] and mode 0/1 (see above).
  static double thawedPartSws(const double sws, const double fthaw, const int mode);
  double tfd_thawshare[MAX_SOI_LAY] = {0};   // thawfrac_decomp 1: thawed share of the layer RH (last deltac)
  // pure helper (unit-tested): thawed fraction f from a frozen fraction (clamped to [0,1]; not finite
  // or outside [-0.5, 1.5] (MISSING) -> legacy indicator ts < 0 ? 0 : 1).
  static double thawFraction(const double frozenfrac, const double ts);
  // thawfrac_decomp 1: E (returned) and its thawed share (f*E_th/E, 0 if E == 0) for one layer.
  double thawfracModifier(const double fthaw, const double ts, const double sws, double & thawshare);
  // v5q-rh-frozen: as above, with the frozen-part rate blended per layer:
  //   efr = (1 - w_al)*rhmoistfrozen*Q10^(min(ts,0)/10) + w_al*efr_al  (w_al = 0: the 4-argument form).
  double thawfracModifier(const double fthaw, const double ts, const double sws, double & thawshare,
                          const double w_al, const double efr_al);
  // v5q-rh-frozen: model_settings.rh_frozen_mode (FATAL unless integer 0/1; 1 requires thawfrac_decomp
  //   = 1). Frozen-part (1 - f) decomposition rate of the thawed-fraction modifier:
  //   0 = rhmoistfrozen * Q10^(min(ts,0)/10) in every frozen layer part (default, legacy; TVC CMT51 has
  //       rhmoistfrozen = 0, so no frozen-soil RH at all; > 0 respires the whole permafrost column).
  //   1 = for the fraction w_al of the layer above the permafrost table zt (w_al = clamp((zt - z)/dz, 0, 1),
  //       zt = max(this month's ALD, this year's running-max ALD, previous year's ALD), the same
  //       previous-year ALD as d2m_transfer_gate): efr_al = phi(T) * rhmoist(s_tot) * Q10^(T/10),
  //       T = min(ts, 0); below zt the legacy rate. Schaefer & Jafarov (2016): only the carbon in the
  //       thin unfrozen water films ("thawed" carbon, fraction phi = liquid water fraction) decays below
  //       0 degC, with the normal kinetic temperature and moisture factors (this replaces an extra
  //       frozen Q10, which made permafrost C decay). phi(T): Eq. 4 power law phi_i = ((Tref - T)/T*)^b_i,
  //       Tref = 0.1 degC, T* = 0.01 degC, b = -0.3 clay, -0.5 silt, -0.9 sand, -1.0 organic (Table 1);
  //       Eq. 5 phi = (1 - forg)(fc phi_c + fsi phi_si + fsa phi_sa) + forg phi_o; Eq. 6 forg = Mo/(dz rho_o),
  //       Mo = 2 x layer SOM C (50 % C), rho_o = 140 kg m-3 (capped at 1). dvmdostem frozen layer parts
  //       hold no liquid (the Stefan scheme puts the layer liquid in the thawed part), so phi comes from
  //       the power law, not from the layer liquid. s_tot = sws + iwc/poro (liquid + ice pore saturation,
  //       the SiBCASA moisture argument in SJ2016), evaluated with the dvmdostem rhmoist() curve and the
  //       CMT moistmin/opt/max. Deviations from SJ2016 (no published source): dvmdostem moss/peat layers
  //       (type 0-2) use forg = 1; mineral layers without texture use forg = 1; the film-frozen ->
  //       thawed pool transfers of SJ2016 are not modelled (phi scales the rate of the single layer
  //       pool, the dvmdostem pools are not split); the frozen-part RH keeps the legacy closed
  //       N-mineralisation gate (tfd_thawshare = thawed share), as for rhmoistfrozen > 0.
  // Refs: Schaefer & Jafarov 2016, doi:10.5194/bg-13-1991-2016 (Eqs. 3-6, Table 1);
//   Romanovsky & Osterkamp 2000, doi:10.1002/1099-1530(200007/09)11:3<219::AID-PPP352>3.0.CO;2-7;
//   Nicolsky et al. 2009, doi:10.1016/j.coldregions.2008.03.003; Kurylyk & Watanabe 2013,
//   doi:10.1016/j.advwatres.2013.07.016 (unfrozen-water power law); active-layer gate as
//   d2m_transfer_gate: Koven et al. 2013, doi:10.5194/bg-10-7109-2013, Lawrence et al. 2019,
//   doi:10.1029/2018MS001583; frozen-soil respiration observed: Mikan et al. 2002,
//   doi:10.1016/S0038-0717(02)00168-2, Natali et al. 2019, doi:10.1038/s41558-019-0592-8.
  //   The permafrost-table restriction and the forg = 1 choices: no published source.
  int rh_frozen_mode = 0;
  // rh_frozen_mode 1: per soil layer, set from the Ground layers at prepareIntegration (if ground set):
  double rhf_fclay[MAX_SOI_LAY] = {0}, rhf_fsilt[MAX_SOI_LAY] = {0}, rhf_fsand[MAX_SOI_LAY] = {0};
  double rhf_por[MAX_SOI_LAY] = {0};
  int rhf_texok[MAX_SOI_LAY] = {0};   // 1 = mineral layer with texture (fractions sum > 0)
  void rhFrozenSetLayers();
  // rh_frozen_mode 1: active-layer frozen-part rate efr_al of soil layer il at layer temperature ts.
  double rhFrozenEfr(const int il, const double ts);
  // pure helpers (unit-tested), SJ2016 Eqs. 4-6, Table 1:
  static double sjPhiPure(const double t, const double b);         // 1 for t > 0, else ((0.1 - t)/0.01)^b
  static double sjLayerPhi(const double t, const double forg, const double fc, const double fsi,
                           const double fsa);                        // Eq. 5 (texture renormalised)
  static double sjOrgFraction(const double somc_gm2, const double dz);  // Eq. 6, capped at 1
  static double rhFrozenTableDepth(const double ald_mon, const double ald_yr, const double ald_prevyr);
  static double fracAboveDepth(const double z, const double dz, const double zt);
  static double totalSaturation(const double sws, const double iwc, const double por);
  // Fix G1 (v5n), OFF by default: model_settings.n_extract_limiter.
  // The root N extraction rtnextract[il] is fixed for the whole month (it equals
  // the vegetation N uptake, computed from the month-start AVLN and integrated
  // before the soil), so inside the soil integrator it is a zero-order sink on
  // AVLN. When AVLN runs out part-way through the month (immobilisation,
  // leaching, warm-month uptake ~ the whole pool) AVLN crosses zero in finite
  // time; RKF45 rejects every step that makes a pool negative, halves dt down to
  // 0.5^20 and finally gives up (blackhole -> safety net). 1 = flux limiter:
  // the AVLN part of the extraction is r*min(1, AVLN/(tau*r)) (tau =
  // n_extract_tau, month fraction), i.e. unchanged while AVLN covers tau months
  // of demand, and the rest r - that is taken from ORGN of the same layer
  // (organic N uptake), so the total extraction (= vegetation uptake) and N
  // mass are unchanged. Applied only where deltastate() applies extraction.
  static int n_extract_limiter;
  static double n_extract_tau;   // month fraction, default 0.2 (v5n tests: 0.02, 0.05, 0.2) (0 < tau <= 1)
  // G2 (v5n, Integrator::soil_giveup_retry): limiter on for one retry month
  bool nx_limiter_active = false;
  bool nxLimiterOn() const { return n_extract_limiter == 1 || nx_limiter_active; }
  // G1 helper (pure, unit-tested): AVLN part of an extraction r (g/m2/month)
  // from a pool A (g/m2): r for r <= 0 or A >= tau*r, else r*max(A,0)/(tau*r).
  static double limitedExtraction(const double r, const double A, const double tau);
  // Fix G3 (v5n), OFF by default: model_settings.n_netnmin_rescale_guard.
  // deltan() closes the inorganic N budget, when supply (month-start AVLN of the
  // drainage zone + input + net mineralisation) cannot cover the extraction, by
  // multiplying every layer's net mineralisation by nscale = nminadj/totnetnmin.
  // When the profile is net immobilising (totnetnmin < 0) and nminadj > 0,
  // nscale < 0: the sign of every layer flips, so mineralising (rooted) layers
  // are turned into immobilising ones and their AVLN is drained at a fixed
  // rate. 1 = skip the rescale when nscale < 0 (net mineralisation unchanged);
  // positive nscale is applied as in legacy. Meant to be used with G1.
  // Refs (G3): no published source for the fix (code: Soil_Bgc::deltan, the N-budget rescale of net N mineralisation inherited from TEM / DOS-TEM); principle: a scale factor applied to a signed flux must be >= 0, otherwise mineralising layers become immobilising and vice versa; net N mineralisation / immobilisation as the balance of gross mineralisation and microbial uptake (Schimel & Bennett 2004, doi:10.1890/03-8002); immobilisation limited by available mineral N in CLM-CN (Thornton et al. 2007, doi:10.1029/2006GB002868).
  static int n_netnmin_rescale_guard;
  // G3 helper (pure, unit-tested): the legacy rescale; returns the raw nscale
  // (1.0 if not computed); with guard == 1 a negative nscale is not applied.
  // Fix F1 (recal item 6), n_netnmin_rescale_guard 2, OFF by default. The rescale above exists
  // only to cap the booked leaching avlnlost at the inorganic N supply. Design: (a) fnloss == 0
  // (no leaching; all 39 CMTs): nothing can be leached, so the cap and the rescale are skipped
  // entirely (net mineralisation unchanged, avlnlost stays 0); (b) fnloss > 0: the supply in the
  // cap uses the current AVLN of the layers where extraction applies (rooted, or all with
  // n_rootless_fix 2) instead of the month-start drainage-zone AVLN, and nscale is applied only
  // when 0 <= nscale <= 1 (never flips the sign, never inflates mineralisation). Per-layer
  // over-extraction is then the job of the limiter (n_extract_limiter 1/2).
  // Refs (F1): no published source (code: Soil_Bgc::deltan budget rescale inherited from TEM);
  // see docs_src/RECAL_ITEM6_AVLN_F1F3_2026-12-12.md and AVLN_NEG_DIAGNOSIS.md.
  static double rescaleNetNmin(double netnmin[], const int n, const double nminadj,
                               const double totnetnmin, const int guard);
  // v5n diagnostics (written by every deltan(); read only by the give-up diag)
  // Fix F3 (recal item 6), n_extract_limiter 2, OFF by default: G1 made joint and bounded.
  // In every layer where extraction acts on AVLN (rooted, or n_rootless_fix 2), the AVLN sinks
  // s = max(rtnextract,0) + immobilisation (max(0,-netnmin)) are limited together by the G1 knee:
  // AVLN supplies s*k with k = limitedExtraction(s, AVLN, tau)/s (k = 1 exactly while
  // AVLN >= tau*s, so it is bit-identical there); an immobilising netnmin is scaled by k (the
  // ORGN gain shrinks by the same amount, N conserved). The extraction remainder r*(1-k) is
  // taken from ORGN of the same layer, capped by the same knee on that layer's ORGN
  // (limitedExtraction(rem, ORGN, tau)), so the limiter can never drive ORGN negative; what a
  // layer's ORGN cannot supply is moved to the ORGN of the other active layers in proportion
  // to their headroom ORGN/tau - draw (still within each layer's cap). Only if the whole
  // column's ORGN headroom is exhausted does the rest stay on AVLN (returned as dg_f3_resid).
  // Total extraction (= vegetation uptake) and N mass are unchanged. Refs: as G1 (Soil_Bgc.h).
  static double f3JointLimit(const int n, const bool active[], const double r[], double nm[],
                             const double A[], const double O[], const double tau,
                             double rx[], double ro[]);
  double dg_f3_resid = 0.0;   // F3 diagnostics only (g N/m2/month left on AVLN, last call)
  double dg_nscale = 1.0, dg_totnetnmin_raw = 0.0, dg_totnextract = 0.0, dg_totdzavln = 0.0;
  // Refs (G1/G2): plant N uptake is a saturating (Michaelis-Menten) function of soil available N in TEM (Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219); demand-based uptake is down-regulated when soil mineral N cannot supply it (Thornton et al. 2007, doi:10.1029/2006GB002868); arctic/boreal plants also take up organic N (Nasholm et al. 1998, doi:10.1038/31921; Schimel & Bennett 2004, doi:10.1890/03-8002); a zero-order sink drives a non-negative ODE state below zero in finite time, which no step-size reduction can avoid, positivity needs a state-dependent sink (Shampine et al. 2005, doi:10.1016/j.amc.2004.12.011; Burchard et al. 2003, doi:10.1016/S0168-9274(03)00101-6).
  // v5p daily_c_split (output only, see DailyCSplit.h): daily RH weight of a
  // soil layer, rhmoist*rhq10 as in deltac (rhmoistfrozen when ts < 0).
  // Refs: see DailyCSplit.h; no published source for the exact method.
  double ds_rh_weight(double ts, double sws);
  // v5q-ndrain: N leaching bookkeeping fix, model_settings.n_leach_fix (0 = legacy, default; 1 = fix).
  // deltan() books the inorganic N leaching avlnlost = (totdzavln/totdzliq)*fnloss*qdrain
  // + (avln[0]/liq[0])*fnloss*qover (NLOST, integrated as I_AVLNLOSS), but legacy deltastate()
  // removes ndrain = avlnlost*(liq[il]/totdzliq*qdrain)*fdz from the drainage-zone layers, i.e.
  // about avlnlost*qdrain in total (qdrain in mm/month), takes nothing for the qover part and
  // nothing when totdzliq <= 0.01. 1 = the pools lose exactly avlnlost: the qover part from
  // layer 0, the drainage part from the drainage-zone layers in proportion to their current
  // (integrator-state) AVLN
  // (avln[il]*fdz/totdzavln = each layer drains a share liq[il]*fdz/totdzliq of the water at
  // its own concentration, so no layer is charged for N it does not hold); fallbacks: by
  // liq*fdz/totdzliq if totdzavln <= 0, layer 0 if totdzliq <= 0 too. Same for avlnflg 0.
  // Refs: no published source; code bug in Soil_Bgc::deltastate (also in upstream
  //   dvm-dos-tem c0fa75cb, src/Soil_Bgc.cpp l.1004-1018); restores N mass conservation
  //   (NLOST = AVLN removed). Observed arctic DIN export context: McNamara et al. 2008,
  //   doi:10.1002/hyp.6920; Khosh et al. 2017, doi:10.1002/2016jg003377.
  int n_leach_fix = 0;
  double leach_drain = 0.0, leach_over = 0.0;   // n_leach_fix 1: parts of avlnlost (set in deltan)
  // v5q-leach-curn: model_settings.n_leach_curn_fix (0 = legacy, default; 1 = fix; needs n_leach_fix 1).
  // Legacy deltan(): drainage part of avlnlost = totdzavln/totdzliq*fnloss*qdrain with totdzavln
  // built once per month in prepareIntegration() from the month-start AVLN (bd->m_sois.avln). It
  // is a constant-rate (zero-order) sink during the month: with n_leach_fix 1 it is charged to
  // the drainage-zone layers even after their AVLN is used up (e.g. a frozen moss layer 0 that
  // holds the whole drainage zone, emptied by the overland part under a cap raised by netnmin
  // of deeper layers), AVLN goes negative and adapt() gives up (V5Q_STEP8 doc section 13).
  // 1 = the drainage part uses the current (integrator-state, tmp_sois) AVLN of the same zone
  // (drainZoneAvln, same fdz as prepareIntegration): rate = k*AVLN_zone(t), which goes smoothly
  // to 0 as the zone empties (the overland part already uses tmp_sois.avln[0]). The cap, its
  // netnmin rescale, the drain/overland split and leachLayers are unchanged (cap still uses the
  // month-start totdzavln). totdzliq, qdrain, fnloss unchanged.
  // Refs: positivity of a non-negative ODE state needs a sink that vanishes with the state
  //   (Shampine et al. 2005, doi:10.1016/j.amc.2004.12.011; Burchard et al. 2003,
  //   doi:10.1016/S0168-9274(03)00101-6); leaching context as n_leach_fix (McNamara et al. 2008,
  //   doi:10.1002/hyp.6920; Khosh et al. 2017, doi:10.1002/2016jg003377). The fix itself:
  //   no published source (code defect, see Soil_Bgc.h).
  int n_leach_curn_fix = 0;
  // recal-fixes (2026-12-12): below-root N exit, model_settings.n_belowroot_exit (0 = off, default,
  // bit-identical: belowRootNExit() is never called). Problem: with the N-conserving fixes
  // (n_rootless_fix 2, n_som_move_fix 1, n_nonvasc_extract 1) and fnloss = 0 in every CMT there is
  // no N exit; AVLN mineralised below the roots (deep_carbon burial, rootless layers) accumulates,
  // and drainage leaching (fnloss, n_leach_fix) cannot reach it because it sits below the drainage
  // zone. belowRootNExit() (called by Cohort after afterIntegration(), once per month) removes
  //   dN_i = AVLN_i * fbelow_i * (1 - frozenfrac_i) * (1 - exp(-k/12))
  // from each soil layer, fbelow_i = part of the layer below zcut = max(zroot, draindepth),
  // zroot = bottom of the deepest layer with frootfrac > 0 for any PFT with vegcov > 0 (0 if none).
  // Frozen water holds its N (no loss from fully frozen layers). k = n_belowroot_rate [1/yr]
  // (per-CMT override n_belowroot_rate_cmt). Mass-conserving: the same amount is added to
  // bd->m_soi2l.avlnlost (NLOST; part of the N budget) and reported in m_soi2l.avlnlost_brx
  // (NLOSTBR). It is a lumped sink for deep losses that the model does not resolve (lateral /
  // deep subsurface DIN export and denitrification of deep nitrate); no published source for the
  // lumped form (calibration choice), first-order loss as in TEM/CENTURY-type N loss terms.
  int n_belowroot_exit = 0;
  double n_belowroot_rate = 0.1;
  void belowRootNExit();
  // pure helper (unit-tested): per-layer below-root removal dn[0..n-1] for a monthly fraction
  // fmonth (0..1) below depth zcut; returns sum(dn). avln <= 0 layers lose nothing.
  static double belowRootExitLayers(const int n, const double z[], const double dz[],
                                    const double frozenfrac[], const double avln[],
                                    const double zcut, const double fmonth, double dn[]);
  // fire_n_redep_fix (model_settings, 0 = legacy): see ModelData.h.
  int fire_n_redep_fix = 0;
  // dwd_n_leak_fix (model_settings, 0 = legacy): see ModelData.h.
  int dwd_n_leak_fix = 0;
  void setFireNRedepInput();
  // pure helper (unit-tested): sum over the drainage zone of max(0, avln[i])*fdz[i], zone and fdz
  // exactly as prepareIntegration() builds totdzavln.
  static double drainZoneAvln(const int n, const double z[], const double dz[], const double avln[],
                              const double draindepth);
  // pure helper (unit-tested): per-layer leaching removal ndrain[0..n-1] for n_leach_fix 1;
  // returns sum(ndrain) (= drain + over up to round-off).
  static double leachLayers(const int n, const double z[], const double dz[], const double liq[],
                            const double avln[], const double draindepth, const double drain,
                            const double over, double ndrain[]);
  // v5q: biological N fixation (model_settings.bnf_scheme, 0 = off): see Bnf.h.
  // bnfBeginMonth() (Cohort, before the vegetation) computes this month's BNF
  // from the previous model year; prepareIntegration() puts it into
  // m_a2soi.avlninput (AVLN of the top layer, needs n_rootless_fix = 2);
  // bnfRecordMonth() (Cohort, after the soil) stores this month's NPP / ET.
  // Nothing of this runs with bnf_scheme = 0.
  // Refs: Meyerholt et al. 2016, doi:10.5194/bg-13-1491-2016; Cleveland et al. 1999,
  //   doi:10.1029/1999GB900014; Thornton et al. 2007, doi:10.1029/2006GB002868 (BNF to soil mineral N).
  bnf::Params bnfp;
  bnf::YearMemory bnfmem;
  // restart-state-carry: copy the previous-year BNF memory to / from the restart.
  void bnf_memory_to_restart(RestartData & rdata) const;
  bool bnf_memory_from_restart(const RestartData & rdata);   // false: absent/invalid, memory kept
  double bnf_soil_month = 0.0;   // g/m2/month into AVLN
  double bnf_veg_month = 0.0;    // Phase 2 (bnf_to_plant 1): g/m2/month to plant labile N (Cohort shares it among PFTs)
  double bnf_veg_delivered = 0.0;// Phase 2: amount the vegetation integrators delivered (veg give-up: fraction bh_t0)
  void bnfRecordPft(const int ip, const double npp);
  void bnfBeginMonth(const int m, const bool nfeedon);
  void bnfRecordMonth(const int m, const double npp, const double et);
  void CH4Flux(const int mind, const int id);
  void CH4FluxConserve(const int mind, const int id); // phase 3 v2; called from CH4Flux when ch4_conserve == 1
  static void ch4FvCnRows(const int nlast, const double *diff, const double *dz_n, const double *c,
                          const double upper_bound, const double *react_n, const double dt,
                          double *lower_diagonal, double *main_diagonal, double *upper_diagonal,
                          double *solver_rhs); // phase 3 v2: conservative CN rows (unit tested)
  int ch4_conserve = 0; // wetland.ch4_conserve (0 = legacy, bit-identical)
  int ch4_daily = 0;    // wetland.ch4_daily (0 = monthly snapshot; informational here)

private:

  // NOTE: seems like these 3 variables are supposed to shadow the
  // corresponding ModelData members. Not sure if this should be
  // strictly enforced somehow?

  int nfeed;  // soil-plant-air N module switch

  int avlnflg; // open-N cycle switch; otherwise, N budget method used to
               // balance the N I/O from the ecosystem

  int baseline;  // open-N cycle switch; otherwise, N budget method used to
                 // balance the N I/O from the ecosystem

  double d2wdebrisc;
  double d2wdebrisn;
  double mossdeathc;
  double mossdeathn;
  double ltrflc[MAX_SOI_LAY];     //litterfall C into each soil layer
  double ltrfln[MAX_SOI_LAY];     //litterfall N into each soil layer

  // Monthly accumulation of carbon to be removed from SOM pools
  // in deltastate() from ch4 production in ch4flux() in Soil_Bgc
  double ch4_prod_rawc_monthly[MAX_SOI_LAY];   
  double ch4_prod_soma_monthly[MAX_SOI_LAY];
  double ch4_prod_sompr_monthly[MAX_SOI_LAY];
  double ch4_prod_somcr_monthly[MAX_SOI_LAY];
  // Monthly accumulation of CO2 from oxidation of CH4 to be 
  // combined with rhsum in deltastate()
  double ch4_oxid_monthly[MAX_SOI_LAY];

  double rtnextract[MAX_SOI_LAY];  // root N extraction from each soil layer

  double kdshlw;
  double kddeep;
  double decay;
  double nup;

  double totdzliq;     // total drainage zone liq water
  double totdzavln;    // total drainage zone avln

  double totnetnmin;   // total net N mineralization
  double totnextract;  // total root N extract (uptake) from soil

  CohortData * cd;
  EnvData * ed;
  BgcData * bd;
  FirData * fd;

  CohortLookup * chtlu;
  Ground * ground;

  //TODO This should likely be replaced with the same solver
  //  used for soil moisture
  void TriSolver(int matrix_size, double *A, double *D, double *C, double *B, double *X);

  void initSoilCarbon(double & initshlwc, double & initdeepc,
                      double & initminec);
  void initOslayerCarbon(double & shlwc, double & deepc);
  void initMslayerCarbon(double & minec);

  double getRhmoist(const double &vsm, const double & moistmin,
                    const double & moistmax, const double & moistopt);
  double getRhq10(const double & tsoil);
  double getQ10(const double & q10_param, const double & tsoil);

  double getNimmob(const double & soilh2o, const double & soilorgc,
                   const double & soilorgn, const double & availn,
                   const double & ksoil, const double kn2);

  double getNetmin(const double & nimmob, const double & soilorgc,
                   const double & soilorgn,
                   const double & rh, const double & tcnsoil,
                   const double & decay, const double & nup, const double & soilts );


  double getKnsoilmoist(const double & vsm);   //

  void updateKdyrly4all();

  double getKdyrly(double& yrltrcn, const double lcclnc, const double & kdc);

};
#endif /*SOIL_BGC_H_*/
