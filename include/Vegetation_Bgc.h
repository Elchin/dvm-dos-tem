#ifndef VEGETATION_BGC_H_
#define VEGETATION_BGC_H_
#include "CohortLookup.h"
#include "ModelData.h"

#include "CohortData.h"
#include "EnvData.h"
#include "FireData.h"
#include "BgcData.h"
#include "RestartData.h"

#include "parameters.h"

#include "Soil_Bgc.h"

#include "Vegetation.h"

#include <cmath>

class Vegetation_Bgc {
public:
  Vegetation_Bgc();
  // Fix N3 (v5k), ON by default since v5o (default 1; 0 = legacy, still selectable):
  // model_settings.n_nonvasc_extract. Non-vascular
  // PFTs (no fine roots) take up N (innuptake = nmax * ffoliage) but their
  // per-layer soil extraction (nextract) is 0, so that N enters the vegetation
  // without leaving the soil (an implicit, unreported N input). 1 = extract it
  // from the moss/fibric layers (soil type <= 1) in proportion to avln * liq
  // (all layers if those hold none); Soil_Bgc limits it per layer as for roots.
  // The non-vascular uptake is then capped at 95 % of the available N in those
  // layers (as for vascular plants in their root zone).
  int n_nonvasc_extract = 1;   // v5o default (was 0)
  // NEXTRACT (c): model_settings.n_uptake_shared_cap (0 = legacy, default). See NUptakeShare.h. With 1, Cohort
  // computes each PFT's share of the per-layer budget before the vegetation integration (sharedCapDemand +
  // nushare::allocate) and sets sc_active / sc_cap (g/m2/month) / sc_frac[] (layer split of the extraction);
  // deltanfeed then uses sc_cap instead of the PFT's own 0.95 x AVLN cap and keeps the total soil uptake rate
  // (snuptake + lnuptake) <= sc_cap, and afterIntegration splits the extraction by sc_frac.
  static int n_uptake_shared_cap;
  // veg_rm_n_release (section 50, WORK_NOTES_hg_t2; default 0 = off, legacy, bit-identical): when maintenance
  // respiration exceeds a part's GPP share (Vegetation_Bgc::delta, rm_wholePFT > gpp_all: npp[i] = gpp*cpart[i] - rm[i]
  // < 0) the legacy code removes that C from the part (deltastate: dC = npp - ltrfalc) but moves no N, so the part's
  // C:N falls every winter (sedge leaf C:N 12.7 vs demand 58, section 49). With 1, deltanfeed moves
  // |npp[i]| x strn[i]/c[i] (the respired C at the tissue C:N) from the part's structural N to the PFT's labile N
  // through the resorption flux (del_v2v.nresorb[i], so NRESORB includes it); capped so the month's net structural-N
  // rate (snuptake + nmobil - ltrfaln - nresorb - release) never takes strn[i] below 0. Vegetation-internal transfer:
  // N conserved, no soil flux. Refs: N retranslocation from senescing/respiring tissue to a labile pool in TEM-family
  // models (Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219); the respiration-
  // coupled rule itself has no published source.
  static int veg_rm_n_release;
  // Pure helper (unit-tested): for sw == 1 adds the release of every part with npp[i] < 0, c[i] > 0, strn[i] > 0 to
  // nresorb[i]: rel = min(-npp[i]*strn[i]/c[i], max(0, strn[i] + nin[i])), nin[i] = the part's other net
  // structural-N rate this month (snuptake + nmobil - ltrfaln - nresorb). Returns the total; sw != 1: no-op, 0.
  static double rmNRelease(int sw, const double npp[], const double c[], const double strn[], const double nin[],
                           double nresorb[], int n);
  static long long sc_months, sc_bound_months;   // diagnostics (stderr summary only)
  static double sc_demand_total, sc_alloc_total;  // diagnostics: sum of PFT demands / allocations (g/m2)
  bool sc_active = false;
  double sc_cap = 0.0;
  double sc_frac[MAX_SOI_LAY] = {0.0};
  // month-start uncapped uptake demand (g/m2/month) and legacy extraction weights w[il] of this PFT;
  // returns -1 if the PFT does not take part (non-vascular with n_nonvasc_extract 0). No state change
  // (fracnuptake is recomputed with the same inputs by deltanfeed).
  double sharedCapDemand(double w[]);
  // NEXTRACT2 (v2, n_uptake_shared_cap 2): after the month's integration, remove `cut` g/m2 of this PFT's soil N
  // uptake (fluxes and vegetation N, nushare::debitUptake) and refresh strnall / nall / snuptakeall. The caller
  // (Cohort) has already reduced bd->m_soi2v.nextract[] by the same amount.
  void applyUptakeCut(double cut);
  // NSTARVE (n_uptake_shared_cap 3, see NUptakeShare.h): per-PFT N debt (g N/m2; counts as negative vegetation N),
  // borrowed when the v2 cut or an end-of-month floor exceeds what the pools can give, repaid each month before
  // the cut (repayDebt). debtYearEnd prints the yearly trajectory and flags a debt that grows 10 years running.
  double ndebt = 0.0, ndebt_borrow_yr = 0.0, ndebt_repay_yr = 0.0, ndebt_lastyr = 0.0;
  int ndebt_grow_years = 0, ndebt_flagged = 0;
  long ndebt_year = 0;
  static long long ns_flag_count;
  void strnMin(double smin[]) const;
  void repayDebt();
  void debtYearEnd(int ip);
  // NORG (model_settings.n_org_uptake 1, see NOrgUptake.h / NORG_design.md): Cohort sets norg_active, the cap
  // (this PFT's share of phi_max x LON, g/m2/month), the layer split and the parameters before the integration;
  // deltanfeed adds inup_org = min(getNuptakeOrg(), norg_cap) to innuptake; afterIntegration splits the actual
  // uptake by inup_min : inup_org into nextract (AVLN) and nextract_org (ORGN).
  static int n_org_uptake;
  static double norg_bf_tot, norg_repay_tot, norg_cut_tot;
  bool norg_active = false;
  double norg_a = 0.0, norg_knm = 10.0, norg_q10 = 2.0, norg_cap = 0.0, norg_frac[MAX_SOI_LAY] = {0.0};
  double inup_min = 0.0, inup_org = 0.0, norg_dem = 0.0;
  double norg_bf_yr = 0.0, norg_repay_yr = 0.0, norg_cum = 0.0;
  double getNuptakeOrg();
  // v5q-gpp-fleaf: model_settings.gpp_fleaf_mode (0 = legacy, default: no multiplication at all,
  // bit-identical; 1 = gpp_all *= fleaf for every PFT; 2 = only for PFTs with ifwoody == 0).
  // fleaf = cd->m_vegd.fleaf[ipft] of the same month (Vegetation::phenology runs before the BGC step),
  // clamped to [0,1]; it scales the N-unlimited GPP (INGPP), so it acts in nfeed and nonfeed runs.
  // Refs: Raich et al. 1991, doi:10.2307/1941899 (TEM GPP with f(PHENOLOGY));
//   McGuire et al. 1992, doi:10.1029/92GB00219. Using the dvmdostem fleaf (normalised
//   transpiration recursion, Vegetation::phenology) as that factor: no published source.
//   Caveat: fleaf as a direct GPP multiplier is the original TEM formulation (EET-based relative leaf
//   area, Raich 1991 / McGuire 1992, for vascular vegetation types); applying it to the dvmdostem PFT
//   set, in particular non-vascular PFTs (Sphagnum, lichen) and CMT51 sedges, has NO published source
//   of its own (calibration choice, step22 / GPP_RECO_OPTIONS.md). DOIs checked on Crossref 2026-11-02.
  int gpp_fleaf_mode = 0;
  // fire_c_bookkeep_fix (model_settings, 0 = legacy): see ModelData.h.
  int fire_c_bookkeep_fix = 0;
  static double gppFleafScale(int mode, int ifwoody, double fleaf);
  // Refs (N3): no published source for the scheme; restores N mass conservation; bryophyte N uptake from the moss/peat layer: Turetsky 2003, doi:10.1639/05.
  ~Vegetation_Bgc();
  // v5q Phase 2 (model_settings.bnf_to_plant = 1 only, else 0): symbiotic BNF
  // added to the labile N pool (g/m2/month, per ground area) in deltastate().
  // Refs: Meyerholt et al. 2016, doi:10.5194/bg-13-1491-2016; see Bnf.h.
  double bnf_labn_in = 0.0;

  int ipft;

  vegpar_cal calpar;
  vegpar_bgc bgcpar;

  vegstate_bgc tmp_vegs;

  atm2veg_bgc del_a2v;
  veg2atm_bgc del_v2a;
  veg2soi_bgc del_v2soi;
  soi2veg_bgc del_soi2v;
  veg2veg_bgc del_v2v;
  vegstate_bgc del_vegs;

  void initializeParameter();

  void initializeState();
  void set_state_from_restartdata(const RestartData & rdata);

  void prepareIntegration(const bool &nfeedback);
  void delta();
  void deltanfeed();
  void deltastate();
  void afterIntegration();

  //void adapt();
  void adapt_c2n_ratio_with_co2(const double & yreet, const double & yrpet,
      const double & initco2, const double & currentco2);

  void setCohortLookup(CohortLookup* chtlup);

  void setCohortData(CohortData* cdp);
  void setEnvData(EnvData* edp);
  void setBgcData(BgcData* bdp);

  bool get_nfeed();
  void set_nfeed(bool);
  void set_nfeed(const std::string &value);

  // v5p daily_c_split (output only, see DailyCSplit.h): the prvtopt of the
  // last prepareIntegration (a copy; the model does not read it) and the
  // daily weights from the model's own GPP and Rm scalars (getGV,
  // getTempFactor4GPP, getRaq10; bodies unchanged).
  // Refs: see DailyCSplit.h (Olsen & Randerson 2004, doi:10.1029/2003JD003968;
  //   Fisher et al. 2016, doi:10.5194/bg-13-4271-2016); no published source for the exact method.
  double prvtopt_used = 0.0;
  double ds_gpp_weight(double ta, double par, double eet, double pet, double thaw);
  double ds_rm_weight(double ta);

private:

  bool nfeed; // NOTE: It seems like this is probably supposed to shadow
  // ModelData.nfeed. Not sure if this should be strictly
  // enforced somehow?


  //fraction of N extraction in each soil layer for current PFT
  double fracnuptake[MAX_SOI_LAY];

  double fltrfall; //season fraction of max. monthly litterfalling fraction
  double dleafc; // C requirement of foliage growth at current timestep
  double d2wdebrisc;
  double d2wdebrisn;

  CohortLookup * chtlu;

  CohortData * cd;
  EnvData * ed;
  BgcData * bd;

  void updateCNeven(const double & yreet,const double & yrpet,
                    const double & initco2,const double & currentco2 );

  double getGPP(const double &co2, const double & par,
                const double &leaf, const double & foliage,
                const double &ftemp, const double & gv);

  double getTempFactor4GPP(const double & tair, const double & tgppopt);
  double getGV(const double & eet,const double & pet );

  double getRm(const double & vegc,const double & raq10, const double &kr);

  /*!  rq10: effect of temperature on plant respiration, updated every month */
  double getRaq10(const double & tair);

  /*! kr: for calculating plant maintanence respiration*/
  double getKr(const double & vegc, const int & ipart);

  double getNuptake(const double & foliage, const double & raq10,
                    const double & kn1, const double & nmax);

};

#endif /*VEGETATION_BGC_H_*/
