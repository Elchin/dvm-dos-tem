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
  // tipmip-diag nonvasc_leafc_cap (default 0 = legacy): see ModelData.h
  int nonvasc_leafc_cap = 0;
  // nonvasc_leafc_cap path (b): positive leaf NPP limited to dleafc (>= 0); negative NPP (respiration loss) unchanged.
  static double capLeafNpp(double innpp_leaf, double dleafc) {
    return (innpp_leaf > dleafc && dleafc >= 0.0) ? dleafc : innpp_leaf;
  }
  // nonvasc_leafc_cap = 2, PFTs with no stem/root allocation (cpartw + cpartr = 0: mosses, lichens, all-leaf PFTs):
  // leaf NPP limited by a fixed ceiling, leaf C <= max static LAI / sla (LAI <= the PFT's parameterised max LAI).
  // Value 1 used dleafc = maxleafc x fleaf - leaf C with maxleafc = max LAI x ffoliage / sla; for an all-leaf PFT
  // ffoliage falls with its own (leaf) biomass, so the cap shrinks with the PFT and drives it to 0 (CMT20 moss,
  // lichen and PFT5 went extinct). The fixed ceiling still stops runaway LAI, never shrinks with the PFT, and leaves
  // the full growth room below the max LAI (no cap at all if max LAI or sla is not positive: legacy growth).
  static double allLeafCapNpp(double npp_avail, double leafc, double maxlai, double sla) {
    if (!(maxlai > 0.0) || !(sla > 0.0)) { return npp_avail; }
    const double room = maxlai / sla - leafc;
    return (room > 0.0) ? ((npp_avail < room) ? npp_avail : room) : 0.0;
  }
  // fire_c_bookkeep_fix (model_settings, 0 = legacy): see ModelData.h.
  int fire_c_bookkeep_fix = 0;
  // standing_dead_leak_fix (model_settings, 0 = legacy): see ModelData.h. Ignored when fire_c_bookkeep_fix is 1.
  int standing_dead_leak_fix = 0;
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
