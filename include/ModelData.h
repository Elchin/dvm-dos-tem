#ifndef MODELDATA_H_
#define MODELDATA_H_
#include "MossDyn.h"
#include "HgTracer.h"
#include "Bnf.h"
#include "RTSMethane.h"
#include "RTSFloor.h"
#include "RTSRegrow.h"
#include <string>
#include <map>
#include <vector>

/** eq_nunlim_years: one run_years() segment of the eq stage. */
struct EqSegment { int start; int end; bool nfeed_off; };
/** Segments of the eq stage for eq_nunlim_years K over n eq years (dsb_eq: fire in eq; oi: output_interval).
 *  K == 0 -> one segment [0, n) (legacy). 0 < K < n, !dsb_eq, oi > 0, K % oi == 0 -> [0, K) N-unlimited + [K, n).
 *  Anything else -> empty vector (caller: FATAL). */
inline std::vector<EqSegment> eq_nunlim_segments(int K, int n, bool dsb_eq, int oi) {
  std::vector<EqSegment> s;
  if (K == 0) { if (n >= 0) s.push_back({0, n, false}); return s; }
  if (K < 0 || K >= n || dsb_eq || oi <= 0 || K % oi != 0) return s;
  s.push_back({0, K, true}); s.push_back({K, n, false});
  return s;
}
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <json/value.h>

#include "ArgHandler.h"
#include "util_structs.h"
#include "layerconst.h"
#include "errorcode.h"

#include <netcdf.h>
#ifdef WITHMPI
#include <mpi.h>
#include <netcdf_par.h>
#endif

using namespace std;

class ModelData {
public:

  ModelData(Json::Value controldata);

  ModelData();
  ~ModelData();

  void update(ArgHandler const * arghandler);
  std::string describe_module_settings();

  void create_netCDF_output_files(int ysize, int xsize, const std::string & stage, int stage_year_count, bool copy_grid_mapping);

  string loop_order; // time-major or space-major

  int force_cmt; // used to override the veg map (calibration mode only)

  int eq_yrs;
  int pr_yrs;
  int sp_yrs;
  int tr_yrs;
  int sc_yrs;

  //General config settings
  std::string run_name;
  std::string run_description;

  //Config Stage Settings
  bool inter_stage_pause; // Controls pauses between EQ, SP, TR, SC
  //PR modules
  bool pr_env, pr_bgc, pr_nfeed, pr_avln;
  bool pr_baseline, pr_dsb, pr_dsl, pr_dyn_lai;
  //EQ modules
  bool eq_env, eq_bgc, eq_nfeed, eq_avln;
  bool eq_baseline, eq_dsb, eq_dsl, eq_dyn_lai;
  //SP modules
  bool sp_env, sp_bgc, sp_nfeed, sp_avln;
  bool sp_baseline, sp_dsb, sp_dsl, sp_dyn_lai;
  //TR modules
  bool tr_env, tr_bgc, tr_nfeed, tr_avln;
  bool tr_baseline, tr_dsb, tr_dsl, tr_dyn_lai;
  //SC modules
  bool sc_env, sc_bgc, sc_nfeed, sc_avln;
  bool sc_baseline, sc_dsb, sc_dsl, sc_dyn_lai;

  //Config IO settings
  string parameter_dir;
  string hist_climate_file;
  string proj_climate_file;
  string veg_class_file;
  string topo_file;
  string fri_fire_file;
  string hist_exp_fire_file;
  string proj_exp_fire_file;
  string hist_exp_thermokarst_file;  // RTS: read only when thermokarst = 1
  string proj_exp_thermokarst_file;  // RTS: read only when thermokarst = 1
  string soil_texture_file;
  string drainage_file;
  string co2_file;
  string proj_co2_file;
  string ch4_file;
  string proj_ch4_file;
  string runmask_file;
  string output_dir;
  string restart_from;      // Restart from a previous run
  string output_spec_file;
  string fire_fuel_model_file;//FW_MOD
  string fire_fosberg_a_file;//FW_MOD
  string fire_fosberg_b_file;//FW_MOD
  string fire_fosberg_c_file;//FW_MOD
  string fire_fosberg_d_file;//FW_MOD
  bool output_monthly;
  bool nc_eq; // NetCDF output flags for each stage
  bool nc_sp;
  bool nc_tr;
  bool nc_sc;
  int output_interval; //How many years to store for output
  //The following two config values are temporarily stored in
  // ModelData, to be transferred to Climate.
  int baseline_start;//Start year for baseline EQ climate
  int baseline_end;//End year for baseline EQ climate

  // Opt-in daily climate mode (model_settings.climate_timestep).
  // "monthly" (default, key absent) -> original behavior.
  // "daily" -> the projected climate file (used by the SC stage) is a
  //            daily series (365_day calendar, 365 steps per model year)
  //            that is consumed directly, without monthly->daily
  //            interpolation or the stochastic precipitation split.
  std::string climate_timestep;
  bool daily_proj_climate;
  // Refs (daily mode): no published source for the mode itself; calendar = CF 365_day/noleap (CF Conventions 1.8); daily extraterrestrial radiation FAO-56 eq. 21 (Allen et al. 1998); see docs/daily-mode-REFERENCES.md.

  // DRAFT (daily-structural): infiltration into a frozen top soil layer.
  // model_settings.frozen_infil_eice: < 0 (default, key absent) = off (legacy:
  // no infiltration while the top shallow/moss layer is frozen); >= 0 = ice
  // impedance exponent E in 10^(-E*F_ice) (CLM5/Swenson et al. 2012 use 6).
  double frozen_infil_eice;
  // Refs: Swenson et al. 2012, doi:10.1029/2012MS000165; CLM5 Tech Note eq. 2.7.48 (Omega = 6); see docs/daily-mode-REFERENCES.md.

  // DRAFT (tvc-summer): model_settings.kersten_form, 0 = legacy ln(Sr)+1
  // (default), 1 = log10(Sr)+1 for unfrozen soil thermal conductivity.
  int kersten_form;
  // Refs: Johansen 1975 (CRREL transl. 637), doi:10.21236/ADA044002; Lawrence & Slater 2008, doi:10.1007/s00382-007-0278-1; see docs/daily-mode-REFERENCES.md.
  // DRAFT (daily-structural 4/4): model_settings.soil_evap_beta: 0 (default) =
  // off (legacy, no soil-moisture limit on soil evaporation); 1 = scale soil
  // evaporation by beta = 0.25*(1-cos(pi*min(1,theta_liq/theta_fc)))^2 of the
  // first shallow organic layer (Lee & Pielke 1992; CLM4.0), theta_fc at -3.4 m.
  int soil_evap_beta;
  // Refs: Lee & Pielke 1992, doi:10.1175/1520-0450(1992)031<0480:ETSSSH>2.0.CO;2; theta_fc from Clapp & Hornberger 1978, doi:10.1029/WR014i004p00601.

  // Option 1 (v5h): moss/organic thermal conductivity
  // (Cote & Konrad 2005 / CLASS); see SoilLayer.h. org_tc_scheme 0 = off.
  int org_tc_scheme;
  double org_tc_kunf, org_tc_kfrz, org_tc_dry, org_tc_thre_f, org_tc_thre_h,
         org_tc_depth;
         // Refs: Cote & Konrad 2005, doi:10.1139/t04-106; Letts et al. 2000, doi:10.1080/07055900.2000.9649643; Chadburn et al. 2015, doi:10.5194/gmd-8-1493-2015.

  // Option 2 (v5h): lateral ("fill and spill") drainage of
  // thawed near-surface organic layers (Quinton & Marsh 1999; Quinton et al.
  // 2000) towards the peat retention capacity theta_re (Letts et al. 2000, as in
  // CLASS/CLASSIC organic soils), cf. the CLM5 perched-water-table lateral
  // drainage (Lawrence et al. 2018/2019). Per day, for every fully thawed
  // fibric/humic layer with top < org_drain_depth:
  //   drain = org_drain_rate * max(0, liq - theta_re*dz*1000)   [mm]
  // booked as subsurface drainage (qdrain). org_drain_rate <= 0 (default) = off.
  // Keys (defaults): org_drain_rate 0 [1/day], org_drain_thre_f 0.275,
  // org_drain_thre_h 0.62, org_drain_depth 0.3 [m].
  double org_drain_rate, org_drain_thre_f, org_drain_thre_h, org_drain_depth;
  // Refs: Quinton & Marsh 1999, doi:10.1002/(SICI)1099-1085(199911)13:16<2563::AID-HYP942>3.0.CO;2-D; Letts et al. 2000, doi:10.1080/07055900.2000.9649643; cf. CLM5 Tech Note sec. 2.7.4.

  // Option 3 (v5h): settable mineral thermal properties; see
  // SoilLayer.h. Keys: mineral_tcsolid (-1 = texture), mineral_vhcsolid
  // (-1 = texture), mineral_tcdry_form (0 = legacy geometric mean).
  double mineral_tcsolid, mineral_vhcsolid;
  int mineral_tcdry_form;
  // Refs: Johansen 1975, doi:10.21236/ADA044002; Farouki 1981 (CRREL Monograph 81-1), doi:10.21236/ADA111734; CLM5 Tech Note eqs. 2.6.80, 2.6.82.

  // Fix (a) (v5i): vapor pressure units, see Climate.h. vp_hpa_fix 0 (default)
  // = legacy (hPa vapor_press used as if Pa); 1 = convert to Pa.
  int vp_hpa_fix;
  // Refs: input vapour pressure in hPa (CRU TS vap: Harris et al. 2020, doi:10.1038/s41597-020-0453-3); VPD = es - ea in consistent units (FAO-56, Allen et al. 1998); Penman-Monteith (Monteith 1965, PMID 5321565).
  // Fix (b) (v5i): n-factor selection day, see Cohort::updateMonthly_Env.
  // nfactor_sameday 0 (default) = legacy previous-day Tair; 1 = same-day Tair.
  int nfactor_sameday;
  // Refs: n-factor (Klene et al. 2001, doi:10.1080/15230430.2001.12003416); the fix removes an uninitialised selector (code bug, upstream 419a4eb3, commit 9b3a4840).
  // Fix (c) (v5j), OFF by default: model_settings.nonvasc_trans_withdraw.
  // 0 (default) = legacy: non-vascular (moss/lichen) transpiration is reported
  //   in EET but never removed from soil water (no r_e_ij for those PFTs), and
  //   root uptake that the soil-water step cannot apply (frozen top branch,
  //   layers outside the Richards domain) is silently dropped.
  // 1 = non-vascular transpiration is withdrawn from the first shallow organic
  //   layer (the layer the hydrologically excluded moss layer is slaved to),
  //   capped by that layer's liquid above its minimum, and zero when that layer
  //   is below 0.01 C (same criterion as vascular roots); uptake that could not
  //   be applied is removed from the reported transpiration (as for evaporation).
  int nonvasc_trans_withdraw;
  // Refs: no published source for the scheme; rationale: water mass conservation (reported ET must leave storage); context: Heijmans et al. 2004, doi:10.1016/j.agrformet.2003.12.006.
  // Fixes B1-B4 (v5k), all OFF by default (0 = legacy), see Climate.h
  // (svp_ice_fix), Soil_Env.h (richards_infil_fix), Stefan.h (stefan_fronts_fix)
  // and Snow_Env.h (snow_albedo_fix).
  int svp_ice_fix, richards_infil_fix, stefan_fronts_fix, snow_albedo_fix;
  // richards_dt_fix, OFF by default (0 = legacy): recompute dt_dz when a Richards trial
  // substep is rejected and halved (bug R1, see Richards.h dt_fix). Applies to both thermal solvers.
  int richards_dt_fix;
  // richards_mass_guard (bug R2, TEM-dev 2026-11-20), OFF by default (0 = legacy): see Richards.h mass_guard.
  //   richards_mass_tol_mm (> 0, default 1.0): |final - target column liquid| allowed per day.
  int richards_mass_guard;
  // richards_sat_deriv_fix (bug R2 root cause), OFF by default (0 = legacy): see Richards.h sat_deriv_fix.
  int richards_sat_deriv_fix;
  // R2 offline candidates (default 0): see Richards.h ksat_harmonic / lowsat_deriv_fix.
  int richards_ksat_harmonic;
  // eq_nunlim_years (TEM-dev 2026-11-20, spin-up), default 0 = legacy (one eq call with stage_settings.eq.nfeed).
  //   K > 0: the first K eq years run with nfeed OFF (N-unlimited: plant and soil N fluxes skipped, N pools frozen),
  //   then nfeed = stage_settings.eq.nfeed for the remaining eq years; same eq climate sequence and year index.
  //   Valid: integer 0..100000 (parse), and at eq start 0 < K < eq years, fire off in eq, K a multiple of output_interval
  //   (FATAL otherwise). See eq_nunlim_segments().
  int eq_nunlim_years;
  int richards_lowsat_deriv_fix;
  double richards_mass_tol_mm;
  // frozen_layer_liq_cap (Elchin 2026-11-12), OFF by default (0 = legacy). 1 = liquid water in a
  //   partly frozen soil layer is limited to the pore space left by its ice,
  //   (poro dz - ice/rho_i) rho_w, in the soil-water validity check (effmaxliq) and in the Richards
  //   groundwater input, so the hydrology cannot overfill a frost-table layer that the pore-ice cap
  //   then empties by expelling ice. Excess liquid goes to the layers above / puddle / qover.
  int frozen_layer_liq_cap;
  // snow_scheme, default 0 = legacy dvmdostem snow (bit-identical). 1 = Sturm et al. (1995) snow classes
  // as in SiBCASA (Schaefer et al. 2009, doi:10.1029/2008JF001125), see SnowClass.h / Ground.h.
  //   snow_class_file: JSON with the class table and the CMT -> class map (default
  //     <parameter_dir>/snow_classes.json); snow_class_override: force one class for all cohorts
  //     ("" = use the map); snow_class_wind: < 0 (default) = daily forcing wind when the file has it,
  //     otherwise 0 m/s with one warning; >= 0 = constant wind (m/s) for the new-snow density.
  int snow_scheme;
  std::string snow_class_file, snow_class_override;
  double snow_class_wind;
  int snow_diag;   // 1 = write output/snow_daily.csv (diagnostics only, default 0)
  // snow_empty_cleanup, OFF by default (0 = legacy, bit-identical): remove emptied snow layers
  // (ice, liq < SNOW_EMPTY_MASS_EPS = 1e-9 kg m-2, dz <= SNOW_EMPTY_DZ_EPS = 1e-9 m) at the end of the daily snow
  // update, so they never enter the next thermal step (root cause of the r1 1 Jun 2024 melt-out
  // closure miss, fix/meltout-closure). Applies to both thermal solvers. See Ground.h.
  int snow_empty_cleanup;
  // wetland (regional_wetland_deepc merge, phase 3): model_settings.wetland block, OFF by default
  // (enabled false => no cohort is a wetland cohort; bit-identical to the pre-merge fork).
  //   enabled (false), ch4 (true), run_on (false), groundwater (false): as in merge plan section 1.5;
  //   cmts ([6,31,32,55,61,75,92,93]): CMTs treated as wetland (replaces the hard-coded lists);
  //   interception_scheme (0): 0 = legacy/v5q canopy interception, 1 = upstream CLM5-style formula;
  //   diag (0): 1 = write output/wetland_daily.csv for wetland cohorts (diagnostics only).
  // Old flat keys model_settings.ch4 / run-on / groundwater are deprecated aliases (used only when
  // there is no wetland block; enabled = any of them true).
  bool wetland_enabled, wetland_ch4, wetland_runon, wetland_groundwater;
  std::vector<int> wetland_cmts;
  int interception_scheme;
  int wetland_diag;
  bool m2d_mean_preserving = false; // model_settings.monthly2daily_mean_preserving (default false = legacy interpolation)
  // model_settings.snowmelt_heat_cap (thermal_solver 1 only; default false = legacy, bit-identical): true = the
  // radiation/SEB snow-melt energy is applied to the snow cells before the solve (cold content first, then
  // melt, top down) instead of as a heat source S[0] in the top snow cell; it is capped at what the pack can
  // take (cold content + Lf x ice) and the rest is returned to the surface (not put into the column, booked
  // as EnergyDiag::mret). docs/WORK_NOTES_snowmelt_heat_cap.md
  bool snowmelt_heat_cap = false;
  // model_settings.snow_thermal_closure (thermal_solver 1 only; default false = legacy, bit-identical): true = after
  // the thermal solve, every snow cell whose layer enthalpy differs from the solver's enthalpy is re-equilibrated at
  // the solver's enthalpy (re-pays latent heat that the post-solve snow steps did not charge). Adds snleak,snleak_n
  // to energy_daily.csv. docs/WORK_NOTES_snow_thermal_closure.md
  bool snow_thermal_closure = false;
  // model_settings.snow_enth_trace (thermal_solver 1 only; default 0 = off, bit-identical): 1 = print the snow cells
  // (T, liq, ice, layer H, solver H) at four phases of the daily thermal step to stderr on days with |res| > 1e3 J m-2;
  // 2 = every day. Logging only, no state change.
  int snow_enth_trace = 0;
  int eq_co2_mode;   // model_settings.eq_co2_mode: 0 = first co2 value in EQ/pre-run (default), 1 = baseline mean (upstream)
  // Phase 3 v2 (Elchin 2026-11-11: "1 agree, 2 fix it, 3 agree"). All default 0 = bit-identical.
  // runon_energy_mode: (a) run-on/ponded water carry energy at max(Tair, 0 C); puddle freeze/thaw
  //   books latent heat to the top soil; solver 1 also books sensible heat. (b) a cell no longer
  //   recycles its own runoff as run-on. Inflow T is max(Tair, 0), same as Stage C2 rain: liquid
  //   cannot be below 0 C, and after (b) there is no source-cell temperature.
  //   runon_energy_mode 2 (diagnostic, Phase 3 v2): (a) only; the cell keeps recycling its own
  //   runoff as upstream does. Separates the energy and the water effect of mode 1.
  // ch4_conserve: consistent hourly dt covering a full day, alpha from D, fluxes scaled by dt.
  //   (Since reco_ch4ox_output it no longer adds oxidation/efflux to RH.) Off = legacy (dt=1/24 of a day vs rates per hour, alpha stays 0,
  //   reduced dt persists, oxidation not in the C budget).
  // ch4_daily: CH4Flux is called from the daily env loop on that day's soil state. Off = called
  //   from the monthly BGC loop, every day seeing the end-of-month snapshot.
  int runon_energy_mode;
  int ch4_conserve;
  int ch4_daily;
  // reco_ch4ox_output (output only, Elchin 2026-11-11): 0 = legacy (CH4 oxidation CO2 not in RH/RECO/NEE);
  //   1 = oxidation CO2 added to RH/RECO/NEE/nep outputs (and RHSOM_DS/RECO_DS/NEE_DS);
  //   2 = also CH4 efflux (total ecosystem C loss). Only CH4 cells (cd.ch4_on).
  int reco_ch4ox_output;
  // keep_expelled_water (Elchin 2026-11-11, default 0 = legacy: water expelled by freeze expansion /
  //   organic-layer shrinkage leaves the column as qdrain). 1 = in poorly drained cells
  //   wetland cohorts (drainage_type 1 and a wetland CMT) it is put back into the nearest non-frozen soil layer with space, else the
  //   puddle, else qover; solver 1 pays its Lf in the source layer. See Soil_Env::keepExpelledWater.
  int keep_expelled_water;
  bool is_wetland_cmt(int cmt) const;
  // Refs: at each declaration named above (Climate.h, Soil_Env.h, Stefan.h, Snow_Env.h) and in docs/daily-mode-REFERENCES.md.
  // Fix C1 (v5k), OFF by default (0 = legacy): soil integrator NMIN error
  // tolerance, see Integrator.h (soil_nmin_tol_fix).
  int soil_nmin_tol_fix;
  // Fix L1 (v5m), OFF by default (0 = legacy): the soil integrator safety net
  // debits the root N extraction it skips, see Integrator.h (n_safetynet_conserve).
  int n_safetynet_conserve;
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
  int veg_rm_n_release = 0;   // 0 (default, legacy) or 1
  // n_cut_cn_neutral (section 52, WORK_NOTES_hg_t2; default 0 = off, legacy, bit-identical): under
  // n_uptake_shared_cap >= 2 the per-layer budget is applied after the vegetation integration and each PFT's excess
  // extraction is debited from its N pools (applyUptakeCut -> nushare::debitUptake / debitBounded): labile uptake
  // first, then STRUCTURAL N pro rata, with no change to C. That leaves tissue N-poor (CMT06 Sphag leaf C:N 1.55 x
  // demand, section 51). With 1, every structural-N amount dN_i the debit takes from part i also removes the growth
  // C that N would have built, dC_i = dN_i x c2neven_i, capped at the part's positive NPP this month and at its C
  // pool (so no pool or NPP goes negative). The removed C is booked as growth that did not happen, the same way the
  // in-month N limitation does it (Vegetation_Bgc::deltanfeed, npp = innpp x reduction): npp_i -= dC_i, growth
  // respiration rg_i -= min(rg_i, frg x dC_i), gpp_i -= dC_i + that rg reduction, C_i -= dC_i. So GPP - RM - RG = NPP
  // and dC_veg = NPP - litterfall still hold, the C never enters the vegetation (less GPP), and N is unchanged
  // (the debit itself is untouched). The labile-pool part of the debit and the NSTARVE debt repayment remove no C.
  // Refs: none for this rule (model bookkeeping choice, section 51 diagnosis); the N-limited NPP reduction it mirrors
  // is the TEM scheme (McGuire et al. 1992, doi:10.1029/92GB00219).
  int n_cut_cn_neutral = 0;   // 0 (default, legacy) or 1
  // v5n, all OFF by default (0 = legacy): G1 n_extract_limiter (+ n_extract_tau),
  // see Soil_Bgc.h; G2 soil_giveup_retry and soil_giveup_diag, see Integrator.h.
  int n_extract_limiter, soil_giveup_retry, soil_giveup_diag;
  // DIAGP0 (section 69): model_settings.diag_layer_nstate (0 = off, default; 1 = per-layer N-state CSV
  // <output_dir>/diag_layer_nstate.csv for the eq stage, window by env DIAG_LN_Y0 / DIAG_LN_Y1). Output only:
  // reads model state after the monthly Bgc step, changes nothing. Integers 0/1 only, else FATAL.
  int diag_layer_nstate;
  // NIMMOB_THAWSHARE (section 71): model_settings.nimmob_thawshare (0 = legacy, default, bit-identical;
  // 1 = getNimmob uses the same thawed-part moisture scalar as decomposition (knmoist of sws_th = thawedPartSws,
  // no extra factor: the flux already carries the thawed share through rh); 2 = nimmob multiplied by the layer
  // thawed share tfd_thawshare (literal, double counts the thawed share in the flux; for comparison only).
  // Integers 0/1/2 only, else FATAL; 1 and 2 need thawfrac_decomp = 1.
  int nimmob_thawshare;
  // ROOTTF (section 74): model_settings.roottf_access (0 = off, default, bit-identical; a in (0, 1] = N-uptake access of the
  // selected PFTs to unrooted layers at the thaw front, as an equivalent root fraction in the layer weight of
  // Vegetation_Bgc::getNuptake, see there). roottf_pft_mask: bit ip set = PFT ip may use the access (default 6 = PFT 1, 2 =
  // sedges, grasses of CMT05/06). roottf_fthaw_min: minimum thawed fraction of the layer (default 0.05); roottf_liq_min:
  // minimum liquid water of the layer, kg m-2 (default 1). roottf_access > 0 requires n_rootless_fix 2 (a rootless layer must
  // accept the extraction in Soil_Bgc::deltastate, else N is created); invalid values are FATAL.
  double roottf_access;
  int roottf_pft_mask;
  double roottf_fthaw_min;
  double roottf_liq_min;
  // NEXTRACT (c): model_settings.n_uptake_shared_cap (0 = legacy, default; 1 = one 0.95 x AVLN budget per soil layer
  // shared pro rata by all PFTs + layer-limited soil-side extraction). See NUptakeShare.h.
  int n_uptake_shared_cap;
  // NORG (option d, NORG_design.md): model_settings.n_org_uptake (0 = off, default, bit-identical; 1 = organic-N uptake
  // from a derived labile organic-N pool, only with n_uptake_shared_cap 3 and n_extract_limiter 0) and
  // n_org_param_file (per-CMT block file, kept outside the repo parameters/). See NOrgUptake.h.
  int n_org_uptake = 0;
  std::string n_org_param_file;
  int n_netnmin_rescale_guard;  // G3, see Soil_Bgc.h
  double n_extract_tau;
  // Refs (L1): no published source for the fix; N mass conservation of the TEM N cycle (McGuire et al. 1992, doi:10.1029/92GB00219; Yuan et al. 2012, doi:10.1890/11-1957.1); organic N as donor (Nasholm et al. 1998, doi:10.1038/31921); see docs/daily-mode-REFERENCES.md.
  // Refs (C1): no published source for the fix; standard restored: step-size error scaled by a magnitude that cannot pass through zero (Press et al. 2007, Numerical Recipes 3rd ed., sec. 17.2; Hairer, Norsett & Wanner 1993, doi:10.1007/978-3-540-78862-1).
  // Fix N1 (v5k), default 2 since v5o (0 = legacy, selectable): see Soil_Bgc.h (n_rootless_fix 0/1/2).
  int n_rootless_fix;
  // Refs (N1): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 29d72af8); restores N mass conservation.
  // Fixes N2/N3 (v5k), default 1 since v5o (0 = legacy, selectable): see Soil_Bgc.h (n_som_move_fix) and Vegetation_Bgc.h (n_nonvasc_extract).
  int n_som_move_fix, n_nonvasc_extract;
  // v5p: statistical daily split of the monthly C fluxes, output only
  // (0 = off, default; 1 = on; anything else FATAL). With 1 the *_DS daily
  // outputs (and DS_FALLBACK) may be requested in output_spec.csv; requesting
  // them with 0 is FATAL. No effect on the model state. See DailyCSplit.h.
  // Refs: Olsen & Randerson 2004, doi:10.1029/2003JD003968; Fisher et al. 2016,
  //   doi:10.5194/bg-13-4271-2016; principle of exact temporal disaggregation:
  //   Denton 1971, doi:10.1080/01621459.1971.10482227; Chow & Lin 1971, doi:10.2307/1928739.
  //   No published source for the exact method.
  int daily_c_split;
  // v5q: biological N fixation, model_settings.bnf_scheme (0 = off, default;
  // 1 PRO, 2 AET, 3 CONST) and the optional bnf_* parameters; see Bnf.h.
  // Refs: Meyerholt et al. 2016, doi:10.5194/bg-13-1491-2016; Cleveland et al. 1999,
  //   doi:10.1029/1999GB900014; Thornton et al. 2007, doi:10.1029/2006GB002868.
  bnf::Params bnf;
  // v5q-ndrain: N leaching bookkeeping fix, model_settings.n_leach_fix (0 = legacy, default;
  // 1 = the soil AVLN pools lose exactly the booked NLOST); see Soil_Bgc.h. Integers 0/1 only.
  // Refs: no published source (code bug, N mass conservation); see Soil_Bgc.h.
  int n_leach_fix;
  // v5q-negpool: model_settings.soil_negpool_fix (0 = legacy, default; 1 = no negative soil N
  // pools from the legacy AVLN clamp, negatives healed at month start, removed N booked as debt);
  // see Integrator.h. Integers 0/1 only.
  int soil_negpool_fix;
  // v5q-d2m-gate: model_settings.d2m_transfer_gate (0 = legacy, default; 1 = deep->mineral SOM
  // transfer only into thawed receiver thickness, max(running max ALD, previous-year ALD);
  // 2 = transfer off). Integers 0/1/2 only; see Soil_Bgc.h for the scheme and references.
  int d2m_transfer_gate;
  // wetland_deep_C phase 2: model_settings.deep_carbon (1 = deep soil C burial scheme of upstream
  // deep_carbon_v2; enable with "deep_carbon": 1 in config; 0 = v5q-gpp-fleaf2 burial path, bit-identical,
  // BINARY DEFAULT since prod/deepc-default-off, E. Jafarov 2026-11-20 "Flip the deep_carbon binary default to 0"). Integers
  // 0/1 only; see Soil_Bgc.h (deep_carbon) for the scheme and references.
  int deep_carbon;
  // model_settings.rhmoistfrozen_override: per-CMT override of cmt_bgcsoil rhmoistfrozen (CMT number -> value in [0,1]);
  // empty (default) = parameter-file values, bit-identical. See include/RhmoistfrozenOverride.h.
  std::map<int, double> rhmoistfrozen_override;
  // model_settings.moss_dyn (+ moss_dmax, moss_min_thick, moss_t_half, moss_bulkden, moss_cfrac):
  // dynamic live-moss thickness; mode 0 (default) = legacy static 0.01 m. See include/MossDyn.h.
  mossdyn::Params moss;
  // Hg tracer + MeHg index (model_settings.hg_*; hg_tracer 0 = off, default). See include/HgTracer.h.
  hgtr::Params hg;
  // v5q-layern-fix: model_settings.layer_n_remap_fix (0 = legacy, default, bit-identical;
  // 1 = layer organic N (orgn) and inorganic N (avln) follow the C pools through the
  // dynamic-soil-layer split/combine/remap, so per-layer C:N stays aligned and column N is
  // conserved). Integers 0/1 only; see Ground.h / Soil_Bgc.h.
  // Refs: layer structure and the organic-layer C<->thickness relation of the dynamic organic
  //   soil (DOS) module: Yi et al. 2009, doi:10.1029/2008JG000841; Yi et al. 2010,
  //   doi:10.1029/2010JG001302. The fix itself is a mass/stoichiometry bookkeeping
  //   (conservation) bug fix: no published source for the remap rule (N follows C).
  int layer_n_remap_fix;
  // v5q-layer-bookkeep: model_settings.layer_bookkeep_fix (0 = legacy, default, bit-identical;
  // 1 = four dynamic-soil-layer C/N bookkeeping (conservation) bug fixes, see Ground.h;
  // requires layer_n_remap_fix = 1). Integers 0/1 only, anything else FATAL.
  // Refs: layer structure / organic C<->thickness relation: Yi et al. 2009,
  //   doi:10.1029/2008JG000841; Yi et al. 2010, doi:10.1029/2010JG001302. The fixes are
  //   mass-conservation bookkeeping bug fixes: no published source.
  int layer_bookkeep_fix;
  // v5q-thawfrac-decomp: model_settings.thawfrac_decomp (0 = legacy, default, bit-identical;
  // 1 = soil decomposition environmental modifier of each layer blended by its thawed fraction,
  // see Soil_Bgc.h). Integers 0/1 only, anything else FATAL.
  // Refs: vertically resolved, per-layer decomposition with frozen-soil limitation: Koven et al. 2013,
  //   doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019 (CLM5), doi:10.1029/2018MS001583. Layer
  //   frozen fraction from the two-directional Stefan freeze/thaw fronts: Yi et al. 2009,
  //   doi:10.1029/2008JG000841. The linear thawed-fraction blend of the dvmdostem modifier
  //   (sub-layer mixing of the thawed and frozen parts): no published source.
  int thawfrac_decomp;
  // v5q-thawfrac-lmoist: model_settings.thawfrac_moist_mode (0 = default, thawed-part moisture
  // min(1, sws/f), bit-identical to v5q-leach-curn; 1 = layer-mean sws in the thawed part, see
  // Soil_Bgc.h). Integers 0/1 only, anything else FATAL; 1 requires thawfrac_decomp = 1.
  // Refs: layer-resolved decomposition with a per-layer moisture scalar from the layer liquid-water
  //   state and frozen-soil limitation: Koven et al. 2013, doi:10.5194/bg-10-7109-2013; Lawrence et
  //   al. 2019 (CLM5), doi:10.1029/2018MS001583. Layer frozen fraction from the Stefan freeze/thaw
  //   fronts: Yi et al. 2009, doi:10.1029/2008JG000841. The choice between thawed-part (sws/f) and
  //   layer-mean moisture for a partly frozen layer: no published source.
  int thawfrac_moist_mode;
  // v5q-rh-frozen: model_settings.rh_frozen_mode (0 = default, legacy frozen-part rate
  // rhmoistfrozen*Q10^(min(ts,0)/10) everywhere, bit-identical to v5q-humic-stefan; 1 = in the part of a
  // layer above the permafrost table the frozen-part rate is the unfrozen-water (thawed-substrate)
  // fraction phi(T) x rhmoist(liquid+ice saturation) x Q10^(min(ts,0)/10), see Soil_Bgc.h). Integers 0/1
  // only, anything else FATAL; 1 requires thawfrac_decomp = 1.
  // Refs: Schaefer & Jafarov 2016, doi:10.5194/bg-13-1991-2016 (Eqs. 3-6, Table 1);
//   Romanovsky & Osterkamp 2000, doi:10.1002/1099-1530(200007/09)11:3<219::AID-PPP352>3.0.CO;2-7;
//   Nicolsky et al. 2009, doi:10.1016/j.coldregions.2008.03.003; Kurylyk & Watanabe 2013,
//   doi:10.1016/j.advwatres.2013.07.016 (unfrozen-water power law); active-layer gate as
//   d2m_transfer_gate: Koven et al. 2013, doi:10.5194/bg-10-7109-2013, Lawrence et al. 2019,
//   doi:10.1029/2018MS001583; frozen-soil respiration observed: Mikan et al. 2002,
//   doi:10.1016/S0038-0717(02)00168-2, Natali et al. 2019, doi:10.1038/s41558-019-0592-8.
  int rh_frozen_mode;
  // v5q-gpp-fleaf: model_settings.gpp_fleaf_mode (0 = default, legacy: GPP has no leaf-phenology factor,
  // bit-identical; 1 = monthly GPP of every PFT is multiplied by the PFT's phenology index fleaf in [minleaf,1]
  // (restores the commented-out "gpp *= leaf" of Vegetation_Bgc::getGPP); 2 = as 1 for non-woody PFTs only).
  // Integers 0..2 only, anything else FATAL. See Vegetation_Bgc.h.
  // Refs: Raich et al. 1991, doi:10.2307/1941899 (TEM GPP with f(PHENOLOGY));
//   McGuire et al. 1992, doi:10.1029/92GB00219. Using the dvmdostem fleaf (normalised
//   transpiration recursion, Vegetation::phenology) as that factor: no published source.
//   Caveat: fleaf as a direct GPP multiplier is the original TEM formulation (EET-based relative leaf
//   area, Raich 1991 / McGuire 1992, for vascular vegetation types); applying it to the dvmdostem PFT
//   set, in particular non-vascular PFTs (Sphagnum, lichen) and CMT51 sedges, has NO published source
//   of its own (calibration choice, step22 / GPP_RECO_OPTIONS.md). DOIs checked on Crossref 2026-11-02.
  int gpp_fleaf_mode;
  // v5q-leach-curn: model_settings.n_leach_curn_fix (0 = legacy, default, bit-identical; 1 = the
  // drainage part of the N leaching rate uses the current (integrator-state) AVLN of the drainage
  // zone instead of the month-start AVLN, see Soil_Bgc.h). Integers 0/1 only, anything else FATAL;
  // 1 requires n_leach_fix = 1.
  // Refs: positivity of a non-negative ODE state needs a sink that vanishes with the state
  //   (Shampine et al. 2005, doi:10.1016/j.amc.2004.12.011; Burchard et al. 2003,
  //   doi:10.1016/S0168-9274(03)00101-6); leaching context as n_leach_fix (McNamara et al. 2008,
  //   doi:10.1002/hyp.6920; Khosh et al. 2017, doi:10.1002/2016jg003377). The fix itself:
  //   no published source (code defect, see Soil_Bgc.h).
  int n_leach_curn_fix;
  // NLOSS: model_settings.n_don_leach (0 = off, default, bit-identical; 1 = dissolved organic N (DON) leaching from
  // soil organic N, Soil_Bgc::donLayers) and n_don_sol (>= 0, finite; default 0; soluble fraction of SOM N in the
  // drainage-zone water per unit water, same concentration x flux form as the AVLN leaching:
  // DON = n_don_sol*(sum_dz orgn*fdz)/(sum_dz liq*fdz)*qdrain + n_don_sol*orgn[0]/liq[0]*qover, g N/m2/month).
  // The loss is booked in soi2l.orgnlost (1: replaces the baseline C:N-mismatch diagnostic, which never touched the
  // pools), removed from the ORGN pools, added to output NLOST and reported as DONLOST. Needs nfeed (no-op otherwise).
  // Refs: DON as the main N loss from unpolluted ecosystems with no N-gas/deposition sink: Perakis & Hedin 2002,
//   doi:10.1038/415416a; Hedin et al. 1995, doi:10.2307/1941208; Neff et al. 2003,
//   doi:10.1890/1540-9295(2003)001[0205:BITCDO]2.0.CO;2. The concentration x flux form copies the dvmdostem
//   AVLN leaching term; n_don_sol (soluble fraction of SOM N per mm of water) has NO published source (calibration).
  int n_don_leach;
  double n_don_sol;
  // v5q-humic-stefan (all three default off; see tests/README.md, docs/daily-mode-REFERENCES.md):
  //  humic_max_thick (m): 0 = off (legacy, bit-identical); otherwise a finite number in
  //    [0.02, 5.0] m = max thickness of a deep (humic) sublayer, see Organic.h. Anything else FATAL.
  //  stefan_front_resist_fix: 0 = legacy, 1 = thawing-front resistance from the thawed part of the
  //    front layer only, see Stefan.h. Integers 0/1 only, anything else FATAL.
  // Refs: Yi et al. 2009, doi:10.1029/2008JG000841; Yi et al. 2010, doi:10.1029/2010JG001302;
  //   Woo et al. 2004, doi:10.1029/2004GL019475. Both fixes: no published source (discretization).
  double humic_max_thick;
  int stefan_front_resist_fix;
  // Refs (N2): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 20b2723e); restores N mass conservation (N moves with C).
  // Refs (N3): no published source for the scheme; restores N mass conservation; bryophyte N uptake from the moss/peat layer: Turetsky 2003, doi:10.1639/05.
  // ET-split fixes (v5l), all OFF by default (0 = legacy, bit-identical); see
  // Vegetation_Env.h for the physics of each switch:
  //   et_fpc_once_fix    0/1  S1: apply the foliar projected cover (FPC) once in transpiration
  //   nv_snow_bury_fix   0/1  S2: no snow interception by moss/lichen buried by snow
  //     nv_snow_bury_depth (m, default 0.0): snowpack depth above which they count as buried
  //   rain_int_lai_fix   0/1  S3: rain interception capacity = ircoef*LAI with canopy storage
  //   nv_rain_surface    0/1/2 S4: moss/lichen rain interception is moss-surface water
  //     (1: evaporated as EVAP_MOSS, not canopy evaporation; 2: goes to the ground surface)
  int et_fpc_once_fix, nv_snow_bury_fix, rain_int_lai_fix, nv_rain_surface;
  double nv_snow_bury_depth;
  // Refs (S1-S4): see Vegetation_Env.h and docs/daily-mode-REFERENCES.md.
  static bool v5l_switches_valid(int fpc1, int bury, double bury_depth, int rint, int nvsurf) {
    return (fpc1 == 0 || fpc1 == 1) && (bury == 0 || bury == 1) && (bury_depth >= 0.0)
           && (rint == 0 || rint == 1) && (nvsurf >= 0 && nvsurf <= 2);
  }
  // Option 4 (v5j), OFF by default: daily surface energy balance (SEB) top
  // boundary (ported from the seb-explore exploration branch).
  // model_settings.seb_scheme: 0 = off (n-factor top boundary, unchanged);
  //   2 = SEB over snow only (calibration option): on days with snow on the
  //       ground the snow-surface temperature, melt and sublimation come from a
  //       daily skin energy balance (SW, forcing LW, H, sublimation, G); on
  //       snow-free days the n-factor boundary (nfactor(s)/nfactor(w)) is used
  //       as before (nfactor(w) then only acts on snow-free days with
  //       Tair <= 0, e.g. shoulder seasons; tested with the site values).
  //   1 = EXPERIMENTAL (exploration only, not recommended): SEB on all days,
  //       n-factors unused; snow-free LE = the model's own ET.
  //   Daily climate mode only. LW down: forcing variable 'lwdown' (W m-2) in the
  //   daily projected-climate file, wind: 'wind' (m s-1); see seb_lw_source.
  // Other keys (defaults): seb_z0_snow 0.001 m, seb_z0_soil 0.01 m (momentum
  //   roughness; z0h = z0/10), seb_zwind 10 m, seb_ztemp 2 m (forcing heights),
  //   seb_emis_snow 0.99, seb_emis_soil 0.97, seb_wind -1 (<0 = use forcing
  //   'wind', else constant m/s; 3.0 if no forcing), seb_minwind 0.5 m/s,
  //   seb_stab_b 10 (stable: CH *= 1/(1+b*Ri); 0 = neutral), seb_tran_frac 1
  //   (fraction of transpiration latent heat taken from the ground skin),
  //   seb_pres 100000 Pa, seb_lw_source 0 (0 = forcing 'lwdown' if present,
  //   1 = always parameterized: Prata 1996 clear sky + Crawford & Duchon 1999
  //   cloud from the model's SW cloudiness), seb_diag 0 (1 = write
  //   output_dir/seb_daily.csv).
  int seb_scheme;
  double seb_z0_snow, seb_z0_soil, seb_zwind, seb_ztemp, seb_emis_snow,
         seb_emis_soil, seb_wind, seb_minwind, seb_stab_b, seb_tran_frac,
         seb_pres;
  int seb_lw_source, seb_diag;
  // Phase 2b: model_settings.energy_diag (0 = off, default; 1 = daily energy-closure diagnostic
  // of the snow/soil thermal step written to output_dir/energy_daily.csv; output only). See
  // Soil_Env.h (EnergyDiag) and tests/regression/closure.py (energy check).
  int energy_diag;
  // Option C (enthalpy/stageC): thermal solver switch and its settings (model_settings).
  //  thermal_solver       0 = legacy Stefan fronts + Crank-Nicolson (default, bit-identical),
  //                       1 = implicit enthalpy solver (EnthalpySolver: nested Newton, Casulli &
  //                           Zanolli 2010 / Tubini et al. 2021), energy-conserving to round-off.
  //  thermal_sfcc         (solver 1) 1 = Schaefer & Jafarov 2016 curve (default), 0 = free water.
  //  thermal_face_mode    (solver 1) 0 = harmonic face conductivity (default), 1 = Tubini max rule.
  //  thermal_nl_solver    (solver 1) 0 = nested Newton (default), 1 = Katzenelson (sfcc 0 only).
  //  thermal_substeps     (solver 1) backward-Euler steps per day: 1, 2, 4 (default), 8, 12, 24 or 48.
  //                       Default is 4 when thermal_solver = 1 and the key is absent (Elchin, 2026-11-10).
  //                       With thermal_solver = 0 the key must be absent or 1.
  //  geothermal_flux_mode 0 = zero bottom flux (default, legacy), 1 = geothermal_flux [W m-2],
  //                       2 = per-cell map IO.geothermal_flux_file (variable geothermal_flux,
  //                       W m-2, Y/X grid of the run mask). Modes 1/2 need thermal_solver 1.
  //  Non-default solver-1 settings with thermal_solver 0 are FATAL. stefan_front_resist_fix is
  //  ignored (with a warning) under thermal_solver 1. Design: tools/enthalpy_bench/enthalpy_solver_design.md.
  int thermal_solver, thermal_sfcc, thermal_face_mode, thermal_nl_solver, thermal_substeps;
  int geothermal_flux_mode;
  double geothermal_flux;
  std::string geothermal_flux_file;
  // "" if the combination is valid, else the FATAL message
  static std::string thermal_switches_error(int solver, int sfcc, int face, int nl, int sub,
                                            int gmode, double gflux, const std::string& gfile);
  // Refs (SEB): bulk transfer, Brutsaert 1982, doi:10.1007/978-94-017-1497-6; simplified stability functions after Louis 1979, doi:10.1007/BF00117978
  //   (stable) and Dyer 1974, doi:10.1007/BF00240838 (unstable); LW: Prata 1996, doi:10.1002/qj.49712253306; Crawford & Duchon 1999,
  //   doi:10.1175/1520-0450(1999)038<0474:AIPFEE>2.0.CO;2; snow emissivity Warren 1982, doi:10.1029/RG020i001p00067; esat WMO-No. 8 (2008);
  //   safeguarded Newton, Press et al. 2007 (Numerical Recipes 3rd ed., sec. 9.4); see docs/daily-mode-REFERENCES.md.
  // seb_snow_tc: 0 = legacy Goodrich 1982 snow conductivity (default); 1 = Sturm et al. 1997
  //   k(rho) for rho <= 600 kg m-3 (floor 0.023). Independent of seb_scheme.
  int seb_snow_tc;
  // Refs: Sturm et al. 1997, doi:10.3189/S0022143000002781; legacy Goodrich 1982, doi:10.1139/t82-047.

  // Maps holding data about variables to be output at specific timesteps
  // C++11 would allow the use of unordered_maps, which have a faster
  // by-key access time.
  std::map<std::string, OutputSpec> daily_netcdf_outputs;
  std::map<std::string, OutputSpec> monthly_netcdf_outputs;
  std::map<std::string, OutputSpec> yearly_netcdf_outputs;

  std::string pid_tag;
  std::string caldata_tree_loc;
  int last_n_json_files;
  bool archive_all_json;
  bool tar_caljson;

  int changeclimate; // 0: default (up to run stage); 1: dynamical; -1: static
  int changeco2; // 0: default (up to run stage); 1: dynamical; -1: static
  bool dynamic_LAI; // True: calculate LAI as a function of vegc, False: use static_lai from CohortLookup 
  bool useseverity; // using fire severity inputs

  // Reburn fire master switch (Elchin 2026-11-09), OFF by default. model_settings.fire:
  //   0 (default) = no stage burns, whatever stage_settings.X.fire / X.dsb say (a WARNING is printed
  //                 if a stage asks for fire); the WildFire and Fireweed/Burnup code is never called.
  //   1 = fire on in the stages whose stage_settings.X.fire is true (falls back to X.dsb when the
  //       "fire" key is absent). Classic (severity-class) fire unless
  //       module_settings.dsb.fire.fire_process_wildfire = true (process-based Reburn model).
  // Integers 0/1 only (FATAL otherwise).
  int fire;
  // fire-balance fixes (Elchin 2026-11-12), both OFF by default (0 = legacy, bit-identical to 5d86bad8).
  // Integers 0/1 only (FATAL otherwise). See docs/WORK_NOTES_fire_balance.md.
  //   fire_n_redep_fix 1: the fire-emitted N re-deposition FirData.fire_a2soi.orgn (annual rate,
  //     = emitted N / FRI, output BURNAIR2SOILN) really enters the soil: 1/12 of it per month goes to
  //     the organic N (ORGN) of the top soil layer. Legacy gated it on CohortData.fri, which is never
  //     set, so the N was reported but never added.
  //   fire_c_bookkeep_fix 1: standing-dead C/N bookkeeping: (i) the monthly standing-dead fall to
  //     woody debris is zeroed when nothing falls (legacy kept the last month's value, creating C/N
  //     in DWD every month after the 9-yr fall window); (ii) at the end of the window the remaining
  //     standing dead falls to DWD instead of being deleted; (iii) when deadc0 is unknown (restart)
  //     the remainder falls linearly over the rest of the window; (iv) standing dead burned in a
  //     later fire is counted in the fire emissions (BURNVEG2AIRC/N) instead of vanishing.
  int fire_n_redep_fix;
  int fire_c_bookkeep_fix;
  // N leak fixes (Elchin 2026-11-12), both OFF by default (0 = legacy, bit-identical to 06c41688).
  // Integers 0/1 only (FATAL otherwise). See docs/WORK_NOTES_fire_balance.md.
  //   dwd_n_leak_fix 1: the N released by woody-debris decomposition (RHWDEB * WDEBRISN/WDEBRISC)
  //     goes to the organic N (ORGN) of the top soil layer. Legacy removed it from WDEBRISN with no
  //     destination (N lost every month DWD decomposes).
  //   deadroot_n_route_fix 1: the N of roots killed (not burned) by fire goes to soil ORGN by root
  //     fraction. Legacy added it to the SOMCR carbon pool (N lost, the same mass of C created).
  int dwd_n_leak_fix;
  int deadroot_n_route_fix;

  // ---- RTS / thermokarst (port of rts-regrow 7c9fd634, m2d not ported). docs/WORK_NOTES_rts.md
  // model_settings.thermokarst: integer 0 (default, legacy: nothing RTS is read, run or written)
  // or 1 (retrogressive thaw slumps from IO.hist_exp_thermokarst_file in tr and
  // IO.proj_exp_thermokarst_file in sc). FATAL otherwise. With 1 the RTS sub-keys below are read
  // (FATAL on wrong types / ranges); defaults are the rts-regrow v0.3 settings: floor RH cap,
  // floor export, floor anoxia, floor RH minimum, regrow, regrow N taper, regrow NAVLN exempt
  // and initiation on; RTS CH4 off. This fork's soil_negpool_fix, layer_n_remap_fix and
  // layer_bookkeep_fix default to 1 with thermokarst = 1 (apply_thermokarst_auto_switches).
  int thermokarst;
  bool useThermokarstSeverity = false; // (rts-regrow; unused placeholder)
  double tk_folr = -1.0;          // <0 keeps legacy RTS-branch removal (to thaw depth)
  double tk_c_resp_frac = 0.0;    // fraction of removed C/N respired; rest lateral export
  double tk_veg_remove_frac = 0.99;
  double tk_thaw_depth = 0.0;     // m; <=0 disables the instant-thaw step
  int tk_post_drainage = -1;      // -1 keep; 0 well-drained; 1 poorly-drained
  double tk_excess_fraction = 0.0; // excess-ice volume fraction (0 <= f < 0.8); 0 = off
  double tk_excess_top = 0.5;      // m below soil surface
  double tk_excess_bottom = 2.0;   // m below soil surface
  int tk_ch4_scheme = 1;   // thermokarst_ch4_scheme: 1 = scheme (a) (default), 2 = scheme (b) (rts-ch4-b)
  bool tk_ch4 = false;
  RTSMethaneParams tk_ch4par;
  RTSRegrowParams tk_regrow;  // post-slump vegetation recovery
  RTSFloorParams tk_floor;    // post-slump floor RH cap / export / anoxia / RH minimum
  bool tk_safetynet_conserve = true;  // thermokarst_safetynet_conserve: after an RTS initiation, soil safety-net
                                      // events conserve C and N (n_safetynet_conserve level 2 for this cell)
  bool tk_initiation = true;  // false: module on (ice) but never initiate an RTS
  // Parse and validate the RTS sub-keys of model_settings (FATAL on error). Static for unit tests.
  static void parse_thermokarst_settings(const Json::Value & ms, ModelData & md);
  // thermokarst = 1: soil_negpool_fix, layer_n_remap_fix, layer_bookkeep_fix default to 1 if absent
  static void apply_thermokarst_auto_switches(const Json::Value & ms, ModelData & md);

  // FW_MOD_START:
  // Switches to turn fire off for each run stage.  Fire in never on the pre-run stage:
  bool fire_on_EQ;
  bool fire_on_SP;
  bool fire_on_TR;
  bool fire_on_SC;
  // Wildfire ignitions modes: 0: explicit for TR/SC. 1: Use fire return interval, 2+: Reserved for future use.
  int fire_ignition_tr;
  int fire_ignition_sc;
  //Turn on the process based wildfire model:
  //The fire settings that follow only pertain if this is switch is set to true.
  bool fire_process_wildfire;
  //The maximum snow depth (cm) where a fire can start, i.e. the extinguishment limit. A negative value means to ignore snow presence:
  double fire_max_snow;
  bool fire_dynamic_fuel;//Calculate dynamic fuel moisture for dynamic fuel models.
  bool fire_moss_as_dead_fuel;//Should moss be treated as a dead fuel (true) or live fuel (false).
  bool fire_calculate_delta;//Calculate the fuel bed depth, AKA delta, (true) or use a fixed depth (false).
  double fire_heat_frac_to_soil;//The fraction of aboveground fire heat that enters the soil.
  double fire_gf_heat_loss_factor;//The fraction of heat lost from the soil.
  double fire_gf_surface_pd;//The maximum heat penetration depth for the soil surface heat transfer approximation (cm).
  double fire_gf_smolder_pd;//The maximum heat penetration depth for the smoldering heat transfer approximation (cm).
  double fire_gf_layer_thickness;//The soil layer thickness for the simulation (cm)
  int fire_temp_fm;//A temporaty parameter to force fuel model choice.
  double fire_windspeed;//A value to override the windspeed at the time of the fire (m/min).
  double fire_tempair;//A value to override the air temperature at the time of the fire (C).
  double fire_rh_pct;//A value to override the relative humidity at the time of the fire (%).
  double fire_dwd_combust_frac;//The fraction of dead woody debris that is consumed with fire.
  // FW_MOD_END.

  int cell_timelimit; //Time limit in seconds for cell computation time
  time_t cell_stime; //Start time per cell. Move to Runner?

  bool outSiteDay;

  bool get_envmodule();
  void set_envmodule(const std::string &s);
  void set_envmodule(const bool v);

  bool get_bgcmodule();
  void set_bgcmodule(const std::string &s);
  void set_bgcmodule(const bool v);

  bool get_dynamic_lai_module();
  void set_dynamic_lai_module(const std::string &s);
  void set_dynamic_lai_module(const bool v);

  bool get_ch4_module();
  void set_ch4_module(const std::string &s);
  void set_ch4_module(const bool v);

  bool get_runon_status();
  bool get_groundwater_status();

  bool get_dslmodule();
  void set_dslmodule(const std::string &s);
  void set_dslmodule(const bool v);

  bool get_dsbmodule();
  void set_dsbmodule(const std::string &s);
  void set_dsbmodule(const bool v);

  bool get_nfeed();
  void set_nfeed(const std::string &s);
  void set_nfeed(const bool v);

  bool get_avlnflg();
  void set_avlnflg(const std::string &s);
  void set_avlnflg(const bool v);

  bool get_baseline();
  void set_baseline(const std::string &s);
  void set_baseline(const bool v);


private:

  // the following 3 switches will control N modules in BGC
  bool avlnflg; // inorganic N in/out module - partial open N cycle

  bool nfeed; // when true, allows N uptake to be limited by soil conditions
  // which then controls plant growth. Basically its a switch
  // for soil-plant N process module.

  bool baseline;   // When true allowing ninput and nlost to be used for
  // adjusting c/n of soil - partial open N cycle


  bool envmodule;             // (Bio?)physical module on/off
  bool bgcmodule;             // BGC module on/off
  bool dynamic_lai_module;    // dynamic lai module on/off
  bool ch4_module; //This only matters if the bgc module is enabled
  
  bool runon_enabled;
  bool groundwater_enabled;

  bool dslmodule;  // dynamic soil layer module on/off
  bool dsbmodule;  // disturbance module on/off

  // Note: the dsl module ON lets the thickness, number and type of layers
  //       change. With dsl module OFF, the C and N content will change, but
  //       the thickness and number of layers should not change.

};

#endif /*MODELDATA_H_*/
