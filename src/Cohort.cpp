  /*
 *  Cohort.cpp
 *
 * Purpose: call TEM core processes at community (cohort)-level within a common grid
 *
 * History:
 *   June 28, 2011, by F.-M. Yuan:
 *     (1) Recoding based on DOS-TEM's code;
 *     (2) DVM concepts added
 *
 * Important Notes:
 *   (1) There are two sets of 'ed', 'bd': one set is for 'vegetation'
 *       with multiple PFTs; and another set is the integrated for all.
 *       These two is not same for PFTs, but same for 'ground'
 *
 */

#include <cstdlib>   // VEGLEAK diag (getenv)
#include <boost/filesystem.hpp>   // DIAGP0 (section 69)
#include "../include/NUptakeShare.h"   // NEXTRACT (c)
#include <cassert>
#include <cmath>
#include <string>
#include <map>
#include <fstream>

#include <boost/assign/list_of.hpp> // for 'list_of()'

#include "../include/TEMLogger.h"
#include "../include/TEMUtilityFunctions.h"

#include "../include/Cohort.h"
#include "../include/RhmoistfrozenOverride.h"
#include "../include/NFactorSelect.h"
#include "../include/DailyWaterOut.h"
#include "../include/BagEq.h"   // BAGEQ (section 80)
#include "../include/NLeachSplit.h"   // NLSPLIT (section 91)
#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96)
#include "../include/SinkBudget.h"   // SINKBUD (section 94)
#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97)
#include "../include/FrozenGate98.h"   // S98
#include "../include/FrozenRel100.h"   // S100
#include "../include/B2Warm101.h"   // S101
#include "../include/Restart102.h"   // S102
#include "../include/Restart103.h"   // S103
#include "../include/Restart104.h"   // S104
#include "../include/Restart105.h"   // S105
#include "../include/Restart107.h"   // S107
void nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // NLSPLIT (section 91), defined below
void sbdiagWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // SBDIAG (section 96), defined below
#include "../include/WinterNmin.h"   // WINTERN (section 83)
void bageqWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // BAGEQ (section 80), defined below
#include <limits>

extern src::severity_logger< severity_level > glg;

Cohort::Cohort() {
  BOOST_LOG_SEV(glg, info) << "Cohort constructor; instantiating a cohort object.";
}

Cohort::Cohort(int y, int x, ModelData* modeldatapointer):
    y(y), x(x), md(modeldatapointer) {

  BOOST_LOG_SEV(glg, info) << "Cohort constructor NEW STYLE!";
  
  BOOST_LOG_SEV(glg, info) << "Looking up and setting lat/lon for cohort...";
  std::pair<float, float> latlon = temutil::get_latlon(modeldatapointer->hist_climate_file, y, x);
  this->lat = latlon.first;
  this->lon = latlon.second;

  BOOST_LOG_SEV(glg, info) << "Make a CohortData...";
  this->cd = CohortData(); // empty? / uninitialized? / undefined? values...

  if (modeldatapointer->force_cmt >= 0) {
    this->cd.cmttype = modeldatapointer->force_cmt;
  } else {
    this->cd.cmttype = temutil::get_veg_class(modeldatapointer->veg_class_file, y, x);
  }
  this->cd.drainage_type = temutil::get_drainage_class(modeldatapointer->drainage_file, y, x);
  this->cd.cell_slope = temutil::get_scalar<double>(modeldatapointer->topo_file, "slope", y, x);
  this->cd.cell_aspect = temutil::get_scalar<double>(modeldatapointer->topo_file, "aspect", y, x);
  this->cd.cell_elevation = temutil::get_scalar<double>(modeldatapointer->topo_file, "elevation", y, x);

  BOOST_LOG_SEV(glg, info) << "Next, we build a CohortLookup object, properly configured with parameter directory and community type.";
  this->chtlu = CohortLookup( modeldatapointer->parameter_dir, temutil::cmtnum2str(cd.cmttype) );
  
  BOOST_LOG_SEV(glg, info) << "Create the vegetation object...";
  this->veg = Vegetation(this->cd.cmttype, modeldatapointer);
  this->soilbgc = Soil_Bgc();

  // might need to set the cd* and the ed* ???

  BOOST_LOG_SEV(glg, debug) << "Construct Climate object ...";

  // Fix (a) (v5i): vapor pressure units switch (static, before any climate is derived)
  Climate::vp_hpa_fix = modeldatapointer->vp_hpa_fix;
  Climate::svp_ice_fix = modeldatapointer->svp_ice_fix;   // Fix B1 (v5k)
  Stefan::fronts_fix = modeldatapointer->stefan_fronts_fix; // Fix B3 (v5k)
  Stefan::front_resist_fix = modeldatapointer->stefan_front_resist_fix; // v5q-humic-stefan (0 = legacy)
  Snow_Env::albedo_fix = modeldatapointer->snow_albedo_fix; // Fix B4 (v5k)
  Integrator::nmin_tol_fix = modeldatapointer->soil_nmin_tol_fix; // Fix C1 (v5k)
  Integrator::n_safetynet_conserve = modeldatapointer->n_safetynet_conserve; // Fix L1 (v5m)
  Soil_Bgc::n_extract_limiter = modeldatapointer->n_extract_limiter;  // Fix G1 (v5n)
  Soil_Bgc::n_extract_tau = modeldatapointer->n_extract_tau;          // G1 time scale
  Soil_Bgc::n_netnmin_rescale_guard = modeldatapointer->n_netnmin_rescale_guard; // Fix G3 (v5n)
  Integrator::soil_giveup_retry = modeldatapointer->soil_giveup_retry; // Fix G2 (v5n)
  Integrator::soil_giveup_diag = modeldatapointer->soil_giveup_diag;   // v5n diagnostics
  Integrator::soil_negpool_fix = modeldatapointer->soil_negpool_fix;   // Fix NP (v5q-negpool)
  Vegetation_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;  // NEXTRACT (c)
  Vegetation_Bgc::roottf_access = modeldatapointer->roottf_access;               // ROOTTF (0 = off)
  Vegetation_Bgc::roottf_pft_mask = modeldatapointer->roottf_pft_mask;
  Vegetation_Bgc::roottf_fthaw_min = modeldatapointer->roottf_fthaw_min;
  Vegetation_Bgc::roottf_liq_min = modeldatapointer->roottf_liq_min;
  Soil_Bgc::n_uptake_shared_cap = modeldatapointer->n_uptake_shared_cap;        // NEXTRACT (c)
  RestartData::nstarve_sidecar = (modeldatapointer->n_uptake_shared_cap == 3) ? 1 : 0;   // NSTARVE debt in a restart sidecar
  Vegetation_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;   // NORG
  Vegetation_Bgc::veg_rm_n_release = modeldatapointer->veg_rm_n_release;   // section 50 (default 0)
  Vegetation_Bgc::n_cut_cn_neutral = modeldatapointer->n_cut_cn_neutral;   // section 52 (default 0)
  Vegetation_Bgc::cnn_diag = (getenv("CNN_DIAG") != NULL);   // section 52 diag (stderr only)
  Soil_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;         // NORG
  if (modeldatapointer->n_org_uptake == 1) {   // NORG: this CMT's block (none or all a_p = 0: inactive, legacy path)
    std::string nerr;
    const int nr = norg::parseCMT(modeldatapointer->n_org_param_file, temutil::cmtnum2str(cd.cmttype), norgp, nerr);
    if (nr < 0) { std::cerr << "FATAL: n_org_param_file: " << nerr << std::endl; exit(EXIT_FAILURE); }
    std::cerr << "NORG: " << temutil::cmtnum2str(cd.cmttype) << (norgp.have ? " active" : " inactive (no block or all a_p = 0)")
              << " kn_mult=" << norgp.kn_mult << " q10=" << norgp.q10 << " phi=" << norgp.phi << " repay=" << norgp.repay << std::endl;
  }

  //On construction we assume historic climate, which will be
  // overwritten by projected climate later when necessary.
  this->climate = Climate(modeldatapointer->hist_climate_file, modeldatapointer->co2_file, y, x);

  // wetland (phase 3): per-cohort flags (model_settings.wetland; replaces the hard-coded CMT
  // lists and the shared ModelData::set_ch4_module mutation of the upstream branch)
  cd.is_wetland = modeldatapointer->is_wetland_cmt(cd.cmttype);
  cd.ch4_on = cd.is_wetland && modeldatapointer->wetland_ch4;
  cd.groundwater_status = cd.is_wetland && modeldatapointer->wetland_groundwater;
  cd.runon_status = cd.is_wetland && modeldatapointer->wetland_runon;
  if (cd.ch4_on) {
    this->climate.load_ch4(modeldatapointer->ch4_file);
  }

  this->climate.baseline_start = modeldatapointer->baseline_start;
  this->climate.baseline_end = modeldatapointer->baseline_end;
  this->climate.m2d_mean_preserving = modeldatapointer->m2d_mean_preserving; // m2d (default off)
  this->climate.eq_co2_mode = modeldatapointer->eq_co2_mode;   // phase 3 (0 = pre-merge)
  // Opt-in daily climate mode: projected climate file is daily.
  this->climate.daily_proj = modeldatapointer->daily_proj_climate;
  // Option 4 (v5j) SEB: extra LW/wind forcing only when on.
  this->climate.seb_extra = (modeldatapointer->seb_scheme > 0);
  this->climate.seb_lw_param = modeldatapointer->seb_lw_source;
  if (modeldatapointer->seb_wind >= 0.0) { this->climate.seb_wind_const = modeldatapointer->seb_wind; }
  //Prepare averaged input set for EQ stage
  this->climate.prep_avg_climate();

  // Build a mineral info object
  MineralInfo mineral_info = MineralInfo(modeldatapointer->soil_texture_file, y, x);

  // setup the ground with the mineral info object
  this->ground = Ground(mineral_info);

  BOOST_LOG_SEV(glg, debug) << "Setup the fire information, defaulting to HISTORIC explicit data.";
  this->fire = WildFire(modeldatapointer->fri_fire_file, modeldatapointer->hist_exp_fire_file,
                        this->cd.cell_slope, this->cd.cell_aspect, this->cd.cell_elevation, y, x,
                        this->lat, md);//FW_MOD

  // Hg tracer: the optional hg_state restart variable is read only when model_settings.hg_tracer = 1
  this->restartdata.read_hg_state = (modeldatapointer->hg.tracer == 1);

  // RTS (thermokarst): the explicit thermokarst input is read only when model_settings.thermokarst = 1
  if (modeldatapointer->thermokarst == 1) {
    BOOST_LOG_SEV(glg, debug) << "Setup the thermokarst information.";
    this->restartdata.read_tk_state = true;
    this->thermokarst = Thermokarst(modeldatapointer->hist_exp_thermokarst_file,
      this->cd.cell_slope, this->cd.cell_aspect, this->cd.cell_elevation, y, x);
  }


  this->soilenv = Soil_Env();
  
  // this seems to set a lot of pointers...
  // This might need to be the last step in creating a cohort...
  // after all the other components are ready...
  this->initialize_internal_pointers();
  
  // using initialize_internal_pointers() should obviate the need for this:
  // hack...
  //CohortData* cdp = &(this->cd);
  this->veg.setCohortData( &(this->cd) );

  
/*

  // domain
  Ground ground;

  // processes
  Vegetation_Env vegenv[NUM_PFT];
  Snow_Env snowenv;
  Soil_Env soilenv;
  SoilParent_Env solprntenv;

  Vegetation_Bgc vegbgc[NUM_PFT];

  // data
  EnvData ed[NUM_PFT];
  BgcData bd[NUM_PFT];
  EnvData * edall;
  BgcData * bdall;

  //FirData * fd;   // this for all PFTs and their soil

  Integrator vegintegrator[NUM_PFT];
  Integrator solintegrator;

*/

}

Cohort::~Cohort() {
};

/** Loads data from the projected explicit fire input file into internal datastructures. */
void Cohort::load_proj_explicit_fire(const std::string& proj_exp_fire_file){
  fire.load_projected_explicit_data(proj_exp_fire_file, y, x);
}

/** RTS (thermokarst = 1 only): projected explicit thermokarst input. */
void Cohort::load_proj_explicit_thermokarst(const std::string& proj_exp_thermokarst_file){
  thermokarst.load_projected_explicit_data(proj_exp_thermokarst_file, y, x);
}

/** Provides necessary data to Climate for loading projected climate data*/
void Cohort::load_proj_climate(const std::string& proj_climate_file){
  climate.load_proj_climate(proj_climate_file, y, x);
}

void Cohort::load_proj_co2(const std::string& proj_co2_file){
  climate.load_proj_co2(proj_co2_file);
}

void Cohort::load_ch4(const std::string& ch4_file){
  climate.load_ch4(ch4_file);
}


// initialization of pointers used in modules called here
void Cohort::initialize_internal_pointers() {

  // FIX: what if edall, bdall and fd are all NULL at this point!!!
  //      ?? This may not be a problem...they seem to get re-pointed later...

  // ecosystem domain
  veg.setCohortData(&cd);
  veg.setCohortLookup(&chtlu);
  ground.setBgcData(bdall);
  ground.setCohortLookup(&chtlu);

  // vegetation module pointers
  for (int i=0; i<NUM_PFT; i++) {
    veg.setEnvData(i, &ed[i]);
    veg.setBgcData(i, &bd[i]);
    vegenv[i].setCohortLookup(&chtlu);
    vegenv[i].setEnvData(&ed[i]);
    vegenv[i].setFirData(fd);
    vegbgc[i].setCohortLookup(&chtlu);
    vegbgc[i].setCohortData(&cd);
    vegbgc[i].setEnvData(&ed[i]);
    vegbgc[i].setBgcData(&bd[i]);
  }

  //snow-soil module pointers
  snowenv.setGround(&ground);
  snowenv.setCohortLookup(&chtlu);
  snowenv.setCohortData(&cd);
  snowenv.setEnvData(edall);
  soilenv.setGround(&ground);
  soilenv.setCohortLookup(&chtlu);
  soilenv.setCohortData(&cd);
  soilenv.setEnvData(edall);
  solprntenv.setGround(&ground);
  solprntenv.setEnvData(edall);
  soilbgc.setGround(&ground);
  soilbgc.setCohortLookup(&chtlu);
  soilbgc.setCohortData(&cd);
  soilbgc.setEnvData(edall);
  soilbgc.setBgcData(bdall);
  soilbgc.setFirData(fd);
  //fire module pointers
  fire.setCohortLookup(&chtlu);
  fire.setCohortData(&cd);
  fire.setAllEnvBgcData(edall, bdall);

  for (int i=0; i<NUM_PFT; i++) {
    fire.setBgcData(&bd[i], i);
  }

  fire.setFirData(fd);
  fire.setClimate(&climate);// FW_MOD
  fire.setGround(&ground);// FW_MOD

  // RTS / thermokarst module pointers (inert unless thermokarst = 1)
  thermokarst.setCohortLookup(&chtlu);
  thermokarst.setCohortData(&cd);
  thermokarst.setAllEnvBgcData(edall, bdall);
  for (int i=0; i<NUM_PFT; i++) {
    thermokarst.setBgcData(&bd[i], i);
  }
  thermokarst.setThermokarstData(tkdata);

  //BGC states change integration module pointers
  for (int i=0; i<NUM_PFT; i++) {
    vegintegrator[i].setBgcData(&bd[i]);
    vegintegrator[i].setVegetation_Bgc(&vegbgc[i]);
  }

  solintegrator.setBgcData(bdall);
  solintegrator.setSoil_Bgc(&soilbgc);
};

//The following 'set...' functions allow initialized data pointers
//  outside be used here
void Cohort::setModelData(ModelData* mdp) {
  md = mdp;
};

void Cohort::setProcessData(EnvData * alledp, BgcData * allbdp, FirData *fdp) {
  edall = alledp;
  bdall = allbdp;
  fd = fdp;
  bdall->cd = &cd;
  edall->cd = &cd;

  for (int i=0; i<NUM_PFT; i++) {
    bd[i].cd = &cd;
    ed[i].cd = &cd;
  }
};

/** As above, plus the RTS (thermokarst) data container. */
void Cohort::setProcessData(EnvData * alledp, BgcData * allbdp, FirData *fdp, ThermokarstData * tdp) {
  setProcessData(alledp, allbdp, fdp);
  tkdata = (tdp != NULL) ? tdp : &tk_own;
};

//re-initializing for a new community of all PFTs sharing same
//  atm/snow-soil domains within a grid
void Cohort::initialize_state_parameters() {

  // 7/10/2015 EXPERIMENT. Seems to help with soil temperature, but TDeep still comes out nan
  edall->update_from_climate(this->climate, 0, 0);
  for (int ipft = 0; ipft < NUM_PFT; ++ipft) {
    this->ed[ipft].update_from_climate(this->climate, 0, 0);
  }

  veg.initializeState();      // <==== mostly set values from chtlu...
  veg.initializeParameter();  // <==== mostly set values from chtlu...

  // pft needs to be initialized individually for 'envmodule' and 'bgcmodule'
  for (int ip=0; ip<NUM_PFT; ip++) {
    vegenv[ip].ipft = ip;
    vegbgc[ip].ipft = ip;
    //set-up paramters for vegetation processes
    vegenv[ip].initializeParameter();
    vegbgc[ip].initializeParameter();

    vegbgc[ip].initializeState();
    vegenv[ip].initializeState();
  }

  // initialize dimension/structure for snow-soil
  // first read in the default initial parameter for snow/soil
  ground.initParameter(); // doesn't seem to touch any Layers...

  snowenv.initializeParameter();
  soilenv.initializeParameter();
  soilenv.frozen_infil_eice = md->frozen_infil_eice; // DRAFT (daily-structural)
  SoilLayer::kersten_form = md->kersten_form; // DRAFT (tvc-summer)
  SoilLayer::org_tc_scheme = md->org_tc_scheme; // Option 1 (v5h)
  SoilLayer::moss_tc_scheme = md->moss.tc_scheme; // moss_tc_scheme (0 = legacy); include/MossDyn.h
  SoilLayer::moss_tc_kdry = md->moss.tc_kdry;
  SoilLayer::moss_tc_ksat = md->moss.tc_ksat;
  SoilLayer::moss_tc_ksolid = md->moss.tc_ksolid;   // moss_tc_scheme 2
  soilenv.moss_water_scheme = md->moss.water_scheme; // moss_water_scheme (0 = legacy)
  soilenv.moss_bsw = md->moss.w_bsw; soilenv.moss_psisat = md->moss.w_psisat; soilenv.moss_thetasat = md->moss.w_thetasat;
  ground.moss_water_scheme = md->moss.water_scheme;
  if (md->moss.water_scheme == 1 && md->thermal_solver != 1) {
    std::cerr << "FATAL: model_settings.moss_water_scheme 1 needs thermal_solver 1 (the enthalpy solver freezes the "
              << "moss water and the water-window remap books its enthalpy)" << std::endl;
    exit(EXIT_FAILURE);
  }
  SoilLayer::org_tc_kunf   = md->org_tc_kunf;
  SoilLayer::org_tc_kfrz   = md->org_tc_kfrz;
  SoilLayer::org_tc_dry    = md->org_tc_dry;
  SoilLayer::org_tc_thre_f = md->org_tc_thre_f;
  SoilLayer::org_tc_thre_h = md->org_tc_thre_h;
  SoilLayer::org_tc_depth  = md->org_tc_depth;
  soilenv.org_drain_rate   = md->org_drain_rate;   // Option 2 (v5h)
  soilenv.org_drain_thre_f = md->org_drain_thre_f;
  soilenv.org_drain_thre_h = md->org_drain_thre_h;
  soilenv.org_drain_depth  = md->org_drain_depth;
  SoilLayer::mineral_tcsolid    = md->mineral_tcsolid;    // Option 3 (v5h)
  SoilLayer::mineral_vhcsolid   = md->mineral_vhcsolid;
  SoilLayer::mineral_tcdry_form = md->mineral_tcdry_form;
  soilenv.soil_evap_beta = md->soil_evap_beta;       // DRAFT (daily-structural)
  soilenv.seb_scheme    = md->seb_scheme;           // Option 4 (v5j) SEB
  soilenv.energy_diag   = md->energy_diag;          // phase 2b energy-closure diagnostic (0 = off)
  // Option C: thermal solver switch (0 = legacy, default; see ModelData.h)
  soilenv.thermal_solver    = md->thermal_solver;
  soilenv.thermal_sfcc      = md->thermal_sfcc;
  soilenv.thermal_face_mode = md->thermal_face_mode;
  soilenv.thermal_nl_solver = md->thermal_nl_solver;
  soilenv.thermal_substeps  = md->thermal_substeps;
  soilenv.snowmelt_heat_cap = md->snowmelt_heat_cap ? 1 : 0;   // default 0 (legacy)
  soilenv.snow_thermal_closure = md->snow_thermal_closure ? 1 : 0;   // default 0 (legacy)
  soilenv.snow_enth_trace = md->snow_enth_trace;   // default 0 (off)
  snowenv.thermal_solver    = md->thermal_solver;
  ground.enthalpy_remap     = (md->thermal_solver == 1) ? 1 : 0;
  ground.snow_empty_cleanup = md->snow_empty_cleanup;
  soilenv.geothermal_flux_Wm2 = 0.0;
  if (md->geothermal_flux_mode == 1) {
    soilenv.geothermal_flux_Wm2 = md->geothermal_flux;
  } else if (md->geothermal_flux_mode == 2) {
    const double g = temutil::get_scalar<double>(md->geothermal_flux_file, "geothermal_flux", y, x);
    if (!(g == g) || fabs(g) > 10.0) {
      std::cerr << "FATAL: geothermal_flux at (y,x) = (" << y << "," << x << ") in " << md->geothermal_flux_file
                << " must be finite and within [-10, 10] W m-2 (got " << g << ")" << std::endl;
      exit(EXIT_FAILURE);
    }
    soilenv.geothermal_flux_Wm2 = g;
  }
  soilenv.seb_z0_snow   = md->seb_z0_snow;
  soilenv.seb_z0_soil   = md->seb_z0_soil;
  soilenv.seb_zwind     = md->seb_zwind;
  soilenv.seb_ztemp     = md->seb_ztemp;
  soilenv.seb_emis_snow = md->seb_emis_snow;
  soilenv.seb_emis_soil = md->seb_emis_soil;
  soilenv.seb_wind      = md->seb_wind;
  soilenv.seb_minwind   = md->seb_minwind;
  soilenv.seb_stab_b    = md->seb_stab_b;
  soilenv.seb_tran_frac = md->seb_tran_frac;
  soilenv.seb_pres      = md->seb_pres;
  SnowLayer::snow_tc_form = md->seb_snow_tc;
  ground.snow_scheme = md->snow_scheme;               // snow classes (default 0 = legacy)
  if (md->snow_scheme == 1) {
    std::string f = md->snow_class_file.empty() ? md->parameter_dir + "snow_classes.json" : md->snow_class_file;
    std::string err;
    if (!snowclass::load(f, chtlu.cmtcode, md->snow_class_override, ground.snowcls, err)) {
      std::cerr << "FATAL: snow_scheme = 1: " << err << std::endl;
      exit(EXIT_FAILURE);
    }
    std::cerr << "snow_scheme=1 " << chtlu.cmtcode << " class=" << ground.snowcls.name
              << " k_dh=" << ground.snowcls.k_dh << " wind_term=" << ground.snowcls.wind << " file=" << f << std::endl;
  }
  soilenv.richards_infil_fix = md->richards_infil_fix; // Fix B2 (v5k)
  soilenv.richards.dt_fix = md->richards_dt_fix;       // bug R1 (default 0 = legacy)
  soilenv.richards.mass_guard = md->richards_mass_guard;   // bug R2 (default 0 = legacy)
  soilenv.richards.mass_tol_mm = md->richards_mass_tol_mm;
  soilenv.richards.sat_deriv_fix = md->richards_sat_deriv_fix;   // bug R2 root-cause fix (default 0)
  soilenv.richards.ksat_harmonic = md->richards_ksat_harmonic;   // R2 candidate A (default 0)
  soilenv.richards.lowsat_deriv_fix = md->richards_lowsat_deriv_fix;   // R2 candidate B (default 0)
  if (md->moss.water_scheme == 1) {
    // moss_water_scheme 1 (Task 7 water-leak fix): the scheme routes moss drainage into the
    // Richards infiltration in bursts, often onto a partly frozen column, which exposes two
    // legacy soil-water bugs that destroy or create water (Gydan T1: -1.2 % of P):
    //  B2  Richards.cpp:45-57 early return (bdraindepth <= fstsoill->z) books infil into the
    //      Richards copy of EnvData, so the water is lost (autumn freeze-up, about -1 mm/yr);
    //  R1  Richards.cpp:195-206 a rejected substep re-solves with the old dt_dz, so the day
    //      fluxes are applied for more than SEC_IN_DAY (wet days, +3..5 % of infil, +1.9 mm/yr).
    // Both fixes already exist behind switches; scheme 1 forces them on. Legacy (scheme 0)
    // keeps the user-chosen values, so output with the moss switches off is bit-identical.
    soilenv.richards_infil_fix = 1;
    soilenv.richards.dt_fix = 1;
  }
  soilenv.frozen_liq_cap = md->frozen_layer_liq_cap;   // 0 = legacy
  soilenv.richards.frozen_liq_cap = md->frozen_layer_liq_cap;
  soilenv.runon_energy_mode = md->runon_energy_mode;   // phase 3 v2 (0 = legacy)
  soilenv.keep_expelled_water = md->keep_expelled_water; // 0 = legacy (expelled water -> qdrain)
  ground.pay_expelled_enthalpy = (md->keep_expelled_water == 1 && cd.is_wetland && cd.drainage_type == 1 && md->thermal_solver == 1);
  soilbgc.ch4_conserve = md->ch4_conserve;             // phase 3 v2 (0 = legacy)
  soilbgc.ch4_daily = md->ch4_daily;                   // phase 3 v2 (0 = monthly snapshot)
  bdall->reco_ch4ox_output = md->reco_ch4ox_output;   // output only (0 = legacy)
  soilbgc.n_rootless_fix = md->n_rootless_fix;         // Fix N1 (v5k)
  soilbgc.n_som_move_fix = md->n_som_move_fix;         // Fix N2 (v5k)
  soilbgc.bnfp = md->bnf;                              // v5q BNF (scheme 0 = off)
  soilbgc.n_leach_fix = md->n_leach_fix;               // v5q-ndrain (0 = legacy)
  soilbgc.d2m_transfer_gate = md->d2m_transfer_gate;   // v5q-d2m-gate (0 = legacy)
  soilbgc.deep_carbon = md->deep_carbon;               // wetland_deep_C phase 2 (1 = deep C; binary default 0 = legacy)
  { // rhmoistfrozen_override (empty = file value, default). See include/RhmoistfrozenOverride.h.
    double rv = 0.0;
    soilbgc.rmf_override_on = rmfo::lookup(md->rhmoistfrozen_override, temutil::cmtcode2num(chtlu.cmtcode), rv) ? 1 : 0;
    soilbgc.rmf_override_val = rv;
    if (soilbgc.rmf_override_on) {
      std::cerr << "rhmoistfrozen_override: " << chtlu.cmtcode << " rhmoistfrozen " << chtlu.rhmoistfrozen
                << " (parameter file) -> " << rv << std::endl;
    }
  }
  soilbgc.thawfrac_decomp = md->thawfrac_decomp;       // v5q-thawfrac-decomp (0 = legacy)
  soilbgc.thawfrac_moist_mode = md->thawfrac_moist_mode; // v5q-thawfrac-lmoist (0 = sws/f)
  soilbgc.nimmob_thawshare = md->nimmob_thawshare;       // NIMMOB_THAWSHARE (0 = legacy)
  soilbgc.rh_frozen_mode = md->rh_frozen_mode;           // v5q-rh-frozen (0 = legacy)
  soilbgc.n_leach_curn_fix = md->n_leach_curn_fix;     // v5q-leach-curn (0 = legacy)
  soilbgc.n_don_leach = md->n_don_leach; soilbgc.n_don_sol = md->n_don_sol; // NLOSS (0 = off)
  soilbgc.fire_n_redep_fix = md->fire_n_redep_fix;     // fire-balance fix (0 = legacy)
  soilbgc.dwd_n_leak_fix = md->dwd_n_leak_fix;         // N leak fix (0 = legacy)
  ground.layer_n_remap_fix = md->layer_n_remap_fix;    // v5q-layern-fix (0 = legacy)
  ground.layer_bookkeep_fix = md->layer_bookkeep_fix;  // v5q-layer-bookkeep (0 = legacy)
  ground.organic.humic_max_thick = md->humic_max_thick; // v5q-humic-stefan (0 = off)
  for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].n_nonvasc_extract = md->n_nonvasc_extract; } // Fix N3 (v5k)
  for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].gpp_fleaf_mode = md->gpp_fleaf_mode; }       // v5q-gpp-fleaf (0 = legacy)
  for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].fire_c_bookkeep_fix = md->fire_c_bookkeep_fix; } // fire-balance fix (0 = legacy)
  for (int ip = 0; ip < NUM_PFT; ip++) {   // ET-split fixes S1-S4 (v5l), default 0
    vegenv[ip].fpc_once_fix       = md->et_fpc_once_fix;
    vegenv[ip].nv_snow_bury_fix   = md->nv_snow_bury_fix;
    vegenv[ip].nv_snow_bury_depth = md->nv_snow_bury_depth;
    vegenv[ip].rain_int_lai_fix   = md->rain_int_lai_fix;
    vegenv[ip].interception_scheme = md->interception_scheme; // wetland phase 3 (0 = legacy)
    vegenv[ip].nv_rain_surface    = md->nv_rain_surface;
  }
  soilenv.snowenvp      = &snowenv;
  soilbgc.initializeParameter();

  ground.initDimension();   // read-in snow/soil structure from 'chtlu', does not appear to touch Layer objects...?

  // FIX THIS!
  // reset the soil texture data from grid-level soil.nc, rather than 'chtlu',
  // Note that the mineral layer structure is already defined above
  //if (md->runmode.compare("multi") == 0) {
  //  float z = 0;
  //
  //  for (int i = 0; i < ground.mineralinfo.num; i++) {
  //    z += ground.mineralinfo.dz[i];
  //
  //    if (z <= 0.30) {   //assuming the grid top-soil texture is for top 30 cm
  //      BOOST_LOG_SEV(glg, warn) << "NOT IMPLEMENTED YET!!! Setting mineral texture...";
  //      //ground.mineralinfo.texture[i] = gd->topsoil;
  //    } else {
  //      BOOST_LOG_SEV(glg, warn) << "NOT IMPLEMENTED YET!!! Setting mineral texture...";
  //      //ground.mineralinfo.texture[i] = gd->botsoil;
  //    }
  //  }
  //}


  // Set-up the snow-soil-soilparent structure
  // snow updated daily, while soil dimension at monthly
  ground.initLayerStructure(&cd.d_snow, &cd.m_soil);

  cd.d_soil = cd.m_soil;

  //initializing snow/soil/soilparent env state
  //  conditions after layerStructure done
  snowenv.initializeNewSnowState(); //Note: ONE initial snow layer as new snow

  soilenv.initializeState();

  solprntenv.initializeState();

  this->getSoilFineRootFrac_Monthly();

  // initializing soil bgc state conditions
  soilbgc.initializeState();

  //integrating the individual 'bd' initial conditions into
  //  'bdall' initial conditions, if veg involved
  getBd4allveg_monthly();

  // fire processes
  fd->init();

  fire.initializeState();

  fire.initializeParameter();

  // RTS (thermokarst): monthly RTS data start at zero (output only when off)
  tkdata->init();
  for (int im = 0; im < 12; im++) { year_tkdata[im] = *tkdata; }
  if (md->thermokarst == 1) { thermokarst.initializeState(); }
  
  BOOST_LOG_SEV(glg, debug) << "Done with Cohort::initStatepar()!  " << ground.layer_report_string("depth thermal ptr desc");
}

//void Cohort::prepareAllDrivingData() {
//
//  // FIX: as of 8/13/2015, this function is never being called...
//  // climate monthly data for all atm years
//
//  //fire driving data (if input) for all years
//  if (!md->get_friderived() && !md->runeq) {
//    fire.prepareDrivingData();
//  }
//};

// climate daily data for one year
// 08-27-2015 UNUSED
//void Cohort::prepareDayDrivingData(const int & yrindx, const int & usedatmyr) {
//  //default climate/co2 setting
//  bool changeclm = true;
//  bool changeco2 = true;
//
//  if (md->runeq) {
//    changeclm = false;
//    changeco2 = false;
//  } else if (md->runsp) {
//    changeco2 = false;
//  }
//
//  // preparing ONE year daily driving data
//  if (true/*timer->eqend*/) {
//    //run the model after eq stage, climate and co2
//    //  driver controlled by setting in control file.
//    if (md->changeclimate == 1) {
//      changeclm = true;
//    } else if (md->changeclimate == -1) {
//      changeclm = false;
//    }
//
//    if (md->changeco2 == 1) {
//      changeco2 = true;
//    } else if (md->changeco2 == -1) {
//      changeco2 = false;
//    }
//
//  } else {
//    //run the model at eq stage, climate and co2
//    //  driver not controlled by setting in control file.
//  }
//};

// Optional monthly N-balance check (env NBAL_DIAG set; off by default):
// prints total ecosystem N (veg structural+labile, standing dead, soil
// ORGN+AVLN, woody debris) at month start/end and the external N fluxes.
static double nbal_total(Cohort* c) {
  double n = c->bdall->m_sois.wdebrisn;
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (c->cd.m_veg.vegcov[ip] > 0.) {
      n += c->bd[ip].m_vegs.strn[I_leaf] + c->bd[ip].m_vegs.strn[I_stem] + c->bd[ip].m_vegs.strn[I_root]
           + c->bd[ip].m_vegs.labn + c->bd[ip].m_vegs.deadn;
    }
  }
  for (int i = 0; i < c->cd.m_soil.numsl; i++) { n += c->bdall->m_sois.orgn[i] + c->bdall->m_sois.avln[i]; }
  return n;
}
void Cohort::updateMonthly(const int & yrcnt, const int & currmind,
                           const int & dinmcurr, std::string stage) {

  BOOST_LOG_SEV(glg, info) << "Cohort::updateMonthly. Year: "
                            << yrcnt << " Month: " << currmind << " dinmcurr: "
                            << dinmcurr;

  //
  if(currmind==0) {
    cd.beginOfYear();
  }

  BOOST_LOG_SEV(glg, debug) << "Clean up before a month starts.";
  cd.beginOfMonth();
  // v5p daily_c_split: output only (reads the model, writes only ds_* / daily driver copies)
  const bool ds_on = (md->daily_c_split == 1) && md->get_envmodule() && md->get_bgcmodule();
  if (ds_on) { ds_begin_month(); }
  if (md->thermokarst == 1) { tk_set_month_flags(); }  // RTS (thermokarst only)
  // Hg tracer (hg_tracer = 1 only): C snapshot at the start of the month; every later C-moving
  // sub-step is bracketed by hg_track (reads C only).
  const bool hg_on = (md->hg.tracer == 1);
  hgtr::Snap hg_a;
  const hgtr::Flux hg_nof;
  if (hg_on) { hg_month_begin(currmind, hg_a); }
  static const bool nbal_diag = (md->thermokarst == 1) && getenv("NBAL_DIAG") != NULL;  // RTS diagnostic
  const double nbal_n0 = nbal_diag ? nbal_total(this) : 0.0;
  if(md->get_envmodule()) {
  
    BOOST_LOG_SEV(glg, debug) << "RIGHT BEFORE updateMonthlyEnv()"
                              << ground.layer_report_string("depth thermal ptr");
  
    BOOST_LOG_SEV(glg, info) << "Run the environmental module - updates water/thermal processes to get (bio)physical conditions.";
    updateMonthly_Env(currmind, dinmcurr);
    if (ds_on) { ds_snapshot_soil(ds_env_numsl, ds_env_z, ds_env_dz, NULL); }
    // RTS (thermokarst only): this year's ALD, used as the "previous-year" ALD of the RTS step
    // (rts-regrow EnvData::prev_year_ald, set in grnd_endOfMonth at month 11)
    if (md->thermokarst == 1 && currmind == 11) { tk_prev_ald = edall->y_soid.ald; }
    if (hg_on) { hg_track(hg_a, hg_nof, "env"); }
    
    BOOST_LOG_SEV(glg, debug) << "RIGHT AFTER updateMonthlyEnv() yr:"
                              << yrcnt << " m:" << currmind << " "
                              << ground.layer_report_string("depth thermal ptr");

  }

  BOOST_LOG_SEV(glg, debug) << "Update the current dimension/structure of veg-snow/soil column (domain).";
  // Option C (thermal_solver 1): enthalpy change of layer thickness/redivision and BGC
  const double enth_hl = (md->thermal_solver == 1) ? soilenv.columnEnthalpyE() : 0.0;
  const double enth_wl = (md->thermal_solver == 1) ? soilenv.columnWaterE() : 0.0;
  updateMonthly_DIMveg(currmind, md->get_dynamic_lai_module());
  updateMonthly_DIMgrd(currmind, md->get_dslmodule());
  if (hg_on) { hg_track(hg_a, hg_nof, "dim"); }

  if(md->get_bgcmodule()) {
    BOOST_LOG_SEV(glg, debug) << "Run the BGC processes to get the C/N fluxes.";
    BOOST_LOG_SEV(glg, debug) << "RIGHT BEFORE updateMonthly_Bgc()" << ground.layer_report_string("depth CN");
    updateMonthly_Bgc(currmind, dinmcurr);
    if (ds_on) { ds_snapshot_soil(ds_bgc_numsl, ds_bgc_z, ds_bgc_dz, ds_bgc_type); }
    if (hg_on) {   // Hg tracer: this month's NPP, RH (+ CH4 production) and woody-debris RH
      hgtr::Flux f;
      for (int ip = 0; ip < NUM_PFT; ip++) {
        if (cd.m_veg.vegcov[ip] > 0.) {
          for (int j = 0; j < NUM_PFT_PART; j++) { f.npp[ip][j] = bd[ip].m_a2v.npp[j]; }
        }
      }
      for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
        f.decomp[il] = bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il]
                     + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
        if (cd.ch4_on) {   // CH4 production is taken from the SOM pools (Soil_Bgc::deltac)
          f.decomp[il] += bdall->m_soi2soi.ch4_rawc[il] + bdall->m_soi2soi.ch4_soma[il]
                        + bdall->m_soi2soi.ch4_sompr[il] + bdall->m_soi2soi.ch4_somcr[il];
        }
      }
      f.decomp_wd = bdall->m_soi2a.rhwdeb;
      if (md->hg.t2_doc == 1) { for (int il = 0; il < MAX_SOI_LAY; il++) { hg_doc_rh[il] = f.decomp[il]; } }   // DOC step 1
      if (md->hg.doc_c_loss == 1) {   // DOC step 2: production from the CO2 decomposition only (P <= RH; CH4 production stays CH4)
        const int nsl = std::min(cd.m_soil.numsl, MAX_SOI_LAY);
        for (int il = 0; il < MAX_SOI_LAY; il++) {
          hg_doc_rh[il] = (il < nsl) ? bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il] + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il] : 0.0;
        }
      }
      {   // deposition: hg_dep_file series (calendar year from the stage) or the constant hg_dep_soil
        const hgtr::DepVal dv = hgtr::dep_at(md->hg, hg_cal_year(yrcnt, stage), currmind + 1);
        f.dep_soil = dv.rate / 12.0; f.veg_scale = dv.veg_scale;
        if (md->hg.t2 == 1) {   // T2 phase 1 (hg_t2): deposition components, canopy, snow and radiation of the month
          f.t2 = 1; f.dep_soil = 0.0;
          double py = 0.0;
          for (size_t i = 0; i < climate.rain_d.size() && i < climate.snow_d.size(); i++) { py += climate.rain_d[i] + climate.snow_d[i]; }
          f.dep_wet = (md->hg.t2_wetprec == 1 && py > 0.0) ? dv.wet * std::fmax(0.0, edall->m_a2l.prec) / py : dv.wet / 12.0;
          f.dep_dry2 = dv.dry2 / 12.0; f.dep_dry0 = dv.dry0 / 12.0; f.dep_soil0 = dv.soil0 / 12.0;
          for (int ip = 0; ip < NUM_PFT; ip++) { f.lai[ip] = cd.m_veg.lai[ip]; f.vegcov[ip] = cd.m_veg.vegcov[ip]; }
          if (md->hg.t2_ev_light == 1) {   // re-emission fix R: vascular-canopy ground transmission exp(-sum klai LAI vegcov)
            double x = 0.0;
            for (int ip = 0; ip < NUM_PFT; ip++) {
              const double lai = cd.m_veg.lai[ip], cov = cd.m_veg.vegcov[ip];
              if (chtlu.nonvascular[ip] == 0 && std::isfinite(lai) && lai > 0.0 && std::isfinite(cov) && cov > 0.0) { x += chtlu.klai[ip] * lai * cov; }
            }
            f.gtrans = std::exp(-x);
          }
          if (md->hg.t2_ev_air == 1 || md->hg.t2_ev_diff == 1) {   // re-emission fix R / evasion B: monthly layer liquid / ice (mm) and porosity
            auto ps = [](double v) { return (std::isfinite(v) && v > 0.0 && v < 1.0e5) ? v : 0.0; };
            for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
              f.liq[il] = ps(edall->m_sois.liq[il]); f.ice[il] = ps(edall->m_sois.ice[il]); f.por[il] = ps(cd.m_soil.por[il]);
            }
          }
          f.swe = edall->m_snws.swesum; f.melt = edall->m_snw2soi.melt; f.sublim = edall->m_snw2a.sublim;
          f.sw = edall->m_a2l.nirr; f.cosz = hgtr::cosz24(this->lat, hgtr::mid_doy(currmind)); f.ndays = hgtr::days_in(currmind);
          if (md->hg.t2_foliar == 2 || md->hg.t2_evasion == 1) {   // T2 phase 3: GPP by PFT, air T, CO2, layer T
            for (int ip = 0; ip < NUM_PFT; ip++) {
              if (cd.m_veg.vegcov[ip] > 0.) { double g = 0.0; for (int j = 0; j < NUM_PFT_PART; j++) { const double x = (md->hg.gs_ingpp == 1) ? bd[ip].m_a2v.ingpp[j] : bd[ip].m_a2v.gpp[j]; if (std::isfinite(x) && x > 0.0) g += x; } f.gpp[ip] = g; }
            }
            f.ta = std::isfinite(edall->m_atms.ta) ? edall->m_atms.ta : 0.0; f.co2 = std::isfinite(edall->m_atms.co2) ? edall->m_atms.co2 : 0.0;
            for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) { f.ts[il] = std::isfinite(edall->m_sois.ts[il]) ? edall->m_sois.ts[il] : 0.0; }
          } else if (md->hg.t2_thawrel == 1) {   // T2 phase 6b: layer T (thawed test of the thaw release)
            for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) { f.ts[il] = std::isfinite(edall->m_sois.ts[il]) ? edall->m_sois.ts[il] : 0.0; }
          }
          if (md->hg.wash > 0.0) { f.rain = (std::isfinite(edall->m_a2l.rnfl) && edall->m_a2l.rnfl > 0.0) ? edall->m_a2l.rnfl : 0.0; }   // T2 phase 4: rainfall (wash-off)
        }
      }
      hg_track(hg_a, f, "bgc");
      if (md->hg.mehg == 1) { hg_mehg_month(f); }
    }
    BOOST_LOG_SEV(glg, debug) << "RIGHT AFTER updateMonthly_Bgc()" << ground.layer_report_string("depth CN");
    if (md->diag_layer_nstate == 1) { diagLayerNstate(yrcnt, currmind, stage); }   // DIAGP0 (output only)
    if (bageq::on == 1) { bageqWrite(*this, yrcnt, currmind, stage); }   // BAGEQ (section 80, output only)
    if (nlsplit::on == 1) { nlsplitWrite(*this, yrcnt, currmind, stage); }   // NLSPLIT (section 91, output only)
    if (sbdiag::on == 1) { sbdiagWrite(*this, yrcnt, currmind, stage); }   // SBDIAG (section 96, output only)

  }
  if (md->thermal_solver == 1) {
    soilenv.enth_bk_layer += soilenv.columnEnthalpyE() - enth_hl;   // solid/water mass at cell T
    soilenv.enth_wk_layer += soilenv.columnWaterE() - enth_wl;
  }

  if(md->get_dsbmodule()) {
    BOOST_LOG_SEV(glg, debug) << "Run the disturbance model.";
    const double enth_hf = (md->thermal_solver == 1) ? soilenv.columnEnthalpyE() : 0.0;
    updateMonthly_Dsb(yrcnt, currmind, stage);
    if (md->thermal_solver == 1) { soilenv.enth_bk_fire += soilenv.columnEnthalpyE() - enth_hf; }
    if (hg_on) {   // Hg tracer: fire emission (veg + standing dead + soil + woody debris C)
      hgtr::Flux f;
      const FirData & fm = year_fd[currmind];
      const double fv = fm.fire_v2a.orgc, fs = fm.fire_soi2a.orgc;
      f.burn = (std::isfinite(fv) && fv > 0.0 ? fv : 0.0) + (std::isfinite(fs) && fs > 0.0 ? fs : 0.0);
      hg_track(hg_a, f, "fire");
    }
  }

  // RTS / thermokarst (model_settings.thermokarst = 1 only), after fire, in tr-run and sc-run only
  // (excess-ice set-up and melt, regrow GPP record, initiation from the explicit file). With thermal_solver 1 the enthalpy change of
  // the slump restructuring is booked with the disturbance term (enth_bk_fire).
  if (md->thermokarst == 1 && md->get_envmodule() && md->get_bgcmodule() &&
      (stage == "tr-run" || stage == "sc-run")) {   // rts-regrow ran it in the tr disturbance step
    const double enth_ht = (md->thermal_solver == 1) ? soilenv.columnEnthalpyE() : 0.0;
    updateMonthly_Thermokarst(yrcnt, currmind, stage);
    if (md->thermal_solver == 1) { soilenv.enth_bk_fire += soilenv.columnEnthalpyE() - enth_ht; }
    if (hg_on) {   // Hg tracer: RTS lateral export and respiration
      hgtr::Flux f;
      const ThermokarstData & t = year_tkdata[currmind];
      auto pos = [](double v) { return (std::isfinite(v) && v > 0.0) ? v : 0.0; };
      f.lateral = pos(t.thermokarst_soi2lat.orgc) + pos(t.thermokarst_soi2lat.vegc);
      f.pot_decomp = pos(t.thermokarst_soi2a.orgc) + pos(t.thermokarst_v2a.orgc);
      hg_track(hg_a, f, "rts");
    }
  } else {
    // RTS not run this month (thermokarst = 0, or not a tr/sc stage): DRAINTYPE output reports the
    // cohort's drainage class instead of the -1 placeholder (output only; nothing reads it back)
    year_tkdata[currmind].thermokarst_soid.drainage_type = cd.drainage_type;
  }

  BOOST_LOG_SEV(glg, debug) << "Clean up at the end of the month";
  cd.endOfMonth();
  BOOST_LOG_SEV(glg, debug) << "Soil aggregation at end of month";
  //This call clears m_soid and updates it to the proper summed values
  // from m_sois. This is especially important after fire, because
  // otherwise the model enters the next month's integration with
  // old values.
  this->bdall->soil_updatePools(currmind);
  if (hg_on) { hg_track(hg_a, hg_nof, "end"); hg_prev = hg_a; hg_have_prev = true; }
  if (hg_on && md->hg.transport == 1) {   // Hg tracer: downward transport of dissolved Hg with the month's soil water
    hgtr::Flux ft; ft.tr = 1;
    auto pos = [](double v) { return (std::isfinite(v) && v > 0.0 && v < 1.0e5) ? v : 0.0; };
    ft.q_in = pos(edall->m_soi2l.qinfl); ft.q_out = pos(edall->m_soi2l.qdrain);
    for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
      ft.liq[il] = pos(edall->m_sois.liq[il]); ft.ice[il] = pos(edall->m_sois.ice[il]); ft.por[il] = pos(cd.m_soil.por[il]);
      // lateral drainage of the month by soil layer: Richards layer_drain is 1-based (element il + 1 = soil layer il)
      if (il + 1 < MAX_SOI_LAY) { for (int id = 0; id < std::min(dinmcurr, 31); id++) { ft.drain_l[il] += pos(edall->daily_layer_drain[id][il + 1]); } }
    }
    if (md->hg.t2 == 1 && md->hg.t2_diss == 1) {   // T2 phase 2: the month's days for the dissolved-Hg sub-steps
      ft.nd = std::min(dinmcurr, 31);
      for (int id = 0; id < ft.nd; id++) {
        ft.dq_in[id] = pos(edall->daily_qinfl[id]); ft.dq_over[id] = pos(edall->daily_qover[id]); ft.d_melt[id] = pos(hg_dmelt[id]);
        for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
          ft.d_liq[id][il] = pos(hg_dliq[id][il]); ft.d_ice[id][il] = pos(hg_dice[id][il]);
          if (il + 1 < MAX_SOI_LAY) { ft.d_drain[id][il] = pos(edall->daily_layer_drain[id][il + 1]); }
        }
      }
    }
    ft.year = hg_cal_year(yrcnt, stage);   // T2 phase 6b (thaw_track)
    if (md->hg.t2_fconn_trait == 1) {   // FCONN F2: daily water table (mode 2) and cell slope (mode 3)
      ft.wt_on = 1; for (int id = 0; id < std::min(ft.nd, 31); id++) { ft.d_wt[id] = hg_dwt[id]; }
      ft.slope = std::isfinite(cd.cell_slope) ? cd.cell_slope : 0.0;
    }
    if (md->hg.t2_doc == 1 && md->hg.t2_diss == 1) {   // DOC step 1: diagnostic DOC of the month (C unchanged); concentrations for the Kd
      hgtr::doc_geom(hgdoc, hg_a, currmind);
      const bool dump = (md->hg.doc_dump == 1 && (stage == "tr-run" || stage == "sc-run"));
      hgtr::DocState d0; if (dump) { d0 = hgdoc; }
      hgtr::doc_days(md->hg, hgdoc, hg_a, ft, hg_doc_rh, hg_dts, ft.d_cdoc, (md->hg.t2_doc_hglim == 1) ? &ft.dfl : nullptr);
      if (md->hg.t2_doc_hglim == 1) { ft.dhg_on = 1; }   // DOC step 2: the day's DOC fluxes for the Hg(II) cap
      if (md->hg.doc_c_loss == 1) {   // DOC step 2 (E1 partition, E1b sunk DOC mineralised): the DOC production of the decomposed C is
        // not CO2, its mineralised and sunk parts are: RHSOM (month, year) and NEP change by -(prod - min - sink) = -(export + retained +
        // pool change); the SOM pools are untouched. doclost = export + retained (leaves the column).
        const double adj = -(hgdoc.prod_m - hgdoc.min_m - hgdoc.sink_m);
        hgdoc.adj_m = adj; hgdoc.adj_y += adj;
        bdall->m_soi2a.rhsom += adj; bdall->y_soi2a.rhsom += adj;
        bdall->m_l2a.nep -= adj; bdall->y_l2a.nep -= adj;
        bdall->m_soi2l.doclost = hgdoc.exp_m + hgdoc.ret_m; bdall->y_soi2l.doclost = hgdoc.exp_y + hgdoc.ret_y;
      }
      ft.cdoc_on = (md->hg.t2_doc_hg == 1) ? 1 : 0; ft.cref_eff = hgdoc.cref_cur;   // D1b
      if (dump) {   // output only: the month's DOC drivers and results (offline fit, src/doc in the work tree notes)
        std::ofstream o(md->output_dir + "hg_doc_dump.txt", std::ios::app); o.precision(17);
        const int nb = std::min(hg_a.nsl, MAX_SOI_LAY);
        o << "M " << ft.year << " " << currmind << " " << ft.nd << " " << nb << " " << hgtr::doc_fconn(md->hg, hg_a) << "\n";
        for (int l = 0; l < nb; l++) { o << "L " << l << " " << hg_a.type[l] << " " << hg_a.soil[l] << " " << hg_a.dz[l] << " " << hg_doc_rh[l] << " " << d0.d[l] << "\n"; }
        for (int id = 0; id < ft.nd; id++) {
          o << "D " << id << " " << ft.dq_over[id] << " " << ft.dq_in[id] << "\n";
          for (int l = 0; l < nb; l++) { o << "W " << id << " " << l << " " << ft.d_liq[id][l] << " " << ft.d_ice[id][l] << " " << ft.d_drain[id][l] << " " << hg_dts[id][l] << "\n"; }
        }
        o << "E " << hgdoc.prod_m << " " << hgdoc.min_m << " " << hgdoc.exp_m << " " << hgdoc.ret_m << " " << hgdoc.sink_m << " " << hgdoc.wat_m << " " << hgdoc.bal_m << "\n";
        for (int l = 0; l < nb; l++) { o << "P " << l << " " << hgdoc.d[l] << " " << hgdoc.conc_m[l] << "\n"; }
      }
    }
    hgtr::thaw_track(md->hg, hg, hg_a, ft);
    hg_do_step(hg_a, hg_a, ft);
  }
  if (hg_mlag_pend) {   // phase M2 (hg_t2_mehg_lag = 1): the month's MeHg update after the transport
    hg_mlag_pend = false; hgtr::mehg_month(md->hg, hg, hg_mlag_a, hg_mlag_t, hg_mlag_nsl, hg_mlag_ch4, (md->hg.t2_mehg_frzd == 1) ? hg_mlag_f : nullptr);
  }
  if (nbal_diag) {
    const ThermokarstData & t = year_tkdata[currmind];
    // plant N uptake not taken from any soil layer (non-vascular uptake is a
    // parameterized external source: deposition/fixation): an implicit input
    double next = 0.;
    for (int il = 0; il < cd.m_soil.numsl; il++) { next += bdall->m_soi2v.nextract[il]; }
    if (Vegetation_Bgc::n_org_uptake == 1) { for (int il = 0; il < cd.m_soil.numsl; il++) { next += bdall->m_soi2v.nextract_org[il]; } }   // NORG
    const double vegin = bdall->m_soi2v.snuptakeall + bdall->m_soi2v.lnuptake - next;
    // columns: yr m N0 N1 avlninput orgninput avlnlost orgnlost tk_lat tk_resp vegin
    // (in 'baseline' mode orgnlost is the C:N-budget mismatch; it is not
    //  removed from the pools, so it is not part of the N balance)
    // last column: RTS regrow external N to veg/organic layer (TKREGROWN)
    fprintf(stderr, "NB %d %d %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n", yrcnt, currmind,
            nbal_n0, nbal_total(this), bdall->m_a2soi.avlninput, bdall->m_a2soi.orgninput,
            bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost,
            t.thermokarst_soi2lat.orgn + t.thermokarst_soi2lat.vegn,
            t.thermokarst_soi2a.orgn + t.thermokarst_v2a.orgn, vegin, t.thermokarst_soid.regrow_n);
  }


  // v5p daily_c_split (output only): split this month's C fluxes into days.
  if (ds_on) {
    updateMonthly_DailyCSplit(dinmcurr);
  } else if (md->daily_c_split == 1) {
    dcsplit::clear(ds_daily); ds_flags = 0;
  }

  if(currmind == 11) {
    BOOST_LOG_SEV(glg, debug) << "Clean up at end of year.";

    // v5q-d2m-gate: keep this year's ALD for next year's gate (Refs: see Soil_Bgc.h);
    // v5q-rh-frozen: rh_frozen_mode 1 uses the same previous-year ALD for its permafrost table.
    if ((md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2 || frzrh::deep_mode != 0 || frzrh::nrel != 0) && md->get_envmodule()) {
      cd.d2m_ald_prevyr = fmax(0.0, edall->y_soid.ald);
    }

    cd.endOfYear();
  }

  BOOST_LOG_SEV(glg, debug) << "Synchronize the RestartData object with the model's state...";
  this->set_restartdata_from_state();
  BOOST_LOG_SEV(glg, debug) << "TODO: ouput some data!";
};

/////////////////////////////////////////////////////////////////////////////////

/////////////////////////////////////////////////////////
//Environment Module Calling at monthly time-step, but involving daily time-step loop
/////////////////////////////////////////////////////////
void Cohort::updateMonthly_Env(const int & currmind, const int & dinmcurr) {
  BOOST_LOG_NAMED_SCOPE("env")
  //Yuan: note that the Veg-Env module calling is for a few PFTs within ONE cohort
  //  1) ed calling is done for each PFTs within the module
  //  2) Env-module calling is done for one PFT, so needs loop for vegetation-relevant processes

  // (i) the n factor for soil temperature calculation from Tair

  //20180913
  //Prior to this, there was an attempt to modify nfactor based on
  //season and whether the pft was coniferous or deciduous. While that
  //might be more accurate if done correctly, that code had been commented 
  //out for years, and so was removed. 
  //Value from Klene 2001 (summer values) and Kade 2006.
  //edall->d_soid.nfactor = 0.9; //using seasonally dynamic nfactors (below)

  // (ii)Initialize the yearly/monthly accumulators, which are accumulating at the end of month/day in 'ed'
  for (int ip=0; ip<NUM_PFT; ip++) {
    // PROBLEM: looks like cd.d_veg.vegcov is not initialized yet??? (-77777).
    // Looks like the m_veg.vegcov is...so we will use it instead...
    if (cd.m_veg.vegcov[ip] > 0.0) {
      if(currmind==0) {
        ed[ip].atm_beginOfYear();
        ed[ip].veg_beginOfYear();
        ed[ip].grnd_beginOfYear();
      }

      ed[ip].atm_beginOfMonth();
      ed[ip].veg_beginOfMonth();
      ed[ip].grnd_beginOfMonth();
    }
  }

  //
  if(currmind==0) { // zero all (most?) of the EnvData.y_atms values...
    edall->atm_beginOfYear();
    edall->veg_beginOfYear();
    edall->grnd_beginOfYear();
  }

  edall->atm_beginOfMonth();
  edall->veg_beginOfMonth();
  edall->grnd_beginOfMonth();

  // (iii) daily light/water processes at plant canopy
  // Fix (b) (v5i): tdrv used to be declared uninitialized here, yet it selects
  // the n-factor below before being set from today's Tair, i.e. the legacy
  // selection uses the PREVIOUS day's Tair, and on the first day of each month
  // an uninitialized value (undefined behaviour). In the v5h binary that stack
  // slot held a stale stack address (e.g. 0x00007ffd..., read as a tiny
  // positive denormal ~6.95e-310; checked with gdb on bin_v5h), so day 1 of
  // every month used the SUMMER n-factor. Initializing tdrv to a positive value
  // (only its sign matters before it is set below) makes that behaviour defined
  // and keeps the legacy output bit-identical; nfactor_sameday = 1 is the fix.
  double tdrv = nfactor_sel::TDRV_MONTH_START;
  double daylength;
  BOOST_LOG_NAMED_SCOPE("D") {
  for(int id = 0; id < dinmcurr; id++) {
    int doy = temutil::day_of_year(currmind, id);

    BOOST_LOG_SEV(glg, debug) << "Beginning of Env module's day loop."
                              << " midx=" << currmind
                              << " id=" << id
                              << " doy=" << doy << ground.layer_report_string("depth thermal hydro ptr");

    daylength = temutil::length_of_day(this->lat, doy);

    //Kade 2006 found summer nfactors of 1.17-1.24 for undisturbed tundra
    // and winter nfactors ~0.38-0.57 (for soil, not snow)
    // Karunaratne and Burn 2003 found that winter nfactors depend on
    // snow thickness, especially for snow thickness < 60cm.
    // When there is snow cover in dvm-dos-tem, the nfactor determines the
    // relationship between the air temp and the snow surface temp.
    // Raleigh et al 2013 showed that dewpoint temperature is the best
    // proxy for snow surface temperature. In the future we can bring in
    // that calculation; for now, just use air surface temp in winter (Raleigh
    // shows it's well-correlated but air tends to be warmer by ~5 deg C).

    // Refs: n-factor (Klene et al. 2001, doi:10.1080/15230430.2001.12003416); the fix removes an uninitialised selector (code bug, upstream 419a4eb3, commit 9b3a4840).
    // Fix (b) (v5i), OFF by default: model_settings.nfactor_sameday. 1 = select
    // the n-factor from the CURRENT day's Tair (climate.tair_d[doy], the value
    // update_from_climate() puts into d_atms.ta below); 0 (default) = legacy,
    // the previous day's Tair (tdrv, defined since v5i, see above).
    // (selection logic in include/NFactorSelect.h, unchanged; seam for unit tests)
    double tsel = nfactor_sel::selector_tair(md->nfactor_sameday,
                                             (double)climate.tair_d[doy], tdrv);
    //summer nfactor (max nfactor); if airtemp is freezing, use winter nfactor
    edall->d_soid.nfactor = nfactor_sel::select_nfactor(tsel, soilenv.envpar.nfactor_s,
                                                        soilenv.envpar.nfactor_w);


    /* Daily processes for a Cohort, Environmental module...
       Have to use our Climate object to update our EnvData objects's daily
       climate arrays.

       Climate carries daily data for a whole year in 1D vectors

       EnvData carries single values for temp, co2, prec, rainfall, snowfall,
       nirr, par, and vapor pressure.

       NOTE: Climate must have already setup its daily structures!

    */
    this->edall->update_from_climate(climate, currmind, id);

    //Initialize some daily variables for 'ground'
    cd.beginOfDay();
    edall->grnd_beginOfDay();
    for(int ip=0; ip<NUM_PFT; ip++){
      ed[ip].grnd_beginOfDay();
    }
    //'edall' in 'atm' must be assgined to that in 'ed' for each PFT
    assignAtmEd2pfts_daily();

    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.d_veg.vegcov[ip] > 0.0) {
        if (cd.d_veg.nonvascular[ip] <= 0) {   // for vascular plants
          // get the soil moisture controling factor on plant transpiration
          double frootfr[MAX_SOI_LAY];

          for (int i=0; i<MAX_SOI_LAY; i++) {
            frootfr[i] = cd.m_soil.frootfrac[i][ip];
          }

          //d_vegd.btran and d_soid.r_e_ij are outputs
          ed[ip].d_vegd.btran = soilenv.getSoilTransFactor(
                                     ed[ip].d_soid.r_e_ij,
                                     ground.fstsoill, frootfr);
          //ed[ip].d_vegd.btran = 0.0;

          //for (int il=0; il<MAX_SOI_LAY; il++) {
          //  ed[ip].d_vegd.btran += ed[ip].d_soid.fbtran[il];
          //}

        } else {
        // for NON-VASCULAR plants - needs further algorithm development
          double rh = ed[ip].d_atmd.vp / ed[ip].d_atmd.svp;

          if ( rh >= 0.60 || (ed[ip].d_soid.sws[0] > 0.60) ) {
            ed[ip].d_vegd.btran = 1.0;
          } else {
            ed[ip].d_vegd.btran = 0.0;
          }
          // Refs: no published source for the scheme; rationale: water mass conservation (reported ET must leave storage); context: Heijmans et al. 2004, doi:10.1016/j.agrformet.2003.12.006.
          if (md->nonvasc_trans_withdraw == 1) {
            // Fix (c) (v5j): water source = first shallow organic layer
            // (index 0 of r_e_ij / root_water_up); none if it is not thawed.
            for (int il=0; il<MAX_SOI_LAY; il++) { ed[ip].d_soid.r_e_ij[il] = 0.0; }
            Layer* nvl = ground.fstshlwl;
            if (nvl != NULL && nvl->isSoil && nvl->tem >= 0.01) {
              ed[ip].d_soid.r_e_ij[0] = 1.0;
            } else {
              ed[ip].d_vegd.btran = 0.0;
            }
          }
        }

        // calculate vegetation light/water dynamics at daily timestep
        vegenv[ip].nonvasc = cd.d_veg.nonvascular[ip];           // v5l S2/S4 context
        vegenv[ip].snow_depth = edall->d_snws.snowthick;         // v5l S2 (start-of-day snowpack, m)
        vegenv[ip].updateRadiation(cd.m_veg.lai[ip], cd.m_veg.fpc[ip]);
        vegenv[ip].updateWaterBalance(daylength, cd.m_veg.lai[ip], cd.m_veg.fpc[ip]);
        // ALT fix 1: transpiration's VPD term uses single-leaf conductance (not fpc-scaled);
        // scale to ground area here so reported EET and soil uptake share the tran*fpc basis.
        // Refs (S1): double FPC scaling introduced by commit 28167031; cover applied once as in LPJ (Gerten et al. 2004, doi:10.1016/j.jhydrol.2003.09.029),
        //   LPJmL4 (Schaphoff et al. 2018, doi:10.5194/gmd-11-1343-2018) and CLM5 Tech Note eq. 2.7.68; FPC = 1-exp(-k LAI), Monsi & Saeki 1953 (transl. doi:10.1093/aob/mci052).
        ed[ip].d_v2a.tran *= cd.d_veg.fpc[ip];
      }
    }
    if (md->nonvasc_trans_withdraw == 1) {
      // Fix (c) (v5j): non-vascular transpiration cannot exceed the liquid
      // water of its source layer above the layer minimum (shared by all
      // non-vascular PFTs, in PFT order).
      Layer* nvl = ground.fstshlwl;
      double nv_avail = 0.0;
      if (nvl != NULL && nvl->isSoil) {
        nv_avail = fmax(0.0, nvl->liq - nvl->minliq * (1.0 - nvl->frozenfrac));
      }
      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.d_veg.vegcov[ip] > 0.0 && cd.d_veg.nonvascular[ip] > 0) {
          ed[ip].d_v2a.tran = fmax(0.0, fmin(ed[ip].d_v2a.tran, nv_avail));
          nv_avail -= ed[ip].d_v2a.tran;
        }
      }
    }

    //CLM3 Equation 7.82
    //Effective root fraction per layer as a weighted sum over PFTs
    double eq782_num[MAX_SOI_LAY];
    double eq782_den[MAX_SOI_LAY];
    //il starts at one to skip the moss layer
    for(int il=0; il<MAX_SOI_LAY; il++){
      eq782_num[il] = 0.;
      eq782_den[il] = 0.;
      for(int ip=0; ip<NUM_PFT; ip++){

        // Per-PFT transpiration (Vegetation_Env::updateWaterBalance) is already on a ground-area
        // basis: its forcing is FPC-scaled there (rnfl/snfl, swdown, par * foliar_projected_cover),
        // and getEd4allveg_daily()/getEd4land_daily() report EET as the plain sum over PFTs.
        // Weighting by fpc again here double-applied FPC; use the same basis as the reported EET.
        if (cd.d_veg.vegcov[ip] > 0.0) {
          eq782_num[il] += ed[ip].d_soid.r_e_ij[il] * ed[ip].d_v2a.tran;
          eq782_den[il] += ed[ip].d_v2a.tran;
        }

      }

      if(eq782_den[il] == 0){
        edall->d_soid.r_e_i[il] = 0;
      }
      else{
        edall->d_soid.r_e_i[il] = eq782_num[il] / eq782_den[il];
      }

      if(edall->d_soid.r_e_i[il] != edall->d_soid.r_e_i[il]){
        BOOST_LOG_SEV(glg, warn) << "NaN in r_e_i";
      }

    }

    //CLM3 Equation 7.81
    double weighted_veg_tran = 0.;
    for(int ip=0; ip<NUM_PFT; ip++){
      // Same basis as reported EET (edall->d_v2a.tran = sum over PFTs with vegcov>0); see above.
      if (cd.d_veg.vegcov[ip] > 0.0) {
        weighted_veg_tran += ed[ip].d_v2a.tran;
      }
    }
    if(weighted_veg_tran != weighted_veg_tran){
      BOOST_LOG_SEV(glg, warn) << "weighted_veg_tran is NaN";
    }

    //CLM3 Equation 7.80
    //
    //updatesoilSM stuff. Do here or there?

    // integrating daily 'veg' portion in 'ed' of all PFTs for 'edall'
    getEd4allveg_daily();

    //accumulating daily soil trans factor into edall
    getSoilTransfactor4all_daily();

    /*
        if (cd.year==1 && doy==37){
          cout<<"checking";
        }
    //*/
    tdrv = edall->d_atms.ta; // (legacy: also the n-factor selector for the NEXT day)
    //Snow-soil Env-module: ground/soil temperatur e- moisture
    //  dynamics at daily timestep
    //note: hydrology is done separately for snow and soil,
    //      but thermal process is done as a continuous column
    //      so, thermal process (including phase changing) is carried
    //      out before hydrological process

    //snow-soil temperature, including snow-melting and
    //  soil water phase changing
    soilenv.updateDailyGroundT(tdrv, daylength);
    if (md->energy_diag == 1) { // phase 2b energy-closure diagnostic (output only)
      static long edg_day = 0;
      std::ofstream ef((md->output_dir + "energy_daily.csv").c_str(), std::ios::app);
      if (edg_day == 0) {
        ef << "day,doy,tsurf,snow,nsnow,nfront,h0,h1,gtop,gbot,res,snowmk";
        if (md->thermal_solver == 1) { // Option C columns (see Soil_Env.h EnergyDiag)
          ef << ",src,clip,init,equil,bsnow,bwater,blayer,bfire,unattr,resday,solves,fallbacks,rsnow,rwater,wlayer,remapfb";
          if (md->snowmelt_heat_cap) { ef << ",mdir,mcc,mmelt,mret"; }
          if (md->snow_thermal_closure) { ef << ",snleak,snleak_n"; }   // switch on only (off: file unchanged)
        }
        ef << "\n";
      }
      const EnergyDiag& q = soilenv.energydiag;
      ef.precision(10);
      ef << edg_day << "," << doy << "," << q.tsurf << "," << (ground.toplayer->isSnow ? 1 : 0) << "," << q.nsnow << ","
         << q.nfront << "," << q.h0 << "," << q.h1 << "," << q.gtop << "," << q.gbot << "," << q.res << "," << q.snowmk;
      if (md->thermal_solver == 1) {
        ef << "," << q.src << "," << q.clip << "," << q.init << "," << q.equil << "," << q.bsnow << "," << q.bwater
           << "," << q.blayer << "," << q.bfire << "," << q.unattr << "," << q.resday << "," << q.solves << ","
           << q.fallbacks << "," << q.rsnow << "," << q.rwater << "," << q.wlayer << "," << q.remapfb;
        if (md->snowmelt_heat_cap) { ef << "," << q.mdir << "," << q.mcc << "," << q.mmelt << "," << q.mret; }
        if (md->snow_thermal_closure) { ef << "," << q.snleak << "," << q.snleak_n; }
      }
      ef << "\n";
      edg_day++;
    }
    if (md->seb_diag > 0) { // Option 4 (v5j) SEB: daily diagnostics (output only)
      static long seb_day = 0;
      std::ofstream sf((md->output_dir + "seb_daily.csv").c_str(), std::ios::app);
      if (seb_day == 0) {
        sf << "day,doy,ta,tsurf,nfactor,used,snow,swin,alb,lwsky,lwin,lwout,h,le,g,qmelt,wind,fc,lam,t1,iters\n";
      }
      const SebDiag& s = soilenv.sebdiag;
      sf << seb_day << "," << doy << "," << tdrv << "," << (s.used ? s.ts : tdrv * edall->d_soid.nfactor) << ","
         << edall->d_soid.nfactor << "," << s.used << "," << (ground.toplayer->isSnow ? 1 : 0);
      if (s.used) {
        sf << "," << s.swin << "," << s.alb << "," << s.lwsky << "," << s.lwin << "," << s.lwout << "," << s.h << ","
           << s.le << "," << s.g << "," << s.qmelt << "," << s.wind << "," << s.fc << "," << s.lam << "," << s.t1 << "," << s.iters;
      } else {
        sf << ",,,,,,,,,,,,,,";
      }
      sf << "\n";
      seb_day++;
    }
    //snow water/thickness changing - must be done after 'T' because of melting
    { // Option C (thermal_solver 1): book the enthalpy change of the snow module
      Soil_Env::EnthSnap es;   // Stage C2: energy-conserving remap of the snow window
      if (md->thermal_solver == 1) { soilenv.enthSnap(es); }
      if (md->snow_scheme == 1) {   // snow classes: today's air T and wind for the new-snow density
        ground.snowcls_tair = edall->d_atms.ta;
        if (md->snow_class_wind >= 0.0) {
          ground.snowcls_wind = md->snow_class_wind;
        } else if (climate.seb_wind_from_file && edall->seb_wind >= 0.0) {
          ground.snowcls_wind = edall->seb_wind;
        } else {
          ground.snowcls_wind = 0.0;
          if (!snowcls_wind_warned) {
            std::cerr << "WARNING: snow_scheme = 1 but no daily wind in the forcing: wind term of the "
                      << "new-snow density off (u = 0); set model_settings.snow_class_wind to override" << std::endl;
            snowcls_wind_warned = true;
          }
        }
      }
      const long sel_n0 = ground.snow_empty_removed;
      const double sel_m0 = ground.snow_empty_mass;
      snowenv.updateDailyM(tdrv);
      if (md->thermal_solver == 1) { soilenv.enthRemapSnow(es, tdrv); }
      // snow_empty_cleanup diagnostic (output only, needs energy_diag = 1): days with removals
      static long sel_day = -1;
      sel_day++;
      if (md->snow_empty_cleanup == 1 && md->energy_diag == 1) {
        std::ofstream sf((md->output_dir + "snow_empty_daily.csv").c_str(), std::ios::app);
        if (sel_day == 0) { sf << "day,doy,removed,mass,nsnow_after,swe_after\n"; }
        if (ground.snow_empty_removed > sel_n0) {
          sf.precision(10);
          sf << sel_day << "," << doy << "," << (ground.snow_empty_removed - sel_n0) << ","
             << (ground.snow_empty_mass - sel_m0) << "," << ground.snow.numl << "," << edall->d_snws.swesum << "\n";
        }
      }
    }
    if (md->snow_diag > 0) { // snow_diag: daily snowpack diagnostics (output only; any snow_scheme)
      static long snw_day = 0;
      std::ofstream nf((md->output_dir + "snow_daily.csv").c_str(), std::ios::app);
      if (snw_day == 0) {
        nf << "day,doy,ta,wind,nlay,depth,swe,rho_bulk,k_bulk,rho_top,rho_bot,fdh_bot,k_top,k_bot,t_top,t_bot\n";
      }
      int n = 0; double D = 0., W = 0., R = 0.;
      Layer* top = NULL; Layer* bot = NULL;
      for (Layer* l = ground.toplayer; l != NULL && l->isSnow; l = l->nextl) {
        const double k = l->getFrzThermCond();
        n++; D += l->dz; W += l->ice; if (k > 0.) { R += l->dz / k; }
        if (top == NULL) { top = l; }
        bot = l;
      }
      nf << snw_day << "," << doy << "," << edall->d_atms.ta << "," << (md->snow_scheme == 1 ? ground.snowcls_wind : edall->seb_wind)
         << "," << n << "," << D << "," << W << "," << (D > 0. ? W / D : 0.) << "," << (R > 0. ? D / R : 0.);
      if (n > 0) {
        nf << "," << top->rho << "," << bot->rho << "," << dynamic_cast<SnowLayer*>(bot)->fdh << ","
           << top->getFrzThermCond() << "," << bot->getFrzThermCond() << "," << top->tem << "," << bot->tem;
      } else {
        nf << ",,,,,,,";
      }
      nf << "\n";
      snw_day++;
    }
    //Capture daily snow water equivalent and thickness for NetCDF output
    edall->daily_swesum[id] = edall->d_snws.swesum;
    edall->daily_snowthick[id] = edall->d_snws.snowthick;

    //get the new bottom drainage layer and its depth
    ground.setDrainL();
    { // Option C (thermal_solver 1): book the enthalpy change of the soil water module
      Soil_Env::EnthSnap es;   // Stage C2: energy-conserving remap of the soil water window
      if (md->thermal_solver == 1) { soilenv.enthSnap(es); }
      soilenv.updateDailySM(weighted_veg_tran);  //soil moisture
      if (md->thermal_solver == 1) { soilenv.enthRemapWater(es); }
    }
    if (md->energy_diag == 1 && ground.fstmossl != NULL && ground.fstmossl->nextl != NULL) {
      // moss layer daily state (output only, with energy_diag 1; any moss_water_scheme)
      static long moss_day = 0;
      std::ofstream mf((md->output_dir + "moss_daily.csv").c_str(), std::ios::app);
      if (moss_day == 0) {
        mf << "day,doy,dz,tem,liq,ice,frozen,k_unf,k_frz,theq,intercept,drain,rise,evap,resid,fib_liq,fib_ice,fib_tem,frzin,frz_runoff\n";
      }
      Layer* m = ground.fstmossl; Layer* f = m->nextl;
      const Soil_Env::MossWaterDiag& d = soilenv.moss_wd;
      mf.precision(9);
      mf << moss_day << "," << doy << "," << m->dz << "," << m->tem << "," << m->liq << "," << m->ice << ","
         << m->frozen << "," << m->getUnfThermCond() << "," << m->getFrzThermCond() << "," << d.theq << ","
         << d.intercept << "," << d.drain << "," << d.rise << "," << d.evap << "," << d.resid << ","
         << f->liq << "," << f->ice << "," << f->tem << "," << d.frzin << "," << d.frz_runoff << "\n";
      moss_day++;
    }
    // Phase 3 v2: ch4_daily 1 = CH4Flux sees today's soil T, liquid/ice and water table.
    // soil_endOfDay still accumulates daily CH4 into the monthly totals used by updateMonthlySbgc.
    if (cd.ch4_on && md->ch4_daily == 1) {
      if (id == 0) { bdall->soil_beginOfMonth(); }
      soilbgc.CH4Flux(currmind, id);
      bdall->soil_endOfDay(dinmcurr, doy);
    }
    if (md->nonvasc_trans_withdraw == 1) {
      // Fix (c) (v5j): transpiration whose uptake updateDailySM did not apply
      // (frozen-top branch skips frozen layers; Richards ignores layers below
      // the drainage layer) is removed from each PFT's reported transpiration.
      double removed = 0.0;
      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.d_veg.vegcov[ip] > 0.0 && ed[ip].d_v2a.tran > 0.0) {
          double fr = 0.0, fa = 0.0;
          for (int il=0; il<MAX_SOI_LAY; il++) {
            fr += ed[ip].d_soid.r_e_ij[il];
            fa += ed[ip].d_soid.r_e_ij[il] * soilenv.uptake_applied[il];
          }
          double keep = (fr > 0.0) ? fa / fr : 0.0;
          removed += ed[ip].d_v2a.tran * (1.0 - keep);
          ed[ip].d_v2a.tran *= keep;
        }
      }
      edall->d_v2a.tran = fmax(0.0, edall->d_v2a.tran - removed);
    }
    // Supply-limited ET: the reported soil evaporation / transpiration must equal what was
    // actually removed from the soil. (a) evaporation never applied (frozen top) is dropped;
    // (b) water the minimum-liquid floor had to create is treated as unmet ET demand and taken
    // off the reported evaporation and transpiration in proportion to their size.
    {
      double tot_tran = 0.0;
      for (int ip=0; ip<NUM_PFT; ip++) { if (cd.d_veg.vegcov[ip] > 0.0) tot_tran += ed[ip].d_v2a.tran; }
      double evap_rep = edall->d_soi2a.evap;
      evap_rep -= fmin(soilenv.evap_unapplied_mm, evap_rep);
      double def = soilenv.floor_added_mm;
      if (def > 0.0 && (evap_rep + tot_tran) > 0.0) {
        double de = fmin(def * evap_rep / (evap_rep + tot_tran), evap_rep);
        double dt = fmin(def - de, tot_tran);
        evap_rep -= de;
        if (tot_tran > 0.0 && dt > 0.0) {
          double f = (tot_tran - dt) / tot_tran;
          for (int ip=0; ip<NUM_PFT; ip++) { if (cd.d_veg.vegcov[ip] > 0.0) ed[ip].d_v2a.tran *= f; }
          edall->d_v2a.tran *= f;
        }
      }
      edall->d_soi2a.evap = evap_rep;
    }
    //Copy daily water uptake values to storage array for output
    for(int il=0; il<MAX_SOI_LAY; il++){
      edall->daily_root_water_uptake[id][il] = soilenv.root_water_up[il];
      edall->daily_percolation[id][il] = soilenv.richards.percolation[il];
    }

    // save the variables to daily 'edall' (Note: not PFT specified)
    soilenv.retrieveDailyTM(ground.toplayer, ground.lstsoill);

    //Propogates some daily values (specifically Front data)
    // into edall from each ed
    getEd4allgrnd_daily();

    //sharing the 'ground' portion in 'edall' with each pft 'ed'
    assignGroundEd2pfts_daily();

    getEd4land_daily();  // integrating 'veg' and 'ground' into 'land'

    // wetland (phase 3) diagnostic, output only: model_settings.wetland.diag = 1, wetland cohorts
    if (md->wetland_diag == 1 && cd.is_wetland) {
      static long wdg_day = 0;
      std::ofstream wf((md->output_dir + "wetland_daily.csv").c_str(), std::ios::app);
      const double zt[5] = {0.1, 0.2, 0.5, 1.0, 2.0};
      if (wdg_day == 0) {
        wf << "day,year,doy,rain,snow,runon,qgw,eet,qover,qdrain,qinfl,soilw,swe,puddle,watertab,"
           << "liq30,ice30,t_top,t010,t020,t050,t100,t200,puddle_ice"
           << (md->keep_expelled_water == 1 ? ",kept_soil,kept_puddle,kept_qover,expelled_pool" : "") << "\n";
      }
      double soilw = 0.0, liq30 = 0.0, ice30 = 0.0, tz[5] = {0, 0, 0, 0, 0};
      double zprev = -1.0, tprev = 0.0; bool tz_set[5] = {false, false, false, false, false};
      for (Layer* l = ground.fstsoill; l != NULL && l->isSoil; l = l->nextl) {
        soilw += l->liq + l->ice;
        const double ztop = l->z, zbot = l->z + l->dz, zmid = l->z + 0.5 * l->dz;
        const double f30 = fmax(0.0, fmin(zbot, 0.3) - ztop) / l->dz;
        liq30 += f30 * l->liq; ice30 += f30 * l->ice;
        for (int k = 0; k < 5; k++) {
          if (!tz_set[k] && zmid >= zt[k]) {
            tz[k] = (zprev < 0.0) ? l->tem : tprev + (l->tem - tprev) * (zt[k] - zprev) / (zmid - zprev);
            tz_set[k] = true;
          }
        }
        zprev = zmid; tprev = l->tem;
      }
      wf.precision(10);
      wf << wdg_day << "," << cd.year << "," << doy << "," << edall->d_a2l.rnfl << "," << edall->d_a2l.snfl << ","
         << soilenv.runon_in_mm << "," << soilenv.richards.qgw_mm << "," << edall->d_l2a.eet << ","
         << edall->d_soi2l.qover << "," << edall->d_soi2l.qdrain << "," << edall->d_soi2l.qinfl << ","
         << soilw << "," << edall->d_snws.swesum << "," << edall->d_soi2l.magic_puddle << ","
         << edall->d_sois.watertab << "," << liq30 << "," << ice30 << "," << ground.fstsoill->tem;
      for (int k = 0; k < 5; k++) { if (tz_set[k]) { wf << "," << tz[k]; } else { wf << ","; } }
      wf << "," << soilenv.puddle_ice_mm;
      if (md->keep_expelled_water == 1) {   // appended only when the switch is on (legacy file unchanged)
        // expelled_pool: water expelled after today's soil-water step (e.g. by the next thermal
        // step or the organic-layer update), kept on the next day; a storage term for the budget
        wf << "," << soilenv.kept_soil_mm << "," << soilenv.kept_puddle_mm << "," << soilenv.kept_qover_mm
           << "," << ground.expelled_water_mm;
      }
      wf << "\n";
      wdg_day++;
    }

    if (md->energy_diag == 1) {
      // whole-column daily water budget (output only, energy_diag 1): storage after today's processes.
      // residual = d(W_layers + puddle + canopy) - (rain + snow - eet - qover - qdrain), computed offline
      static long wb_day = 0;
      std::ofstream bf((md->output_dir + "water_daily.csv").c_str(), std::ios::app);
      const int NL = 8;
      if (wb_day == 0) {
        bf << "day,year,doy,rain,snow,eet,soi_evap,veg_evap,veg_sublim,veg_tran,snw_sublim,qover,qdrain,qinfl,"
           << "W_snow,W_moss_liq,W_moss_ice,W_soil_liq,W_soil_ice,puddle,veg_rwater,veg_snow,swe,"
           << "floor_added,clamp_removed,evap_unapplied,m_intercept,m_frzin,m_frz_runoff,m_rise,m_drain,m_evap,"
           << "fib_liq,fib_minliq,fib_maxliq,fib_frozen,fib_ff,n_soil,rich_err,rich_infil,rich_evap,rich_nal,rich_nlay,rich_nfrz,rich_nsub";
        for (int k = 0; k < NL; k++) { bf << ",L" << k << "_liq,L" << k << "_ice,L" << k << "_dz"; }
        bf << "\n";
      }
      double ws = 0.0, wml = 0.0, wmi = 0.0, wsl = 0.0, wsi = 0.0; int ns = 0;
      for (Layer* l = ground.toplayer; l != NULL; l = l->nextl) {
        if (l->isRock) { continue; }
        if (l->isSnow) { ws += l->liq + l->ice; }
        else if (l->isMoss) { wml += l->liq; wmi += l->ice; }
        else if (l->isSoil) { wsl += l->liq; wsi += l->ice; ns++; }
      }
      const Soil_Env::MossWaterDiag& d = soilenv.moss_wd;
      Layer* fb = ground.fstsoill;
      auto fin = [](double v) { return (std::isfinite(v) && fabs(v) < 1.0e20) ? v : 0.0; };
      bf.precision(12);
      bf << wb_day << "," << cd.year << "," << doy << "," << edall->d_a2l.rnfl << "," << edall->d_a2l.snfl << ","
         << edall->d_l2a.eet << "," << edall->d_soi2a.evap << "," << edall->d_v2a.evap << "," << edall->d_v2a.sublim << ","
         << edall->d_v2a.tran << "," << edall->d_snw2a.sublim << "," << edall->d_soi2l.qover << "," << edall->d_soi2l.qdrain << ","
         << edall->d_soi2l.qinfl << "," << ws << "," << wml << "," << wmi << "," << wsl << "," << wsi << ","
         << edall->d_soi2l.magic_puddle << "," << fin(edall->d_vegs.rwater) << "," << fin(edall->d_vegs.snow) << ","
         << edall->d_snws.swesum << "," << soilenv.floor_added_mm << "," << soilenv.clamp_removed_mm << ","
         << soilenv.evap_unapplied_mm << "," << d.intercept << "," << d.frzin << "," << d.frz_runoff << ","
         << d.rise << "," << d.drain << "," << d.evap << ","
         << (fb ? fb->liq : 0.0) << "," << (fb ? fb->minliq : 0.0) << "," << (fb ? fb->maxliq : 0.0) << ","
         << (fb ? fb->frozen : 0) << "," << (fb ? fb->frozenfrac : 0.0) << "," << ns << "," << soilenv.richards.mass_err_mm << "," << soilenv.richards.infil_in_mm << "," << soilenv.richards.evap_in_mm << "," << soilenv.richards.diag_nal << "," << soilenv.richards.diag_nlay << "," << soilenv.richards.diag_nfrz << "," << soilenv.richards.diag_nsub;
      int k = 0;
      for (Layer* l = ground.toplayer; l != NULL && k < NL; l = l->nextl) {
        if (l->isSnow) { continue; }
        bf << "," << l->liq << "," << l->ice << "," << l->dz; k++;
      }
      for (; k < NL; k++) { bf << ",,,"; }
      bf << "\n";
      wb_day++;
    }

    //update Snow structure at daily timestep (for soil structure
    //  at yearly timestep in ::updateMonthly_DIMgrd)
    ground.retrieveSnowDimension(&cd.d_snow);
    ground.retrieveSnowDimension(&cd.d_snow);

    cd.endOfDay(dinmcurr); //this must be done first, because it's needed below

    //accumulate daily vars into monthly for 'ed' of each PFT
    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.d_veg.vegcov[ip] > 0.0) {
        ed[ip].atm_endOfDay(dinmcurr, id);
        ed[ip].veg_endOfDay(dinmcurr);
        ed[ip].grnd_endOfDay(dinmcurr, doy);

        // accumulate yearly vars at the last day of a month
        if(id==dinmcurr-1) {
          ed[ip].atm_endOfMonth();
          ed[ip].veg_endOfMonth(currmind);
          ed[ip].grnd_endOfMonth(currmind);
        }
      }
    }

    //accumulate daily vars into monthly for 'ed' of all pfts
    edall->atm_endOfDay(dinmcurr, id);
    edall->veg_endOfDay(dinmcurr); //be sure 'getEd4allpfts_daily' called above
    dwout::record_tran(*edall, id); // v5p-daily-water-fix: daily TRANSPIRATION output (output only)
    edall->grnd_endOfDay(dinmcurr, doy);
    if (md->hg.tracer == 1 && md->hg.t2 == 1 && md->hg.t2_diss == 1 && id >= 0 && id < 31) {   // T2 phase 2: Hg-only copy
      for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) { hg_dliq[id][il] = edall->d_sois.liq[il]; hg_dice[id][il] = edall->d_sois.ice[il]; }
      for (int il = std::min(cd.m_soil.numsl, MAX_SOI_LAY); il < MAX_SOI_LAY; il++) { hg_dliq[id][il] = 0.0; hg_dice[id][il] = 0.0; }
      if (md->hg.t2_mehg_frzd == 1 || md->hg.t2_mehg_satd == 1 || md->hg.t2_doc == 1 || md->hg.t2_fconn_trait == 1) {   // phase M3/M4 (and DOC step 1, FCONN mode 2): daily layer T (and water table) for the daily factors (Hg-only copy)
        hg_dwt[id] = edall->d_sois.watertab;
        for (int il = 0; il < MAX_SOI_LAY; il++) { hg_dts[id][il] = (il < std::min(cd.m_soil.numsl, MAX_SOI_LAY) && std::isfinite(edall->d_sois.ts[il])) ? edall->d_sois.ts[il] : 0.0; }
        hg_dnd = id + 1;
      }
      hg_dmelt[id] = edall->d_snw2soi.melt;   // T2 phase 3 (hg_t2_meltroute): the day's snowmelt (mm)
    }

    // accumulate yearly vars at the last day of a month for all pfts
    if(id==dinmcurr-1) {
      edall->atm_endOfMonth();
      edall->veg_endOfMonth(currmind);
      edall->grnd_endOfMonth(currmind);
    }

  }} // end of day loop (and named scope)
}

///////////////////////////////////////////////////////////////////////////////////////////
// Biogeochemical Module Calling at monthly timestep
///////////////////////////////////////////////////////////////////////////////////////////
void Cohort::updateMonthly_Bgc(const int & currmind, const int & dinmcurr) {
  BOOST_LOG_NAMED_SCOPE("bgc");
  // VEGLEAK diagnostic (stderr only; env NSBAL_DIAG and n_uptake_shared_cap == 3): monthly veg/soil N budget
  static const bool nsb = (getenv("NSBAL_DIAG") != NULL);
  const bool nsb_on = nsb && Vegetation_Bgc::n_uptake_shared_cap == 3;
  auto nsb_veg = [&]() { double v = 0.0; for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {
      v += bd[ip].m_vegs.labn + bd[ip].m_vegs.deadn; for (int i = 0; i < NUM_PFT_PART; i++) { v += bd[ip].m_vegs.strn[i]; } } } return v; };
  auto nsb_soi = [&]() { double v = bdall->m_sois.wdebrisn; for (int il = 0; il < cd.m_soil.numsl && il < MAX_SOI_LAY; il++) {
      v += bdall->m_sois.orgn[il] + bdall->m_sois.avln[il]; } return v; };
  auto nsb_up = [&]() { double v = 0.0; for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {
      v += bd[ip].m_soi2v.snuptakeall + bd[ip].m_soi2v.lnuptake; } } return v; };
  double nsb_v0 = 0.0, nsb_s0 = 0.0, nsb_v1 = 0.0, nsb_up1 = 0.0; int nsb_gu = 0;
  if (nsb_on) { nsb_v0 = nsb_veg(); nsb_s0 = nsb_soi(); }
  // VEGLEAK2 diag: per-layer detail for yr-index range NSBAL_DETAIL="a-b"
  static int nsb_da = -1, nsb_db = -2;
  static const bool nsb_dparsed = [&]() { const char *e = getenv("NSBAL_DETAIL"); if (e) { sscanf(e, "%d-%d", &nsb_da, &nsb_db); } return true; }();
  (void)nsb_dparsed;
  const bool nsb_det = nsb_on && vegbgc[0].ndebt_year >= nsb_da && vegbgc[0].ndebt_year <= nsb_db;
  double nsb_lo0[MAX_SOI_LAY] = {0.0}, nsb_la0[MAX_SOI_LAY] = {0.0}, nsb_ldz0[MAX_SOI_LAY] = {0.0}; int nsb_lt0[MAX_SOI_LAY] = {0}; const int nsb_nsl0 = cd.m_soil.numsl;
  if (nsb_det) { for (int il = 0; il < std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY); il++) {
      nsb_lo0[il] = bdall->m_sois.orgn[il]; nsb_la0[il] = bdall->m_sois.avln[il]; nsb_ldz0[il] = cd.m_soil.dz[il]; nsb_lt0[il] = cd.m_soil.type[il]; } }
  soilbgc.nsb_on = nsb_on ? 1 : 0; Integrator::nsb_diag = nsb_on ? 1 : 0; double nsb_sy2c = 0.0;
  //
  if(currmind==0) {
    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip]>0.) {
        bd[ip].veg_beginOfYear();
        bd[ip].soil_beginOfYear();
        bd[ip].land_beginOfYear();
      }
    }

    bdall->veg_beginOfYear();
    bdall->soil_beginOfYear();
    bdall->land_beginOfYear();
  }

  // v5q BNF (bnf_scheme > 0 only): this month's BNF from the previous year. Refs: see Bnf.h.
  if (soilbgc.bnfp.scheme > 0) {
    soilbgc.bnfBeginMonth(currmind, md->get_nfeed());
    if (soilbgc.bnfp.to_plant == 1) {   // Phase 2: share the plant part among the PFTs
      bool act[NUM_PFT]; double sh[NUM_PFT];
      for (int ip = 0; ip < NUM_PFT; ip++) { act[ip] = cd.m_veg.vegcov[ip] > 0.; }
      int na = bnf::pft_shares(soilbgc.bnfmem.prev_pft_npp, act, NUM_PFT, sh);
      if (na == 0) {   // no vegetation: everything to the soil
        soilbgc.bnf_soil_month += soilbgc.bnf_veg_month;
        soilbgc.bnf_veg_month = 0.0;
      }
      for (int ip = 0; ip < NUM_PFT; ip++) {
        vegbgc[ip].bnf_labn_in = (na > 0 && act[ip]) ? soilbgc.bnf_veg_month * sh[ip] : 0.0;
      }
    }
  }
  // Phase 3 v2: when ch4_daily is on, soil_beginOfMonth already ran on day 0 of the
  // env loop (before the first CH4Flux) so that soil_endOfDay can fill this month's totals.
  if (md->ch4_daily == 0) {
    bdall->soil_beginOfMonth();
  }

  if (md->thermokarst == 1 && md->tk_regrow.on && tk_rg_have && ground.tk_months_since_init >= 0) { updateMonthly_RTSRegrowVeg(); }
  // NEXTRACT (c) n_uptake_shared_cap 1: share one 0.95 x month-start AVLN budget per layer among all PFTs before
  // any PFT is integrated (the soil state does not change during the PFT loop). See NUptakeShare.h.
  if (Vegetation_Bgc::n_uptake_shared_cap == 1) {
    for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].sc_active = false; }
    if (md->get_nfeed()) {
      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
      double scd[NUM_PFT], scw[NUM_PFT * MAX_SOI_LAY], sca[NUM_PFT * MAX_SOI_LAY], scb[MAX_SOI_LAY];
      bool part[NUM_PFT];
      for (int il = 0; il < nl; il++) { scb[il] = 0.95 * std::max(0.0, (double)bdall->m_sois.avln[il]); }
      double dsum = 0.0;
      for (int ip = 0; ip < NUM_PFT; ip++) {
        part[ip] = false; scd[ip] = 0.0;
        for (int il = 0; il < nl; il++) { scw[ip * nl + il] = 0.0; }
        if (cd.m_veg.vegcov[ip] > 0.) {
          double wl[MAX_SOI_LAY];
          const double dd = vegbgc[ip].sharedCapDemand(wl);
          if (dd >= 0.0) {
            part[ip] = true; scd[ip] = dd; dsum += dd;
            for (int il = 0; il < nl; il++) { scw[ip * nl + il] = wl[il]; }
          }
        }
      }
      const double asum = nushare::allocate(NUM_PFT, nl, scd, scw, scb, sca);
      for (int ip = 0; ip < NUM_PFT; ip++) {
        if (!part[ip]) { continue; }
        double cap = 0.0;
        for (int il = 0; il < nl; il++) { cap += sca[ip * nl + il]; }
        vegbgc[ip].sc_active = true;
        vegbgc[ip].sc_cap = cap;
        for (int il = 0; il < MAX_SOI_LAY; il++) {
          vegbgc[ip].sc_frac[il] = (il < nl && cap > 0.0) ? sca[ip * nl + il] / cap : 0.0;
        }
      }
      ++Vegetation_Bgc::sc_months;
      if (asum < dsum * (1.0 - 1.0e-12)) { ++Vegetation_Bgc::sc_bound_months; }
      Vegetation_Bgc::sc_demand_total += dsum;
      Vegetation_Bgc::sc_alloc_total += asum;
    }
  }

  // NORG (n_org_uptake 1, see NOrgUptake.h): month-start LON, per-layer bound phi_max x LON and each PFT's share
  // (the soil state does not change during the PFT loop).
  const bool norg_on = (Vegetation_Bgc::n_org_uptake == 1 && norgp.have && md->get_nfeed());
  double norg_b[MAX_SOI_LAY] = {0.0}, norg_s[NUM_PFT * MAX_SOI_LAY] = {0.0};
  if (Vegetation_Bgc::n_org_uptake == 1) {
    for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].norg_active = false; vegbgc[ip].inup_min = 0.0; vegbgc[ip].inup_org = 0.0; vegbgc[ip].norg_dem = 0.0; }
  }
  if (norg_on) {
    const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
    bool act[NUM_PFT]; double fr[NUM_PFT * MAX_SOI_LAY], tsl[MAX_SOI_LAY];
    for (int il = 0; il < nl; il++) {
      norg_b[il] = norgp.phi * norg::lonLayer(bdall->m_sois.orgn[il], bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il]);
      tsl[il] = edall->m_sois.ts[il];
    }
    for (int ip = 0; ip < NUM_PFT; ip++) {
      act[ip] = (cd.m_veg.vegcov[ip] > 0.) && (cd.m_veg.nonvascular[ip] == 0);
      for (int il = 0; il < nl; il++) { fr[ip * nl + il] = cd.m_soil.frootfrac[il][ip]; }
    }
    norg::layerShares(NUM_PFT, nl, norgp.a, act, fr, tsl, norg_s);
    for (int ip = 0; ip < NUM_PFT; ip++) {
      if (!act[ip] || !(norgp.a[ip] > 0.0)) { continue; }
      double frac[MAX_SOI_LAY] = {0.0};
      const double cap = norg::pftCap(nl, ip, norg_s, norg_b, frac);
      vegbgc[ip].norg_active = true; vegbgc[ip].norg_cap = cap;
      vegbgc[ip].norg_a = norgp.a[ip]; vegbgc[ip].norg_knm = norgp.kn_mult; vegbgc[ip].norg_q10 = norgp.q10;
      for (int il = 0; il < MAX_SOI_LAY; il++) { vegbgc[ip].norg_frac[il] = (il < nl) ? frac[il] : 0.0; }
    }
  }

  // vegetation BGC module calling
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      vegbgc[ip].prepareIntegration(md->get_nfeed());
      vegintegrator[ip].updateMonthlyVbgc();
      if (vegbgc[ip].bnf_labn_in != 0.0) {   // v5q Phase 2: BNF actually delivered (veg give-up: up to bh_t0)
        soilbgc.bnf_veg_delivered += vegbgc[ip].bnf_labn_in * vegintegrator[ip].monthFractionDone();
      }
      vegbgc[ip].afterIntegration();
      if (nsb_on && vegintegrator[ip].monthFractionDone() < 1.0) { nsb_gu |= (1 << ip); }   // VEGLEAK diag
      if (Vegetation_Bgc::n_uptake_shared_cap < 2) {  // legacy / v1 order; v2 (and NSTARVE mode 3) accumulate after the scaling below
      bd[ip].veg_endOfMonth(currmind); // yearly data accumulation

      if(currmind==11) {
        vegbgc[ip].adapt_c2n_ratio_with_co2(ed->y_l2a.eet, ed->y_l2a.pet, 0.0, ed->y_atms.co2);
        //const double & yreet, const double & yrpet, const double & initco2, const double & currentco2
        bd[ip].veg_endOfYear();
      }
      }
    }
  }
  if (nsb_on) { nsb_v1 = nsb_veg(); nsb_up1 = nsb_up(); }   // VEGLEAK diag
  if (Vegetation_Bgc::n_uptake_shared_cap >= 2) {   // 2 = v2, 3 = v2 + NSTARVE
    // NEXTRACT2 (v2): per-layer budget 0.95 x month-start AVLN applied to the ACTUAL extraction of all PFTs
    // (nushare::scaleLayers); each PFT's uptake and vegetation N are reduced by what was removed from its
    // extraction (Vegetation_Bgc::applyUptakeCut). Then the monthly / yearly accumulation as in the legacy loop.
    if (md->get_nfeed()) {
      if (Vegetation_Bgc::n_uptake_shared_cap == 3) {   // NSTARVE: repay N debts before the month's cut
        for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) { vegbgc[ip].repayDebt(); } }
      }
      const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
      double ex2[NUM_PFT * MAX_SOI_LAY], b2[MAX_SOI_LAY], cut2[NUM_PFT];
      double e0 = 0.0, e1 = 0.0;
      for (int il = 0; il < nl; il++) { b2[il] = 0.95 * std::max(0.0, (double)bdall->m_sois.avln[il]); }
      for (int ip = 0; ip < NUM_PFT; ip++) {
        cut2[ip] = 0.0;
        for (int il = 0; il < nl; il++) {
          ex2[ip * nl + il] = (cd.m_veg.vegcov[ip] > 0.) ? bd[ip].m_soi2v.nextract[il] : 0.0;
          if (ex2[ip * nl + il] > 0.0) { e0 += ex2[ip * nl + il]; }
        }
      }
      const int ns = nushare::scaleLayers(NUM_PFT, nl, ex2, b2, cut2);
      if (norg_on) {   // NORG (NORG_design.md section 5): organic per-layer bound, back-fill of the mineral cut, organic debt repayment
        double exo[NUM_PFT * MAX_SOI_LAY], co[NUM_PFT], rem[MAX_SOI_LAY];
        for (int ip = 0; ip < NUM_PFT; ip++) {
          co[ip] = 0.0;
          if (cut2[ip] > 0.0 && cd.m_veg.vegcov[ip] > 0.) { for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract[il] = ex2[ip * nl + il]; } }
          for (int il = 0; il < nl; il++) { exo[ip * nl + il] = (cd.m_veg.vegcov[ip] > 0.) ? bd[ip].m_soi2v.nextract_org[il] : 0.0; }
        }
        nushare::scaleLayers(NUM_PFT, nl, exo, norg_b, co);
        for (int il = 0; il < nl; il++) {
          rem[il] = norg_b[il];
          for (int ip = 0; ip < NUM_PFT; ip++) { if (exo[ip * nl + il] > 0.0) { rem[il] -= exo[ip * nl + il]; } }
          if (rem[il] < 0.0) { rem[il] = 0.0; }
        }
        for (int ip = 0; ip < NUM_PFT; ip++) {
          if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
          Vegetation_Bgc &vb = vegbgc[ip];
          if (co[ip] > 0.0) { cut2[ip] += co[ip]; bd[ip].m_soi2v.norguptake -= co[ip]; Vegetation_Bgc::norg_cut_tot += co[ip]; }
          if (vb.norg_active) {
            double exl[MAX_SOI_LAY] = {0.0};
            if (cut2[ip] > 0.0) {   // back-fill: the plant keeps that N, now taken from soil ORGN instead of AVLN
              const double want = std::min(cut2[ip], std::max(0.0, vb.norg_dem - bd[ip].m_soi2v.norguptake));
              const double t = norg::draw(nl, ip, norg_s, rem, want, exl);
              cut2[ip] -= t; bd[ip].m_soi2v.norguptake += t; vb.norg_bf_yr += t; Vegetation_Bgc::norg_bf_tot += t;
            }
            if (norgp.repay == 1 && vb.ndebt > 0.0) {   // organic repayment of the NSTARVE debt (real soil N)
              const double t = norg::draw(nl, ip, norg_s, rem, vb.ndebt, exl);
              vb.ndebt -= t; vb.ndebt_repay_yr += t; bd[ip].m_soi2v.norguptake += t; vb.norg_repay_yr += t; Vegetation_Bgc::norg_repay_tot += t;
            }
            for (int il = 0; il < nl; il++) { exo[ip * nl + il] += exl[il]; }
          }
          for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract_org[il] = exo[ip * nl + il]; }
        }
      }
      for (int ip = 0; ip < NUM_PFT; ip++) {
        if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
        if (cut2[ip] > 0.0) {
          for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract[il] = ex2[ip * nl + il]; }
          vegbgc[ip].applyUptakeCut(cut2[ip]);
        }
        for (int il = 0; il < nl; il++) { if (ex2[ip * nl + il] > 0.0) { e1 += ex2[ip * nl + il]; } }
      }
      ++Vegetation_Bgc::sc_months;
      if (ns > 0) { ++Vegetation_Bgc::sc_bound_months; }
      Vegetation_Bgc::sc_demand_total += e0;   // v2: actual extraction before scaling
      Vegetation_Bgc::sc_alloc_total += e1;    // v2: after scaling
    }
    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip]>0.) {
        bd[ip].veg_endOfMonth(currmind); // yearly data accumulation
        if(currmind==11) {
          vegbgc[ip].adapt_c2n_ratio_with_co2(ed->y_l2a.eet, ed->y_l2a.pet, 0.0, ed->y_atms.co2);
          bd[ip].veg_endOfYear();
          if (Vegetation_Bgc::n_uptake_shared_cap == 3) { vegbgc[ip].debtYearEnd(ip); }   // NSTARVE
          if (Vegetation_Bgc::n_cut_cn_neutral == 1 || Vegetation_Bgc::cnn_diag) { vegbgc[ip].cnnYearEnd(ip); }   // section 52
          if (Vegetation_Bgc::n_org_uptake == 1 && norgp.have) {   // NORG yearly line (stderr)
            fprintf(stderr, "NORG y=%ld ip=%d norg=%.6g bf=%.6g repay=%.6g uptake=%.6g ndebt=%.6g\n", vegbgc[ip].ndebt_year, ip,
                    bd[ip].y_soi2v.norguptake, vegbgc[ip].norg_bf_yr, vegbgc[ip].norg_repay_yr,
                    bd[ip].y_soi2v.snuptakeall + bd[ip].y_soi2v.lnuptake, vegbgc[ip].ndebt);
            vegbgc[ip].norg_cum += bd[ip].y_soi2v.norguptake; vegbgc[ip].norg_bf_yr = 0.0; vegbgc[ip].norg_repay_yr = 0.0;
          }
        }
      }
    }
  }

  getBd4allveg_monthly(); // integrating the monthly pfts' 'bd' to allveg 'bdall'
  bdall->veg_endOfMonth(currmind); // yearly data accumulation

  if(currmind==11) {
    bdall->veg_endOfYear();
  }

  BOOST_LOG_SEV(glg, debug) << "RIGHT BEFORE soil integration (midx=" << currmind << "): " << ground.layer_report_string("depth CN desc");

  // soil BGC module calling
  soilbgc.prepareIntegration(md->get_nfeed(), md->get_avlnflg(),
                             md->get_baseline());
  soilbgc.clear_del_structs();

  // daily soil bgc processes
  // Running ch4 calculations prior to updateMonthlySbgc
  // So accrued daily ch4 production and oxidation
  // alter SOM pools and CO2 emission
  // wetland (phase 3): only for CH4 cohorts (cd.ch4_on); otherwise the daily CH4 accumulators
  // stay 0 and the soil C update is the pre-merge one.
  if (cd.ch4_on && md->ch4_daily == 0) {
    for (int id = 0; id < dinmcurr; id++){
      int doy = temutil::day_of_year(currmind, id);
      soilbgc.CH4Flux(currmind, id);
      bdall->soil_endOfDay(dinmcurr, doy);
    }
  }

  if (md->thermokarst == 1) {  // RTS floor / regrow (port of rts-regrow; nothing before an initiation)
    const int m = ground.tk_months_since_init;
    tk_cur_month = currmind;
    if (md->tk_floor.any()) { updateMonthly_RTSFloorPrep(); }
    if (md->tk_regrow.on && m >= 0) {
      // RTS regrow (RTSRegrow.h (5),(6)): floor N supply into soil available N via the
      // atmospheric-input hook, ADDED to any BNF soil input (rts-regrow overwrote avlninput,
      // which is 0 there). Before an initiation nothing changes (legacy layer 0).
      soilbgc.tk_navln_exempt = md->tk_regrow.navln_exempt;
      soilbgc.tk_ninput_layer = -1;  // first rooted layer (Soil_Bgc updates AVLN only in rooted layers)
      for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
        if (bdall->m_v2soi.rtlfalfrac[il] > 0. || bdall->m_soi2v.nextract[il] > 0.) { soilbgc.tk_ninput_layer = il; break; }
      }
      // m_a2soi.avlninput is assigned every month only by the BNF scheme (Soil_Bgc::prepareIntegration,
      // bnf_scheme > 0); otherwise it keeps its previous value, so the RTS supply added below would
      // accumulate month after month (port bug found in the retune, Nov 17). Reset it to the base
      // input (0 without BNF) before adding this month's supply, as rts-regrow's overwrite did.
      if (soilbgc.bnfp.scheme <= 0) { bdall->m_a2soi.avlninput = 0.0; }
      double supply = 0.0;
      if (tk_rg_have) {  // v2 taper: trailing-12-month GPP vs dynamic pre-slump reference (RTSRegrow.h (4))
        tk_rg_gpp12[tk_rg_gpp12_i] = std::max(0.0, bdall->m_a2v.gppall);
        tk_rg_ingpp12[tk_rg_gpp12_i] = std::max(0.0, bdall->m_a2v.ingppall);
        tk_rg_gpp12_i = (tk_rg_gpp12_i + 1) % 12; tk_rg_gpp12_n = std::min(12, tk_rg_gpp12_n + 1);
        double gann = 0.0, iann = 0.0;
        for (int k = 0; k < tk_rg_gpp12_n; k++) { gann += tk_rg_gpp12[k]; iann += tk_rg_ingpp12[k]; }
        if (tk_rg_gpp12_n > 0 && tk_rg_gpp12_n < 12) { const double f = 12.0 / tk_rg_gpp12_n; gann *= f; iann *= f; }
        const double gref = (tk_rg_ingpp > 0.0) ? tk_rg_gpp * iann / tk_rg_ingpp : tk_rg_gpp;
        tk_rg_taper = RTSRegrow::taperFactor(md->tk_regrow, gref > 0.0 ? gann / gref : 0.0);
        supply = RTSRegrow::avlnSupplyMonth(md->tk_regrow, RTSRegrow::tYears(md->tk_regrow, m), tk_rg_taper);
      }
      if (soilbgc.tk_ninput_layer < 0) {  // nothing rooted: carry the supply to the next rooted month
        soilbgc.tk_ninput_layer = 0; tk_rg_ncarry += supply;
      } else { bdall->m_a2soi.avlninput += supply + tk_rg_ncarry; tk_rg_ncarry = 0.0; }
    } else {
      soilbgc.tk_navln_exempt = false;
      soilbgc.tk_ninput_layer = 0;
    }
    solintegrator.tk_tolerate_neg_avln = (m >= 0);
  }
  static const bool cbal_diag = (md->thermokarst == 1) && getenv("NBAL_DIAG") != NULL;  // RTS diagnostic
  auto soilc_tot = [this]() {
    double c = bdall->m_sois.wdebrisc;
    for (int il = 0; il < MAX_SOI_LAY; il++) {
      c += bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
    }
    return c;
  };
  const double cb_c0 = cbal_diag ? soilc_tot() : 0.0;
  if (nsb_on) { soilbgc.nsbReset(); }   // VEGLEAK2 diag
  solintegrator.updateMonthlySbgc(MAX_SOI_LAY);
  if (nsb_on) { nsb_sy2c = nsb_soi(); }   // VEGLEAK2 diag: soil N after y2cstate clamps, before afterIntegration
  soilbgc.afterIntegration();
  if (frzrh::nrel >= 1 && currmind == 11) { if (frzrh::nrel == 2) { fprintf(stderr, "FRZI %ld %.12g %.12g %.12g\n", frzrh::yrs, frz2::imm_from_hold, frz2::imm_from_avln, frz2::imm_short); frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0; } fprintf(stderr, "FRZN %ld %.12g %.12g %.12g\n", frzrh::yrs++, frzrh::holdTotal(), frzrh::yin, frzrh::yout); frzrh::yin = 0.0; frzrh::yout = 0.0; }   // S98 FRZRH (ii): year-end held N, in, out
  if (sinkbud::mode == 2 && md->get_nfeed() && sbdiag::last_blackhole) { sinkbud2::skipped_bh++; }   // SINKBUD2: no cut after an integrator fallback month (state does not hold the refund)
  if (sinkbud::mode == 2 && md->get_nfeed() && !sbdiag::last_blackhole) {   // SINKBUD2 (section 97, option a): unpaid root extraction of the month -> existing vegetation uptake cut
    const int nl2 = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
    double cutp[NUM_PFT] = {0.0};
    for (int il = 0; il < nl2; il++) {
      const double u = sbdiag::last[0][il];
      if (!(u > 0.0)) { continue; }
      double es = 0.0;
      for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0. && bd[ip].m_soi2v.nextract[il] > 0.0) { es += bd[ip].m_soi2v.nextract[il]; } }
      if (!(es > 0.0)) { continue; }
      for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0. && bd[ip].m_soi2v.nextract[il] > 0.0) { cutp[ip] += u * bd[ip].m_soi2v.nextract[il] / es; } }
    }
    for (int ip = 0; ip < NUM_PFT; ip++) { if (cutp[ip] > 0.0 && cd.m_veg.vegcov[ip] > 0.) { vegbgc[ip].applyUptakeCut(cutp[ip]); sinkbud2::cut_total += cutp[ip]; } }
  }
  if (nsb_on) {   // VEGLEAK diag line
    double up2 = 0.0, litn = 0.0, nex = 0.0, nexo = 0.0, norg = 0.0, vdebt = 0.0;
    for (int ip = 0; ip < NUM_PFT; ip++) { if (cd.m_veg.vegcov[ip] > 0.) {
      up2 += bd[ip].m_soi2v.snuptakeall + bd[ip].m_soi2v.lnuptake; litn += bd[ip].m_v2soi.ltrfalnall + bd[ip].m_v2soi.mossdeathn;
      norg += bd[ip].m_soi2v.norguptake; vdebt += vegbgc[ip].ndebt;
      for (int il = 0; il < cd.m_soil.numsl && il < MAX_SOI_LAY; il++) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; } } }
    fprintf(stderr, "NSB %d %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n",
            (int)vegbgc[0].ndebt_year, currmind, nsb_gu, solintegrator.safetynet_fired ? 1 : 0, nsb_v0, nsb_v1, nsb_veg(), nsb_s0, nsb_soi(),
            nsb_up1, up2, litn, nex, nexo, norg, soilbgc.bnf_veg_delivered, bdall->m_a2soi.avlninput, bdall->m_a2soi.orgninput,
            bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, solintegrator.n_debt, vdebt);
    const Soil_Bgc &sb = soilbgc; const Integrator &si = solintegrator; double ltr = 0.0, rtx = 0.0, rtxo = 0.0;
    for (int il = 0; il < std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY); il++) { rtx += bdall->m_soi2v.nextract[il]; rtxo += bdall->m_soi2v.nextract_org[il]; }
    ltr = bdall->m_v2soi.ltrfalnall + bdall->m_v2soi.mossdeathn;
    // NSBS yr m numsl0 numsl1 S0 Yc2y Y0 Y1 Sy2c S1 ltr ain oin alost olost rtx rtxo ev imb0 imbmean imbmax tr0 trmean s2d0 s2ddel0 d2m0 d2mdel0 dlleft0 mlleft0 xtopdl0 deepthick ltrsum0 wdin0 dwd0
    fprintf(stderr, "NSBS %d %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %ld %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n",
            (int)vegbgc[0].ndebt_year, currmind, nsb_nsl0, cd.m_soil.numsl, nsb_s0, si.nsb_yc2y, si.nsb_y0, si.nsb_y1, nsb_sy2c, nsb_soi(),
            ltr, bdall->m_a2soi.avlninput, bdall->m_a2soi.orgninput, bdall->m_soi2l.avlnlost, bdall->m_soi2l.orgnlost, rtx, rtxo,
            sb.nsb_ev, sb.nsb_imb0, sb.nsb_ev ? sb.nsb_imbsum / sb.nsb_ev : 0.0, sb.nsb_imbmax, sb.nsb_tr0, sb.nsb_ev ? sb.nsb_trsum / sb.nsb_ev : 0.0,
            sb.nsb_s2d0, sb.nsb_s2ddel0, sb.nsb_d2m0, sb.nsb_d2mdel0, sb.nsb_dlleft0, sb.nsb_mlleft0, sb.nsb_xtopdl0, cd.m_soil.deepthick,
            sb.nsb_ltr0, sb.nsb_wdin0, sb.nsb_dwd0);
    if (nsb_det) {   // NSBL yr m il type0 type dz0 dz z orgn0 avln0 orgn1 avln1 ltrfln rtlfalfrac tr_l0 dorgn0 davln0 rtnextract rtnextract_org rawc soma sompr somcr
      for (int il = 0; il < std::min(std::max(nsb_nsl0, cd.m_soil.numsl), (int)MAX_SOI_LAY); il++) {
        fprintf(stderr, "NSBL %d %d %d %d %d %.6g %.6g %.6g %.9g %.9g %.9g %.9g %.9g %.6g %.9g %.9g %.9g %.9g %.9g %.6g %.6g %.6g %.6g\n",
                (int)vegbgc[0].ndebt_year, currmind, il, nsb_lt0[il], cd.m_soil.type[il], nsb_ldz0[il], cd.m_soil.dz[il], cd.m_soil.z[il],
                nsb_lo0[il], nsb_la0[il], bdall->m_sois.orgn[il], bdall->m_sois.avln[il], sb.nsbLtrfln(il), bdall->m_v2soi.rtlfalfrac[il],
                sb.nsb_trl0[il], sb.nsb_dorgn0[il], sb.nsb_davln0[il], sb.nsbRtx(il), sb.norgExtract(il),
                bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il]);
      }
    }
  }
  if (cbal_diag) {   // soil C step: CB yr m C0 C1 litter_in(soil view) veg_litter(veg view) RH safetynet t0 C_net
    const double lit = soilbgc.diag_litterc_in(); double rh = bdall->m_soi2a.rhwdeb;
    for (int il = 0; il < std::min(cd.m_soil.numsl, MAX_SOI_LAY); il++) {
      rh += bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il] + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
    }
    const double vlit = bdall->m_v2soi.ltrfalcall + bdall->m_v2soi.mossdeathc + bdall->m_v2soi.d2wdebrisc;
    fprintf(stderr, "CB %d %d %.6f %.6f %.6f %.6f %.6f %d %.4f %.6f\n", 0, currmind, cb_c0, soilc_tot(), lit, vlit, rh,
            solintegrator.safetynet_fired ? 1 : 0, solintegrator.safetynet_t0, solintegrator.safetynet_c);
  }
  if (soilbgc.bnfp.scheme > 0) {   // v5q BNF: remember this month's NPP and ET (transpiration + canopy evaporation)
    for (int ip = 0; ip < NUM_PFT; ip++) {   // Phase 2: per-PFT annual NPP for the plant shares
      if (cd.m_veg.vegcov[ip] > 0.) { soilbgc.bnfRecordPft(ip, bd[ip].m_a2v.nppall); }
    }
    soilbgc.bnfRecordMonth(currmind, bdall->m_a2v.nppall, edall->m_v2a.tran + edall->m_v2a.evap);
  }
  bdall->soil_endOfMonth(currmind);   // yearly data accumulation
  if (md->thermokarst == 1 && md->tk_floor.rmin_on && ground.tk_months_since_init < 0 && currmind >= 0 && currmind < 12) {
    // RTS: pre-slump RH climatology for the floor minimum respiration (diagnostic only before initiation)
    const int ny = std::max(1, std::min(10, md->tk_floor.rmin_years));
    tk_rh_hist[tk_rh_next[currmind] % ny][currmind] = bdall->m_soi2a.rhsom;
    tk_rh_next[currmind] = (tk_rh_next[currmind] + 1) % ny;
    tk_rh_nyr[currmind] = std::min(ny, tk_rh_nyr[currmind] + 1);
  }
  bdall->land_endOfMonth();

  //sharing the 'ground' portion in 'bdall' with each pft 'bd'
  assignSoilBd2pfts_monthly();
  BOOST_LOG_SEV(glg, debug) << "RIGHT AFTER soil integration (midx=" << currmind << "): " << ground.layer_report_string("depth CN desc hydro");

};

void Cohort::updateMonthly_Dsb(const int & yrind, const int & currmind, std::string stage) {
  BOOST_LOG_NAMED_SCOPE("dsb");

  updateMonthly_Fir(yrind, currmind, stage);

  //updateMonthly_Flood(...)
}

/** Fire Disturbance module. */
void Cohort::updateMonthly_Fir(const int & year, const int & midx, std::string stage) {
  BOOST_LOG_NAMED_SCOPE("fire")

  // FIX ?? not sure this may no longer be necessary??
  // FIX? should this get moved into the "if fire" block?, or do we always zero out the FirData values?
  if(cd.mthsdist >= fire.getFRI()*12){
    fd->fire_a2soi.orgn = 0.0;
  }
  if (midx == 0) {
    fd->beginOfYear();
  }

  // see if it is an appropriate time to burn
  if ( fire.should_ignite(year, midx, stage) ) {

    BOOST_LOG_SEV(glg, debug) << "Right before fire.burn(..)  " << ground.layer_report_string();

    // Fire!
    //  - Update C/N pools for each pft through 'bd', but not soil structure.
    //  - Soil root fraction also updated through 'cd'.
    fire.burn(year, midx);//FW_MOD
    
    BOOST_LOG_SEV(glg, debug) << "Right after fire.burn(..)  " << ground.layer_report_string();

    //If the fire didn't ignite skip the post-burn state adjustments:
    if (fire.FireBurned())
    {
      BOOST_LOG_SEV(glg, debug) << "Collect burned veg C/N from individual pfts into bdall...";
      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.m_veg.vegcov[ip]>0.) {
          for (int i=0; i<NUM_PFT_PART; i++) {
            bdall->m_vegs.c[i]    += bd[ip].m_vegs.c[i];
            bdall->m_vegs.strn[i] += bd[ip].m_vegs.strn[i];
          }
          bdall->m_vegs.labn    += bd[ip].m_vegs.labn;
          bdall->m_vegs.call    += bd[ip].m_vegs.call;
          bdall->m_vegs.strnall += bd[ip].m_vegs.strnall;
          bdall->m_vegs.nall    += bd[ip].m_vegs.nall;
          bdall->m_vegs.deadc   += bd[ip].m_vegs.deadc;
          bdall->m_vegs.deadn   += bd[ip].m_vegs.deadn;
        }
      }

      BOOST_LOG_SEV(glg, debug) << "Post-burn, assign the updated C/N pools to double linked layer matrix in ground...";
      soilbgc.assignCarbonBd2LayerMonthly();
      if (md->layer_n_remap_fix == 1) { soilbgc.assignNitrogenBd2LayerMonthly(); } // v5q-layern-fix

      BOOST_LOG_SEV(glg, debug) << "Post-burn, adjust soil structure...";
      ground.adjustSoilAfterburn(); // must call after soilbgc.assignCarbonBd2LayerMonthly()

      BOOST_LOG_SEV(glg, debug) << "Post-burn, save the data back to 'bdall'...";
      soilbgc.assignCarbonLayer2BdMonthly();
      if (md->layer_n_remap_fix == 1) { soilbgc.assignNitrogenLayer2BdMonthly(); } // v5q-layern-fix

      BOOST_LOG_SEV(glg, debug) << "Post-burn, update all other pft's 'bd'...";
      assignSoilBd2pfts_monthly();

      BOOST_LOG_SEV(glg, debug) << "Post-burn, update cd, ground, fine root fraction...";
      cd.yrsdist = 0;
      cd.mthsdist = 0;
      if (md->moss.mode != 0) { updateMossThickness(true); } // moss_dyn: thin moss after the burn
      ground.retrieveSnowDimension(&cd.d_snow);
      ground.retrieveSoilDimension(&cd.m_soil);
      cd.d_soil = cd.m_soil;
      cd.y_soil = cd.m_soil;
      getSoilFineRootFrac_Monthly();
    }

  } else {
    BOOST_LOG_SEV(glg, debug) << "Not time for a fire. Nothing to do.";
  }

  //Transfer monthly fire data, regardless of burn
  year_fd[midx] = *fd;
  fd->clear();
}

/** Dynamic Vegetation Module function. */
void Cohort::updateMonthly_DIMveg(const int & currmind, const bool & dynamic_lai_module) {
  BOOST_LOG_NAMED_SCOPE("DIMveg");
  BOOST_LOG_SEV(glg, debug) << "A sample log message in DVM ...";

  // Switch for using dynamic LAI (calculated on the fly as a function of vegc)
  // or static LAI which is read in thru the CohortLookup::static_lai parameter.
  // The CohortLookup::static_lai parameter is generally fed from the 
  // cmt_dimvegetation.txt parameter file, with the 12 static_lai values (monthly).
  if (dynamic_lai_module) {
    // If the module in enabled, then use the value from the ModelData instance
    // the ModelData instance is set from the config file. So it would be
    // possible to have the module enabled, but the user has set the config
    // file to use static LAI. Seems funky.
    veg.update_LAI_from_vegc = md->dynamic_LAI;
  } else {
    veg.update_LAI_from_vegc = false;
  }

  // vegetation standing age
  // tentatively set to a common age from 'ysf' - year since fire -
  //   should have more varability based on PFT types
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      cd.m_veg.vegage[ip] = cd.yrsdist;

      if (cd.m_veg.vegage[ip]<=0) {
        cd.m_vegd.foliagemx[ip] = 0.;
      }
    }
  }

  // update monthly phenological variables (factors used for GPP), and LAI
  veg.phenology(currmind);
  veg.updateLai(currmind); // this must be done after phenology
  //LAI updated above for each PFT, but FPC
  //   (foliage percent cover) may need adjustment
  veg.updateFpc();
  veg.updateVegcov();
  veg.updateFrootfrac();
};

/** Dynamic Soil Layer Module Function. */
void Cohort::updateMonthly_DIMgrd(const int & currmind, const bool & dslmodule) {
  BOOST_LOG_NAMED_SCOPE("DIMgrd");

  BOOST_LOG_SEV(glg, debug) << "Beginning of updateMonthly_DIMgrd(midx=" << currmind << "):" << ground.layer_report_string("depth CN desc");

  // re-call the 'bdall' soil C contents and assign them to the double-linked layer matrix
  soilbgc.assignCarbonBd2LayerMonthly();

  //only update the thickness at begin of year, since it is a slow process
  if(dslmodule && currmind==0) {
    // v5q-layern-fix: layer N = bd N before the re-division (Refs: see Ground.h)
    if (md->layer_n_remap_fix == 1) { soilbgc.assignNitrogenBd2LayerMonthly(); }
    // calculate the OSL layer thickness from C contents
    ground.updateOslThickness5Carbon(ground.fstsoill);

    // above callings didn't modify the layer matrix structure in case that
    // some layers may be getting too thick or too thin due to C content
    // dynamics then, re-do layer division or combination is necessary
    // for better thermal/hydrological simulation
    if (cd.hasnonvascular && ground.moss.type<=0) {  //
      double prvpft = 0.0;

      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.m_veg.nonvascular[ip] != I_vascular) {
          //FIX The following should be refined by at least taking the moss type
          //  with the largest percent cover.
          if (cd.m_veg.vegcov[ip] > prvpft) {
            ground.moss.type = cd.d_veg.nonvascular[ip];
          }
        }
      }
    }

    // v5q-layer-bookkeep (3): litterfall C:N history follows its layer (Refs: see Ground.h)
    if (md->layer_bookkeep_fix == 1) { ground.snapshotLitterCNQueues(); }
    ground.redivideSoilLayers();
    if (md->layer_bookkeep_fix == 1) { ground.remapLitterCNQueues(); }
    // and save the bgc data in double-linked structure back to 'bdall'
    soilbgc.assignCarbonLayer2BdMonthly();
    // v5q-layern-fix: N back to 'bdall' with the C (legacy: bd N stays at the old index)
    if (md->layer_n_remap_fix == 1) { soilbgc.assignNitrogenLayer2BdMonthly(); }
  }

  // moss_dyn (modes 1/2): yearly live-moss thickness (mode 0: nothing runs)
  if (md->moss.mode != 0 && currmind == 0) { updateMossThickness(false); }

  // update soil dimension
  ground.retrieveSoilDimension(&cd.m_soil);

  getSoilFineRootFrac_Monthly();

  cd.d_soil = cd.m_soil;      //soil dimension remains constant in a month
  // update all soil 'bd' to each pft

  assignSoilBd2pfts_monthly();
  BOOST_LOG_SEV(glg, debug) << "END of updateMonthly_DIMgrd((midx=" << currmind << "):" << ground.layer_report_string("depth CN desc");

}

// moss_dyn: see include/MossDyn.h and docs/moss_dyn_worknotes.md
double Cohort::mossTargetThick(const bool just_disturbed) {
  const mossdyn::Params & p = md->moss;
  if (p.mode == 0) { return -1.0; }
  double dmax = (p.dmax < 0.0) ? mossdyn::default_dmax(cd.drainage_type) : p.dmax; // DOS-TEM 4/6 cm
  if (!(dmax >= p.dmin)) { dmax = p.dmin; }
  if (p.mode == 1) {
    const double ysf = just_disturbed ? 0.0 : (double)cd.yrsdist;
    return mossdyn::regrow_thick(dmax, p.dmin, ysf, p.t_half);
  }
  // mode 2: live C of the nonvascular PFTs (gC/m2 ground)
  double cmoss = 0.0;
  bool any = false;
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip] > 0.0 && cd.m_veg.nonvascular[ip] > 0) {
      any = true;
      for (int i=0; i<NUM_PFT_PART; i++) { cmoss += bd[ip].m_vegs.c[i]; }
    }
  }
  if (!any) {
    if (!moss_fallback_warned) {
      std::cerr << "moss_dyn 2: " << chtlu.cmtcode << " has no nonvascular PFT with cover; "
                << "keeping the legacy 0.01 m moss layer for this cohort" << std::endl;
      moss_fallback_warned = true;
    }
    return -1.0;
  }
  return mossdyn::carbon_thick(cmoss, p.bulkden, p.cfrac, p.dmin, dmax);
}

void Cohort::updateMossThickness(const bool just_disturbed) {
  const double d = mossTargetThick(just_disturbed);
  if (d > 0.0) { ground.setMossThickness(d); }
}

/** Adjusting fine root fraction in soil */
void Cohort::getSoilFineRootFrac_Monthly() {
  double mossthick = cd.m_soil.mossthick;
  double totfrootc = 0.0;   // fine root C summed for all PFTs

  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      double layertop, layerbot;
      // covert PFT 10-layer root fraction to acculative ones for interpolating
      double cumrootfrac[MAX_ROT_LAY];
      cumrootfrac[0] = cd.m_veg.frootfrac[0][ip];

      for (int il=1; il<MAX_ROT_LAY; il++) {
        cumrootfrac[il] = cumrootfrac[il-1] + cd.m_veg.frootfrac[il][ip];
      }

      // calculate soil fine root fraction from PFT's 10-rootlayer structure
      // note: At this point, soil fine root fraction ACTUALLY IS
      //       ROOT BIOMASS C distribution along soil profile!
      //       In other words, the variable names are misleading as the value
      //       has been converted from a fraction (which is what is input
      //       in the parameter file) to a pool using the thickness of the layer
      for (int il=0; il<cd.m_soil.numsl; il++) {
        if (cd.m_soil.type[il] > 0) {   // non-moss soil layers only
          layertop = cd.m_soil.z[il] - mossthick;
          layerbot = cd.m_soil.z[il] + cd.m_soil.dz[il] - mossthick;
          cd.m_soil.frootfrac[il][ip] = assignSoilLayerRootFrac(layertop,
                                                                layerbot,
                                                                cumrootfrac,
                                                                ROOTTHICK);
//          cd.m_soil.frootfrac[il][ip] *= bd[ip].m_vegs.c[I_root];  // root C
//          totfrootc += cd.m_soil.frootfrac[il][ip];
        }
      } // end m_soil.numsl loop
    } // end veg.cov[ip] > 0.0
  } // end PFT loop

  // soil fine root fraction - adjusted by both vertical distribution
  //   and root biomass of all PFTs
/*  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      for (int il=0; il<cd.m_soil.numsl; il++) {
        if (cd.m_soil.type[il]>0 && cd.m_soil.frootfrac[il][ip]>0.) {// non-moss soil layers only
          cd.m_soil.frootfrac[il][ip] /= totfrootc;
        } else {
          cd.m_soil.frootfrac[il][ip] = 0.;
        }
      }
    }
  }*/
}

double Cohort::assignSoilLayerRootFrac(const double & topz, const double & botz,
                                       const double cumrootfrac[MAX_ROT_LAY],
                                       const double dzrotlay[MAX_ROT_LAY]) {
  // determine soil layer's location in the root layer matrix
  int indxtop = -1;
  int indxbot = -1;
  double zrotlay[MAX_ROT_LAY];  // root layer top
  zrotlay[0] = 0.;

  for (int i=1; i<MAX_ROT_LAY; i++) {
    zrotlay[i] = zrotlay[i-1]+dzrotlay[i];

    if (topz >= zrotlay[i-1] && topz<zrotlay[i]) {
      indxtop = i-1;
    }

    if ((botz >= zrotlay[i-1] && botz<zrotlay[i]) ||
        (i==MAX_ROT_LAY-1 && botz>=zrotlay[i])) {
      indxbot = i-1;
      break;
    }
  }

  // Calculating fine root fraction in a layer by linear interpolation
  double frfrac=0.;
  double sumfractop = 0.0;
  double sumfracbot = 0.0;

  if (indxtop >= 0. && indxbot>=0) {
    if (indxtop == 0) {
      sumfractop = (cumrootfrac[indxtop] / dzrotlay[indxtop]) * topz;
    } else {
      sumfractop = (cumrootfrac[indxtop]-cumrootfrac[indxtop-1])
                   / dzrotlay[indxtop]
                   * (topz-zrotlay[indxtop])+cumrootfrac[indxtop-1];
    }

    if (indxbot == 0) {
      sumfracbot = cumrootfrac[indxbot]/dzrotlay[indxbot]*botz;
    } else {
      sumfracbot = (cumrootfrac[indxbot]-cumrootfrac[indxbot-1])
                   / dzrotlay[indxbot]
                   * (botz-zrotlay[indxbot])+cumrootfrac[indxbot-1];
    }

    frfrac = sumfracbot - sumfractop;

    if (frfrac<0.0) {
      frfrac = 0.0;
    }
  } else {
    frfrac = 0.;
  }

  return frfrac;
};


/////////////////////////////////////////////////////////////////////
// The following are for 'ed', 'bd' data integration from individual PFTs to all Vegetation
// Or, assign the 'atm' and 'ground' to each PFT
////////////////////////////////////////////////////////////////////////////////////////////

// assign 'atm' portion in 'edall' to all PFT's 'ed' at daily
//   (monthly/yearly not needed, which can be done in 'ed')
void Cohort::assignAtmEd2pfts_daily() {
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.d_veg.vegcov[ip]>0.) {
      ed[ip].d_atms = edall->d_atms;
      ed[ip].d_atmd = edall->d_atmd;
      ed[ip].d_a2l  = edall->d_a2l;
    }
  }
}

// assign 'ground' portion in 'edall' to all PFT's 'ed'
void Cohort::assignGroundEd2pfts_daily() {
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.d_veg.vegcov[ip]>0.) {
      ed[ip].d_snws = edall->d_snws;
      ed[ip].d_sois = edall->d_sois;
      ed[ip].d_snwd = edall->d_snwd;
      ed[ip].d_soid = edall->d_soid;
      ed[ip].d_soi2l  = edall->d_soi2l;
      ed[ip].d_soi2a  = edall->d_soi2a;
      ed[ip].d_snw2a  = edall->d_snw2a;
      ed[ip].d_snw2soi= edall->d_snw2soi;
      ed[ip].monthsfrozen  = edall->monthsfrozen;
      ed[ip].rtfrozendays  = edall->rtfrozendays;
      ed[ip].rtunfrozendays= edall->rtunfrozendays;
    }
  }
}

// integrating (fpc weighted) 'soid.fbtran' in each 'ed' to 'edall'
void Cohort::getSoilTransfactor4all_daily() {
  for (int il=0; il<MAX_SOI_LAY; il++) {
    edall->d_soid.fbtran[il] = 0.;

    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.d_veg.vegcov[ip]>0.) {
        edall->d_soid.fbtran[il] += ed[ip].d_soid.fbtran[il];
      }
    }
  }
}

//TODO Check for other variables to be propogated to edall
void Cohort::getEd4allgrnd_daily(){
  for(int fid=0; fid<MAX_NUM_FNT; fid++){
    edall->d_sois.frontsz[fid] = ground.frntz[fid];
    edall->d_sois.frontstype[fid] = ground.frnttype[fid];
  }
}

// integrating (fpc weighted) 'veg' portion in 'edall' to all PFT's 'ed'
void Cohort::getEd4allveg_daily() {
  edall->d_vegs.rwater  = 0.;
  edall->d_vegs.snow    = 0.;
  edall->d_vegd.rc      = 0.;
  edall->d_vegd.cc      = 0.;
  edall->d_vegd.btran   = 0.;
  edall->d_vegd.m_ppfd  = 0.;
  edall->d_vegd.m_vpd   = 0.;
  edall->d_a2v.rnfl     = 0.;
  edall->d_a2v.rinter   = 0.;
  edall->d_a2v.snfl     = 0.;
  edall->d_a2v.sinter   = 0.;
  edall->d_a2v.swdown   = 0.;
  edall->d_a2v.swinter  = 0.;
  edall->d_a2v.pardown  = 0.;
  edall->d_a2v.parabsorb= 0.;
  edall->d_v2a.swrefl   = 0.;
  edall->d_v2a.evap     = 0.;
  edall->d_v2a.tran     = 0.;
  edall->d_v2a.evap_pet = 0.;
  edall->d_v2a.tran_pet = 0.;
  edall->d_v2a.sublim   = 0.;
  edall->d_v2a.evap_moss = 0.; // v5l S4
  edall->d_v2g.swthfl   = 0.;
  edall->d_v2g.rdrip    = 0.;
  edall->d_v2g.rthfl    = 0.;
  edall->d_v2g.sdrip    = 0.;
  edall->d_v2g.sthfl    = 0.;

  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.d_veg.vegcov[ip]>0.) {
      edall->d_vegs.rwater  += ed[ip].d_vegs.rwater;
      edall->d_vegs.snow    += ed[ip].d_vegs.snow;
      edall->d_vegd.rc      += ed[ip].d_vegd.rc;
      edall->d_vegd.cc      += ed[ip].d_vegd.cc;
      edall->d_vegd.btran   += ed[ip].d_vegd.btran;
      edall->d_vegd.m_ppfd  += ed[ip].d_vegd.m_ppfd;
      edall->d_vegd.m_vpd   += ed[ip].d_vegd.m_vpd;
      edall->d_a2v.rnfl     += ed[ip].d_a2v.rnfl;
      edall->d_a2v.rinter   += ed[ip].d_a2v.rinter;
      edall->d_a2v.snfl     += ed[ip].d_a2v.snfl;
      edall->d_a2v.sinter   += ed[ip].d_a2v.sinter;
      edall->d_a2v.swdown   += ed[ip].d_a2v.swdown;
      edall->d_a2v.swinter  += ed[ip].d_a2v.swinter;
      edall->d_a2v.pardown  += ed[ip].d_a2v.pardown;
      edall->d_a2v.parabsorb+= ed[ip].d_a2v.parabsorb;
      edall->d_v2a.swrefl   += ed[ip].d_v2a.swrefl;
      edall->d_v2a.evap     += ed[ip].d_v2a.evap;
      edall->d_v2a.tran     += ed[ip].d_v2a.tran;
      edall->d_v2a.evap_pet += ed[ip].d_v2a.evap_pet;
      edall->d_v2a.tran_pet += ed[ip].d_v2a.tran_pet;
      edall->d_v2a.sublim   += ed[ip].d_v2a.sublim;
      edall->d_v2a.evap_moss += ed[ip].d_v2a.evap_moss; // v5l S4 (0 when off)
      edall->d_v2g.swthfl   += ed[ip].d_v2g.swthfl;
      edall->d_v2g.rdrip    += ed[ip].d_v2g.rdrip;
      edall->d_v2g.rthfl    += ed[ip].d_v2g.rthfl;
      edall->d_v2g.sdrip    += ed[ip].d_v2g.sdrip;
      edall->d_v2g.sthfl    += ed[ip].d_v2g.sthfl;
    }
  }
}

// integrating 'veg' and 'ground' portion in 'edall' as 'land (community)'
// Note: this 'l2a' is monthly/yearly integrated in
//         'ed->atm_endofDay/_endofMonth'
void Cohort::getEd4land_daily() {

  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.d_veg.vegcov[ip]>0.) {

      ed[ip].d_l2a.eet = ed[ip].d_v2a.evap + ed[ip].d_v2a.sublim
                         + ed[ip].d_v2a.tran +ed[ip].d_snw2a.sublim
                         + ed[ip].d_soi2a.evap;
      if (md->nv_rain_surface == 1) { ed[ip].d_l2a.eet += ed[ip].d_v2a.evap_moss; } // v5l S4

      ed[ip].d_l2a.pet = ed[ip].d_v2a.evap_pet + ed[ip].d_v2a.sublim
                         + ed[ip].d_v2a.tran_pet + ed[ip].d_snw2a.sublim
                         + ed[ip].d_soi2a.evap_pet;
    }
  }

  //
  edall->d_l2a.eet = edall->d_v2a.evap + edall->d_v2a.sublim + edall->d_v2a.tran
                     + edall->d_snw2a.sublim + edall->d_soi2a.evap;
  // Refs (S4): moss as a ground/soil layer (Chadburn et al. 2015, doi:10.5194/gmd-8-1493-2015; Yi et al. 2009, doi:10.1029/2008JG000841); moss/understory evaporation (Heijmans et al. 2004, doi:10.1016/j.agrformet.2003.12.006).
  if (md->nv_rain_surface == 1) {
    // v5l S4 mode 1: moss-surface evaporation is booked apart from canopy evaporation
    edall->d_l2a.eet += edall->d_v2a.evap_moss;
  }

  edall->d_l2a.pet = edall->d_v2a.evap_pet + edall->d_v2a.sublim
                     + edall->d_v2a.tran_pet + edall->d_snw2a.sublim
                     + edall->d_soi2a.evap_pet;
}

// assign 'ground' portion in 'bdall' to each PFT's 'bd'
void Cohort::assignSoilBd2pfts_monthly() {
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      bd[ip].m_sois   = bdall->m_sois;
      bd[ip].m_soid   = bdall->m_soid;
      bd[ip].m_soi2l  = bdall->m_soi2l;
      bd[ip].m_soi2a  = bdall->m_soi2a;
      bd[ip].m_a2soi  = bdall->m_a2soi;
      bd[ip].m_soi2soi= bdall->m_soi2soi;
      // monthly update annual accumulators
      bd[ip].y_sois   = bdall->y_sois;
      bd[ip].y_soid   = bdall->y_soid;
      bd[ip].y_soi2l  = bdall->y_soi2l;
      bd[ip].y_soi2a  = bdall->y_soi2a;
      bd[ip].y_a2soi  = bdall->y_a2soi;
      bd[ip].y_soi2soi= bdall->y_soi2soi;

      for (int il=0; il<MAX_SOI_LAY; il++) {
        bd[ip].prvltrfcnque[il] = bdall->prvltrfcnque[il];
      }
    }
  }
}

// integrating (vegfrac weighted) 'veg' portion in 'bdall' to all PFT's 'bd'
void Cohort::getBd4allveg_monthly() {
  for (int i=0; i<NUM_PFT_PART; i++) {
    bdall->m_vegs.c[i]    = 0.;
    bdall->m_vegs.strn[i] = 0.;
    bdall->m_a2v.ingpp[i] = 0.;
    bdall->m_a2v.innpp[i] = 0.;
    bdall->m_a2v.gpp[i]   = 0.;
    bdall->m_a2v.npp[i]   = 0.;
    bdall->m_v2a.rg[i]    = 0.;
    bdall->m_v2a.rm[i]    = 0.;
    bdall->m_v2v.nmobil[i]  = 0.;
    bdall->m_v2v.nresorb[i] = 0.;
    bdall->m_v2soi.ltrfalc[i] = 0.; //excluding moss/lichen, for which 'litterfalling' really means moss/lichen death
    bdall->m_v2soi.ltrfaln[i] = 0.;
    bdall->m_soi2v.snuptake[i] = 0.;
  }

  bdall->m_vegs.call    = 0.;
  bdall->m_vegs.labn    = 0.;
  bdall->m_vegs.strnall = 0.;
  bdall->m_vegs.nall    = 0.;
  bdall->m_vegs.deadc   = 0.;
  bdall->m_vegs.deadn   = 0.;
  bdall->m_a2v.ingppall = 0.;
  bdall->m_a2v.innppall = 0.;
  bdall->m_a2v.gppall   = 0.;
  bdall->m_a2v.nppall   = 0.;
  bdall->m_v2a.rgall    = 0.;
  bdall->m_v2a.rmall    = 0.;
  bdall->m_v2soi.d2wdebrisc = 0.;
  bdall->m_v2soi.d2wdebrisn = 0.;
  bdall->m_v2soi.ltrfalcall = 0.;  // excluding moss/lichen
  bdall->m_v2soi.ltrfalnall = 0.;  // excluding moss/lichen
  bdall->m_v2soi.mossdeathc = 0.;
  bdall->m_v2soi.mossdeathn = 0.;
  bdall->m_v2v.nmobilall  = 0.;
  bdall->m_v2v.nresorball = 0.;
  bdall->m_soi2v.innuptake = 0.;

  for (int il=0; il<MAX_SOI_LAY; il++) {
    bdall->m_soi2v.nextract[il] = 0.;
  }

  bdall->m_soi2v.lnuptake   = 0.;
  bdall->m_soi2v.norguptake = 0.;   // NORG
  for (int il=0; il<MAX_SOI_LAY; il++) { bdall->m_soi2v.nextract_org[il] = 0.; }
  bdall->m_soi2v.snuptakeall= 0.;

  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      bdall->m_v2soi.d2wdebrisc += bd[ip].m_v2soi.d2wdebrisc;
      bdall->m_v2soi.d2wdebrisn += bd[ip].m_v2soi.d2wdebrisn;

      for (int i=0; i<NUM_PFT_PART; i++) {
        bdall->m_vegs.c[i]    += bd[ip].m_vegs.c[i];
        bdall->m_vegs.strn[i] += bd[ip].m_vegs.strn[i];
        bdall->m_a2v.ingpp[i] += bd[ip].m_a2v.ingpp[i];
        bdall->m_a2v.innpp[i] += bd[ip].m_a2v.innpp[i];
        bdall->m_a2v.gpp[i]   += bd[ip].m_a2v.gpp[i];
        bdall->m_a2v.npp[i]   += bd[ip].m_a2v.npp[i];
        bdall->m_v2a.rg[i]    += bd[ip].m_v2a.rg[i];
        bdall->m_v2a.rm[i]    += bd[ip].m_v2a.rm[i];
        bdall->m_v2v.nmobil[i] += bd[ip].m_v2v.nmobil[i];
        bdall->m_v2v.nresorb[i]+= bd[ip].m_v2v.nresorb[i];

        if (cd.m_veg.nonvascular[ip]==0) {
          bdall->m_v2soi.ltrfalc[i] += bd[ip].m_v2soi.ltrfalc[i];
          bdall->m_v2soi.ltrfaln[i] += bd[ip].m_v2soi.ltrfaln[i];
        }

        bdall->m_soi2v.snuptake[i] += bd[ip].m_soi2v.snuptake[i];
      }

      bdall->m_vegs.labn    += bd[ip].m_vegs.labn;
      bdall->m_vegs.call    += bd[ip].m_vegs.call;
      bdall->m_vegs.strnall += bd[ip].m_vegs.strnall;
      bdall->m_vegs.nall    += bd[ip].m_vegs.nall;
      bdall->m_vegs.deadc   += bd[ip].m_vegs.deadc;
      bdall->m_vegs.deadn   += bd[ip].m_vegs.deadn;
      bdall->m_a2v.ingppall += bd[ip].m_a2v.ingppall;
      bdall->m_a2v.innppall += bd[ip].m_a2v.innppall;
      bdall->m_a2v.gppall   += bd[ip].m_a2v.gppall;
      bdall->m_a2v.nppall   += bd[ip].m_a2v.nppall;
      bdall->m_v2a.rgall    += bd[ip].m_v2a.rgall;
      bdall->m_v2a.rmall    += bd[ip].m_v2a.rmall;

      if (cd.m_veg.nonvascular[ip]==0) {
        bdall->m_v2soi.ltrfalcall += bd[ip].m_v2soi.ltrfalcall;
        bdall->m_v2soi.ltrfalnall += bd[ip].m_v2soi.ltrfalnall;
      }

      if (cd.m_veg.nonvascular[ip]>0) {
        //NOTE: non-vascular plants' litterfalling
        //  (mortality) is for death moss layer C
        bdall->m_v2soi.mossdeathc += bd[ip].m_v2soi.mossdeathc;
        bdall->m_v2soi.mossdeathn += bd[ip].m_v2soi.mossdeathn;
      }

      bdall->m_v2v.nmobilall += bd[ip].m_v2v.nmobilall;
      bdall->m_v2v.nresorball += bd[ip].m_v2v.nresorball;
      bdall->m_soi2v.innuptake+= bd[ip].m_soi2v.innuptake;

      for (int il=0; il<cd.m_soil.numsl; il++) {
        bdall->m_soi2v.nextract[il] += bd[ip].m_soi2v.nextract[il];
      }

      bdall->m_soi2v.lnuptake += bd[ip].m_soi2v.lnuptake;
      bdall->m_soi2v.norguptake += bd[ip].m_soi2v.norguptake;   // NORG
      for (int il=0; il<cd.m_soil.numsl; il++) { bdall->m_soi2v.nextract_org[il] += bd[ip].m_soi2v.nextract_org[il]; }
      bdall->m_soi2v.snuptakeall += bd[ip].m_soi2v.snuptakeall;
    } // end of 'vegcov[ip]>0'
  }

  // below litter-fall vertical distribution needed to integrate from each PFT's
  double sumrtltrfall = 0.;

  for (int il=0; il<cd.m_soil.numsl; il++) {
    bdall->m_v2soi.rtlfalfrac[il] = 0.0;

    for (int ip=0; ip<NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip] > 0.0) {
        bd[ip].m_v2soi.rtlfalfrac[il] = cd.m_soil.frootfrac[il][ip];

        bdall->m_v2soi.rtlfalfrac[il] += bd[ip].m_v2soi.rtlfalfrac[il] *
                                         bd[ip].m_v2soi.ltrfalc[I_root];

      }
    }

    sumrtltrfall +=bdall->m_v2soi.rtlfalfrac[il];
  }

  for (int il=0; il<cd.m_soil.numsl; il++) {
    if (sumrtltrfall>0) {
      bdall->m_v2soi.rtlfalfrac[il] /=sumrtltrfall;
    } else {
      bdall->m_v2soi.rtlfalfrac[il] = 0.;
    }
  }
}


/** fire-balance fixes (fire_c_bookkeep_fix or fire_n_redep_fix 1): months since the last fire and
 * the post-fire standing-dead pools deadc0/deadn0 from the restart, so the re-deposition window and
 * the standing-dead fall resume exactly. Old restarts without them: legacy behaviour plus a warning.
 * Both switches 0: nothing is read or changed (bit-identical).
 */
void Cohort::set_fire_state_from_restartdata() {
  if (md->fire_c_bookkeep_fix != 1 && md->fire_n_redep_fix != 1) { return; }
  if (restartdata.has_fire_state) {
    cd.mthsdist = restartdata.mthsdist;
    for (int ip = 0; ip < NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip] > 0.0) {
        if (restartdata.deadc0[ip] != MISSING_D) { bd[ip].m_vegs.deadc0 = restartdata.deadc0[ip]; }
        if (restartdata.deadn0[ip] != MISSING_D) { bd[ip].m_vegs.deadn0 = restartdata.deadn0[ip]; }
      }
    }
  } else {
    static bool warned = false;
    if (!warned) {
      std::cerr << "WARNING: restart file has no fire state (fire_mthsdist, fire_deadc0, fire_deadn0; "
                << "written by runs with fire_c_bookkeep_fix or fire_n_redep_fix = 1). Months since fire "
                << "and the standing-dead fall start as before (legacy behaviour)." << std::endl;
      warned = true;
    }
    BOOST_LOG_SEV(glg, warn) << "restart has no fire state; legacy months-since-fire / standing-dead fall.";
  }
}

/** Synchronizes Cohort and CohortData's internal fields from the
 * RestartData object.
*/
void Cohort::set_state_from_restartdata() {
  BOOST_LOG_SEV(glg, info) << "Updating this Cohort and CohortData object with "
                           << "values from the RestartData object...";

  // S104/S105 F4/F5 (rst4::bgc_queue, rst5::growingttime): parsed by ModelData.cpp from model_settings (section 116 parse move)
  // S107 restart_debug_log (rst7::debug_log): parsed by ModelData.cpp from model_settings (section 116 parse move)
  if (b2w::mode == 1 && !b2w::applied) {   // S101 B2a warm start: once, on the restart values, before any module reads them
    const std::string g = b2w::guard(md->restart_from, b2w::allow_reapply); if (!g.empty()) { std::cerr << g << std::endl; exit(EXIT_FAILURE); }
    int nsl = 0; while (nsl < MAX_SOI_LAY && restartdata.DZsoil[nsl] > 0.0 && restartdata.DZsoil[nsl] < 1.0e10) { nsl++; }
    double C[MAX_SOI_LAY], N0[MAX_SOI_LAY], dN[MAX_SOI_LAY];
    for (int i = 0; i < nsl; i++) { C[i] = restartdata.rawc[i] + restartdata.soma[i] + restartdata.sompr[i] + restartdata.somcr[i]; N0[i] = restartdata.orgn[i]; }
    b2w::total = b2w::increments(nsl, restartdata.DZsoil, restartdata.TYPEsoil, C, N0, b2w::maxald, b2w::band, b2w::depth, b2w::target, dN);
    if (rst2::b2_top_min > 0.0) { b2w::total = rst2::topMask(nsl, restartdata.DZsoil, dN, rst2::b2_top_min); std::cerr << "B2 b2_top_min " << rst2::b2_top_min << " m: layers above it get no N (S102)" << std::endl; }
    for (int i = 0; i < nsl; i++) { restartdata.orgn[i] += dN[i]; }
    b2w::applied = true;
    FILE* f = fopen((md->output_dir + "b2_warm_record.json").c_str(), "w");
    if (f) { fprintf(f, "{\"target\": %.6g, \"band\": %d, \"maxald\": %.6g, \"depth_below\": %.6g, \"restart_from\": \"%s\", \"total_dN\": %.17g, \"layers\": [", b2w::target, b2w::band, b2w::maxald, b2w::depth, md->restart_from.c_str(), b2w::total);
      double top = 0.0; for (int i = 0; i < nsl; i++) { fprintf(f, "%s{\"il\": %d, \"top\": %.6f, \"dz\": %.6f, \"type\": %d, \"C\": %.17g, \"orgn_before\": %.17g, \"dN\": %.17g, \"orgn_after\": %.17g}", i ? ", " : "", i, top, restartdata.DZsoil[i], restartdata.TYPEsoil[i], C[i], N0[i], dN[i], restartdata.orgn[i]); top += restartdata.DZsoil[i]; }
      fprintf(f, "]}\n"); fclose(f); }
    std::cerr << "B2 warm start applied: +" << b2w::total << " g N m-2 to ORGN (" << nsl << " soil layers; record b2_warm_record.json)" << std::endl;
  }
  veg.set_state_from_restartdata(this->restartdata);
  ground.set_state_from_restartdata(&cd.d_snow, &cd.m_soil, this->restartdata);
  snowenv.set_state_from_restartdata(this->restartdata);
  if (md->snow_scheme == 1) { ground.stratifySnowLayers(false); } // depth-hoar k for the first day
  soilenv.set_state_from_restartdata(this->restartdata);
  if (rst2::thermal_memory == 1 && !md->restart_from.empty()) {   // S102 F1: enthalpy memory from the restart sidecar, skip the Option C re-projection
    rst3::ThermalMem tm;   // S103 F3: THERMAL2 adds the previous-day snow state + pending bookings; THERMAL1 = enthalpy memory only
    if (rst3::readThermalAny(rst2::thermalName(md->restart_from), tm)) { soilenv.enth_init_pending = false; soilenv.enth_have_last = tm.have; soilenv.enth_h_last = tm.h;
      if (tm.ver == 2) { edall->d_snws.swesum = tm.swesum; edall->d_snws.snowthick = tm.snowthick; edall->d_snws.extraswe = tm.extraswe;
        soilenv.enth_bk_snow = tm.bk_snow; soilenv.enth_bk_water = tm.bk_water; soilenv.enth_bk_layer = tm.bk_layer; soilenv.enth_bk_fire = tm.bk_fire;
        soilenv.enth_rm_snow = tm.rm_snow; soilenv.enth_rm_water = tm.rm_water; soilenv.enth_wk_layer = tm.wk_layer; soilenv.seb_fc_last = tm.fc_last; }
      std::cerr << "S103 F1/F3: thermal memory restored (THERMAL" << tm.ver << ", have " << tm.have << "), no re-projection" << std::endl; }
    else { std::cerr << "S102 F1: no thermal sidecar for '" << md->restart_from << "' -> Option C re-projection" << std::endl; }
  }
  if (rst2::pft_frozen == 1) {   // S102 F2: restored frozen counters into every PFT (as assignGroundEd2pfts_daily)
    for (int ip = 0; ip < NUM_PFT; ip++) { if (restartdata.vegcov[ip] > 0.0) { ed[ip].monthsfrozen = edall->monthsfrozen; ed[ip].rtfrozendays = edall->rtfrozendays; ed[ip].rtunfrozendays = edall->rtunfrozendays; } }
  }
  solprntenv.set_state_from_restartdata(this->restartdata);
  { const double up = edall->d_soid.rtdpgdd;   // S105 F5: rtdpgdd seed (upstream = growingttime[0])
    const double s = rst5::seedRtdpgdd(up, edall->rtfrozendays, rst5::growingttime);
    if (rst5::growingttime == 1) { edall->d_soid.rtdpgdd = s; edall->m_soid.rtdpgdd = s; for (int ip = 0; ip < NUM_PFT; ip++) { ed[ip].d_soid.rtdpgdd = s; ed[ip].m_soid.rtdpgdd = s; } }
    if (rst7::on()) { const std::streamsize p0 = std::cerr.precision(17); std::cerr << "S105 F5=" << rst5::growingttime << " rtfrozendays=" << edall->rtfrozendays << " rtdpgdd upstream=" << up << " used=" << edall->d_soid.rtdpgdd << std::endl; std::cerr.precision(p0); } }
  soilbgc.set_state_from_restartdata(this->restartdata);
  if (rst4::bgc_queue == 1) {   // S104 F4: rebuild the 12-entry litterfall C:N queue (written order)
    for (int il = 0; il < MAX_SOI_LAY; il++) { double v[12]; for (int i = 0; i < 12; i++) { v[i] = restartdata.prvltrfcnA[i][il]; } rst4::fillFrom12(bdall->prvltrfcnque[il], v, MISSING_D); }
    for (int ip = 0; ip < NUM_PFT; ip++) { if (restartdata.vegcov[ip] > 0.0) { for (int il = 0; il < MAX_SOI_LAY; il++) { bd[ip].prvltrfcnque[il] = bdall->prvltrfcnque[il]; } } }
    if (rst7::on()) std::cerr << "S104 F4: prvltrfcnque rebuilt from 12 restart entries" << std::endl;
  }
  if (rst7::on()) { std::cerr << "S104 prvltrfcnque lens (F4=" << rst4::bgc_queue << "):"; for (int il = 0; il < MAX_SOI_LAY; il++) { if (!bdall->prvltrfcnque[il].empty()) std::cerr << " L" << il << "=" << bdall->prvltrfcnque[il].size(); } std::cerr << std::endl; }
  fire.set_state_from_restartdata(this->restartdata);
  // v5q-d2m-gate: previous-year ALD (absent in old restarts -> MISSING -> 0)
  cd.d2m_ald_prevyr = (restartdata.d2m_ald_prevyr >= 0.0) ? restartdata.d2m_ald_prevyr : 0.0;
  if (frzrh::nrel == 2) {   // S100: held pool from the restart sidecar (missing -> 0)
    double ex = 0.0; const int nr = md->restart_from.empty() ? -1 : frz2::readSidecar(frz2::sidecarName(md->restart_from), frzrh::hold, frzrh::NL, &ex);
    if (nr < 0) { for (int i = 0; i < frzrh::NL; i++) { frzrh::hold[i] = 0.0; } std::cerr << "FRZRH v2: no restart sidecar for '" << md->restart_from << "' -> held N = 0" << std::endl; }
    else { frzrh::hold[frzrh::NL - 1] += ex; std::cerr << "FRZRH v2: restart sidecar read: " << nr << " layers, held N " << frzrh::holdTotal() << std::endl; }
  }

  for(int ii=0; ii<NUM_PFT; ii++){
    vegbgc[ii].set_state_from_restartdata(this->restartdata);
    if (RestartData::nstarve_sidecar) {   // NSTARVE
      vegbgc[ii].ndebt = restartdata.ns_debt[ii]; vegbgc[ii].ndebt_lastyr = restartdata.ns_lastdebt[ii];
      vegbgc[ii].ndebt_grow_years = restartdata.ns_grow[ii]; vegbgc[ii].ndebt_flagged = restartdata.ns_flag[ii];
    }
    vegenv[ii].set_state_from_restartdata(this->restartdata);
  }
  set_fire_state_from_restartdata();   // fire-balance fixes (no-op when both switches are 0)
  set_tk_state_from_restartdata();     // RTS (no-op when thermokarst = 0)
  // Hg tracer (hg_tracer = 1 only): state from the optional hg_state variable, else initialized from
  // C x RHgC at the start of the next month (hg_month_begin)
  hg = hgtr::State(); hg_have_prev = false; hg_recording = false; hg_rec.clear();
  if (md->hg.tracer == 1 && restartdata.has_hg_state) {
    hgtr::unpack(hg, restartdata.hg_state, cd.m_soil.numsl);
    if (restartdata.has_hg_thaw) { hg.zmax = restartdata.hg_thaw[0]; hg.zpf = restartdata.hg_thaw[1]; }   // T2 phase 6b
  }
  hgdoc = hgtr::DocState();   // DOC step 1: optional hg_doc (else empty pools at the first DOC month)
  if (md->hg.tracer == 1 && md->hg.t2_doc == 1 && restartdata.has_hg_doc) { hgtr::doc_unpack(hgdoc, restartdata.hg_doc); }

  //  FIX: how to handle ground?? and snwstate_dim?? Looks like it is
  //  used for both m_snow and d_snow and y_snow??? which to update???
  // add more here....
  // Right now, ground is instantiated when the model is, and various
  // parts of it are updated in different functions above. It is
  // difficult to tell if all ground values are being updated correctly
  // since so many values are out of bounds when written to the
  // restart file. 

}


/** Synchronizes Cohort's RestartData object from fields of Cohort and
* CohortData. The RestartData object should have methods for serializing
* or otherwise packaging the data for archiving or communication with
* another process.
*/
void Cohort::set_restartdata_from_state() {
  BOOST_LOG_SEV(glg, info) << "Updating this Cohort's restartdata member with "
                           << "values from the model's state (various fields of "
                           << " Cohort and CohortData).";

  // clear the restartdata object
  restartdata.reinitValue();
  if (rst2::thermal_memory == 1) {   // S102 F1: enthalpy memory sidecar next to the eq restart
    rst3::ThermalMem tm; tm.have = soilenv.enth_have_last; tm.h = soilenv.enth_h_last;   // S103 F3: THERMAL2
    tm.swesum = edall->d_snws.swesum; tm.snowthick = edall->d_snws.snowthick; tm.extraswe = edall->d_snws.extraswe;
    tm.bk_snow = soilenv.enth_bk_snow; tm.bk_water = soilenv.enth_bk_water; tm.bk_layer = soilenv.enth_bk_layer; tm.bk_fire = soilenv.enth_bk_fire;
    tm.rm_snow = soilenv.enth_rm_snow; tm.rm_water = soilenv.enth_rm_water; tm.wk_layer = soilenv.enth_wk_layer; tm.fc_last = soilenv.seb_fc_last;
    const std::string fn = rst2::thermalName(md->output_dir + "restart-eq.nc"); if (!rst3::writeThermal2(fn, tm)) { std::cerr << "S103 F3: cannot write " << fn << std::endl; }
  }
  if (b2w::applied) {   // S101: B2 guard sidecar next to the eq restart
    FILE* f = fopen(b2w::sidecarName(md->output_dir + "restart-eq.nc").c_str(), "w"); if (f) { fprintf(f, "{\"n_b2_warm\": 1, \"target\": %.6g, \"band\": %d, \"total_dN\": %.17g}\n", b2w::target, b2w::band, b2w::total); fclose(f); }
  }
  if (frzrh::nrel == 2) {   // S100: held pool -> sidecar next to the eq restart
    const std::string fn = frz2::sidecarName(md->output_dir + "restart-eq.nc");
    if (!frz2::writeSidecar(fn, frzrh::hold, frzrh::NL)) { std::cerr << "FRZRH v2: cannot write " << fn << std::endl; }
  }
  if (RestartData::nstarve_sidecar) {   // NSTARVE
    for (int ip = 0; ip < NUM_PFT; ip++) {
      restartdata.ns_debt[ip] = vegbgc[ip].ndebt; restartdata.ns_lastdebt[ip] = vegbgc[ip].ndebt_lastyr;
      restartdata.ns_grow[ip] = vegbgc[ip].ndebt_grow_years; restartdata.ns_flag[ip] = vegbgc[ip].ndebt_flagged;
    }
  }
  
  // atm
  restartdata.dsr                = edall->d_atms.dsr;
  restartdata.firea2sorgn        = fd->fire_a2soi.orgn; // to re-deposit fire-emitted N in one FRI

  // vegetation
  restartdata.yrsdist     = cd.yrsdist;
  if (md->fire_c_bookkeep_fix == 1 || md->fire_n_redep_fix == 1) {   // fire-balance fixes: fire state
    restartdata.write_fire_state = true;
    restartdata.mthsdist = cd.mthsdist;
  }
  if (md->hg.tracer == 1 && hg.init) {   // Hg tracer state (written only when hg_tracer = 1)
    restartdata.write_hg_state = true;
    hgtr::pack(hg, restartdata.hg_state);
    if (md->hg.t2 == 1 && (md->hg.t2_deepspread == 1 || md->hg.t2_thawrel == 1)) {   // T2 phase 6b: thaw state (only with a switch on)
      restartdata.write_hg_thaw = true; restartdata.hg_thaw[0] = hg.zmax; restartdata.hg_thaw[1] = hg.zpf;
    }
    if (md->hg.t2 == 1 && md->hg.t2_doc == 1 && hgdoc.init) {   // DOC step 1: DOC pools (only with hg_t2_doc = 1)
      restartdata.write_hg_doc = true; hgtr::doc_pack(hgdoc, restartdata.hg_doc);
    }
  }
  if (md->thermokarst == 1) {   // RTS state (written only when thermokarst = 1)
    restartdata.write_tk_state = true;
    restartdata.tk_drainage_type = cd.drainage_type;
    restartdata.tk_exinit = ground.tk_excess_initialized ? 1 : 0;
    restartdata.tk_init = ground.tk_months_since_init + 1;
    restartdata.tk_subsidence = ground.tk_subsidence;
    for (int il = 0; il < MAX_SOI_LAY; il++) { restartdata.tk_exice[il] = 0.0; }
    int il = 0;
    for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
      restartdata.tk_exice[il] = l->excess_ice;
    }
    tk_rg_pack(restartdata.tk_rg_state);
    if (md->tk_ch4 && md->tk_ch4_scheme == 2) {   // RTS CH4 scheme (b) pool (only then written)
      restartdata.write_tk_ch4pool = true;
      for (int k = 0; k < MAX_SOI_LAY; k++) { restartdata.tk_ch4pool[k] = ground.tk_ch4pool[k]; }
    }
  }

  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip] > 0.0) {
      restartdata.ifwoody[ip]    = cd.m_veg.ifwoody[ip];
      restartdata.ifdeciwoody[ip]= cd.m_veg.ifdeciwoody[ip];
      restartdata.ifperenial[ip] = cd.m_veg.ifperenial[ip];
      restartdata.nonvascular[ip]= cd.m_veg.nonvascular[ip];
      restartdata.vegage[ip]     = cd.m_veg.vegage[ip];
      restartdata.vegcov[ip]     = cd.m_veg.vegcov[ip];
      restartdata.lai[ip]        = cd.m_veg.lai[ip];

      for (int i = 0; i < MAX_ROT_LAY; i++) {
        restartdata.rootfrac[i][ip] = cd.m_veg.frootfrac[i][ip];
      }

      restartdata.vegwater[ip] = ed[ip].m_vegs.rwater; //canopy water - 'vegs_env'
      restartdata.vegsnow[ip]  = ed[ip].m_vegs.snow;   //canopy snow  - 'vegs_env'

      for (int i = 0; i < NUM_PFT_PART; i++) {
        restartdata.vegc[i][ip] = bd[ip].m_vegs.c[i];  // - 'vegs_bgc'
        restartdata.strn[i][ip] = bd[ip].m_vegs.strn[i];
        restartdata.vegC2N[i][ip] = vegbgc[ip].bgcpar.c2neven[i];
      }

      restartdata.labn[ip]         = bd[ip].m_vegs.labn;
      restartdata.deadc[ip]        = bd[ip].m_vegs.deadc;
      restartdata.deadn[ip]        = bd[ip].m_vegs.deadn;
      if (md->fire_c_bookkeep_fix == 1 || md->fire_n_redep_fix == 1) {   // fire-balance fixes
        restartdata.deadc0[ip] = bd[ip].m_vegs.deadc0;
        restartdata.deadn0[ip] = bd[ip].m_vegs.deadn0;
      }
      restartdata.eetmx[ip]        = cd.m_vegd.eetmx[ip];
      restartdata.topt[ip]         = cd.m_vegd.topt[ip];
      restartdata.unnormleaf[ip]   = cd.m_vegd.unnormleaf[ip];
      restartdata.unnormleafmx[ip] = cd.m_vegd.unnormleafmx[ip];
      restartdata.growingttime[ip] = cd.m_vegd.growingttime[ip];

      // this is for f(foliage) in GPP to be sure f(foliage) not going down
      restartdata.foliagemx[ip] = cd.m_vegd.foliagemx[ip];

      deque<double> tmpdeque1 = cd.toptque[ip];
      int recnum = tmpdeque1.size();

      for (int i=0; i<recnum; i++) {
        restartdata.toptA[i][ip] = tmpdeque1[i];
      }

      deque<double> tmpdeque2 = cd.prvunnormleafmxque[ip];
      recnum = tmpdeque2.size();

      for (int i=0; i<recnum; i++) {
        restartdata.unnormleafmxA[i][ip] = tmpdeque2[i];
      }

      deque<double> tmpdeque3 = cd.prvgrowingttimeque[ip];
      recnum = tmpdeque3.size();

      for (int i=0; i<recnum; i++) {
        restartdata.growingttimeA[i][ip]= tmpdeque3[i];
      }

      deque<double> tmpdeque4 = cd.prveetmxque[ip];
      recnum = tmpdeque4.size();

      for (int i=0; i<recnum; i++) {
        restartdata.eetmxA[i][ip]= tmpdeque4[i];
      }
    } // end of 'if vegcov>0'
  } // end of 'for ip loop'

  // snow - 'restart' from the last point, so be the daily for
  //  'cd' and 'ed', but monthly for 'bd'
  restartdata.numsnwl = cd.d_snow.numsnwl;
  restartdata.snwextramass = cd.d_snow.extramass;

  for(int il =0; il<cd.d_snow.numsnwl; il++) {
    restartdata.DZsnow[il]  = cd.d_snow.dz[il];
    restartdata.AGEsnow[il] = cd.d_snow.age[il];
    restartdata.RHOsnow[il] = cd.d_snow.rho[il];

    // NOTE: for all PFT, ground 'ed' is same, BE sure that is done
    restartdata.TSsnow[il]  = edall->d_snws.tsnw[il];

    restartdata.LIQsnow[il] = edall->d_snws.snwliq[il];
    restartdata.ICEsnow[il] = edall->d_snws.snwice[il];
  }

  // ground-soil
  restartdata.numsl  = cd.d_soil.numsl;     // actual number of soil layers
  restartdata.monthsfrozen   = edall->monthsfrozen;
  // v5q-d2m-gate: written only when d2m_transfer_gate != 0 (gate 0 restart files unchanged)
  //   (v5q-rh-frozen: also when rh_frozen_mode != 0)
  restartdata.d2m_ald_prevyr = (md->d2m_transfer_gate != 0 || md->rh_frozen_mode != 0 || winn::mode == 2 || frzrh::deep_mode != 0 || frzrh::nrel != 0) ? cd.d2m_ald_prevyr : MISSING_D;
  restartdata.rtfrozendays   = edall->rtfrozendays;
  restartdata.rtunfrozendays = edall->rtunfrozendays;
  restartdata.watertab   = edall->d_sois.watertab;
  restartdata.puddle_ice_mm = soilenv.puddle_ice_mm;
  restartdata.magic_puddle  = edall->d_soi2l.magic_puddle;
  soilbgc.bnf_memory_to_restart(restartdata);   // restart-state-carry

  for(int il =0; il<cd.d_soil.numsl; il++) {
    restartdata.DZsoil[il]   = cd.d_soil.dz[il];
    restartdata.AGEsoil[il]  = cd.d_soil.age[il];
    restartdata.TYPEsoil[il] = cd.d_soil.type[il];
    restartdata.TSsoil[il]    = edall->d_sois.ts[il];
    restartdata.LIQsoil[il]   = edall->d_sois.liq[il];
    restartdata.ICEsoil[il]   = edall->d_sois.ice[il];
    restartdata.FROZENsoil[il]= edall->d_sois.frozen[il];
    restartdata.FROZENFRACsoil[il]= edall->d_sois.frozenfrac[il];
  }

  for(int il =0; il<MAX_ROC_LAY; il++) {
    restartdata.TSrock[il] = edall->d_sois.trock[il];
    restartdata.DZrock[il] = ROCKTHICK[il];
  }

  for(int il =0; il<MAX_NUM_FNT; il++) {
    restartdata.frontZ[il]  = edall->d_sois.frontsz[il];
    restartdata.frontFT[il] = edall->d_sois.frontstype[il];
  }

  //
  restartdata.wdebrisc = bdall->m_sois.wdebrisc;
  restartdata.wdebrisn = bdall->m_sois.wdebrisn;

  std::array<double, MAX_SOI_LAY> temp_ch4_bylayer = ground.get_ch4_bylayer();

  for(int il=0; il<cd.m_soil.numsl; il++) {
    restartdata.rawc[il]  = bdall->m_sois.rawc[il];
    restartdata.soma[il]  = bdall->m_sois.soma[il];
    restartdata.sompr[il] = bdall->m_sois.sompr[il];
    restartdata.somcr[il] = bdall->m_sois.somcr[il];
    restartdata.ch4[il] = temp_ch4_bylayer[il];
    restartdata.orgn[il] = bdall->m_sois.orgn[il];
    restartdata.avln[il] = bdall->m_sois.avln[il];
    
    deque<double> tmpdeque = bdall->prvltrfcnque[il];
    int recnum = tmpdeque.size();

    for (int i=0; i<recnum; i++) {
      restartdata.prvltrfcnA[i][il]= tmpdeque[i];
    }
  }
  if (rst7::on()) { std::cerr << "S104 prvltrfcnque write lens:"; for (int il = 0; il < MAX_SOI_LAY; il++) { if (!bdall->prvltrfcnque[il].empty()) std::cerr << " L" << il << "=" << bdall->prvltrfcnque[il].size(); } std::cerr << std::endl; }
}

/////////////////////////////////////////////////////////////////////////////////
// v5p daily_c_split: statistical daily split of the monthly C fluxes (output
// only). Reads the model's monthly fluxes and the daily drivers stored by the
// Env loop; writes only ds_* members and the daily driver copies. See
// DailyCSplit.h and docs/daily-mode-REFERENCES.md.
// Refs: no published source for the exact method; Olsen & Randerson 2004,
//   doi:10.1029/2003JD003968; Fisher et al. 2016, doi:10.5194/bg-13-4271-2016;
//   exact preservation of the monthly total (principle only): Denton 1971,
//   doi:10.1080/01621459.1971.10482227; Chow & Lin 1971, doi:10.2307/1928739.
/////////////////////////////////////////////////////////////////////////////////

// Daily driver copies start the month as NaN, so a day without data gives a
// zero weight (and, if all days are missing, the counted uniform fallback).
void Cohort::ds_begin_month() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (int ip = 0; ip < NUM_PFT; ip++) {
    for (int d = 0; d < 31; d++) {
      ed[ip].daily_ta[d] = nan; ed[ip].daily_par[d] = nan; ed[ip].daily_thaw[d] = nan;
    }
  }
  for (int d = 0; d < 31; d++) {
    for (int il = 0; il < MAX_SOI_LAY; il++) { edall->daily_sws[d][il] = nan; }
  }
}

void Cohort::ds_snapshot_soil(int& numsl, double* z, double* dz, int* type) {
  numsl = cd.m_soil.numsl;
  for (int il = 0; il < MAX_SOI_LAY; il++) {
    z[il] = cd.m_soil.z[il]; dz[il] = cd.m_soil.dz[il];
    if (type) { type[il] = cd.m_soil.type[il]; }
  }
}

void Cohort::updateMonthly_DailyCSplit(const int & dinm) {
  using namespace dcsplit;
  clear(ds_daily);
  ds_flags = 0;
  const int n = dinm;
  if (n < 1 || n > 31) { return; }

  // Vegetation: per PFT (same PFTs as getBd4allveg_monthly), summed.
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
    double wg[31], wr[31];
    for (int d = 0; d < n; d++) {
      wg[d] = vegbgc[ip].ds_gpp_weight(ed[ip].daily_ta[d], ed[ip].daily_par[d],
                                       ed[ip].daily_eet[d], ed[ip].daily_pet[d],
                                       ed[ip].daily_thaw[d]);
      wr[d] = vegbgc[ip].ds_rm_weight(ed[ip].daily_ta[d]);
    }
    PftMonth m;
    m.gpp = bd[ip].m_a2v.gppall;     m.rm = bd[ip].m_v2a.rmall;
    m.rg = bd[ip].m_v2a.rgall;       m.ingpp = bd[ip].m_a2v.ingppall;
    m.innpp = bd[ip].m_a2v.innppall;
    ds_flags |= add_pft(m, wg, wr, n, ds_daily);
  }

  // Soil: per Bgc layer; daily ts/sws of the Env layer at the same index, or
  // (if the Env-loop and Bgc structures differ) of the Env layer containing
  // the Bgc layer's midpoint depth.
  const bool same = same_layers(ds_env_numsl, ds_env_z, ds_env_dz,
                                ds_bgc_numsl, ds_bgc_z, ds_bgc_dz);
  if (!same) { ds_flags |= FLAG_LAYER_REMAP; }
  int ilwd = -1;
  for (int il = 0; il < ds_bgc_numsl && il < MAX_SOI_LAY; il++) {
    if (ds_bgc_type[il] > 0) { ilwd = il; break; } // first non-moss layer, as in deltac
  }
  double w[31];
  for (int il = 0; il < MAX_SOI_LAY; il++) {
    const double M = bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il]
                   + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
    const bool wd = (il == ilwd) && bdall->m_soi2a.rhwdeb != 0.0;
    if (M == 0.0 && !wd) { continue; }
    int je = -1;
    if (il < ds_bgc_numsl) {
      je = same ? il : layer_containing(ds_bgc_z[il] + 0.5 * ds_bgc_dz[il],
                                        ds_env_z, ds_env_dz, ds_env_numsl);
    }
    for (int d = 0; d < n; d++) {
      w[d] = (je >= 0) ? soilbgc.ds_rh_weight(edall->daily_tlayer[d][je], edall->daily_sws[d][je]) : 0.0;
    }
    if (M != 0.0 && add_rh(M, w, n, ds_daily[RHSOM])) { ds_flags |= FLAG_RHSOM; }
    if (wd && add_rh(bdall->m_soi2a.rhwdeb, w, n, ds_daily[RHDWD])) { ds_flags |= FLAG_RHDWD; }
  }
  if (bdall->m_soi2a.rhwdeb != 0.0 && ilwd < 0) { // no non-moss layer: uniform
    double u[31];
    for (int d = 0; d < n; d++) { u[d] = 0.0; }
    add_rh(bdall->m_soi2a.rhwdeb, u, n, ds_daily[RHDWD]);
    ds_flags |= FLAG_RHDWD;
  }

  // reco_ch4ox_output (output only): the same CH4 terms as the monthly rhsom, day by day
  // from the daily CH4 accumulators (their month sums are the monthly totals).
  if (md->reco_ch4ox_output >= 1 && cd.ch4_on) {
    for (int d = 0; d < n; d++) {
      double ox = 0.0;
      for (int il = 0; il < MAX_SOI_LAY; il++) { ox += bdall->daily_ch4_oxid[d][il]; }
      ds_daily[RHSOM][d] += BgcData::reco_ch4ox_add(md->reco_ch4ox_output, ox, bdall->daily_ch4_efflux[d]);
    }
  }

  finish(ds_daily, n);
  count_month(ds_flags, ds_fallback_months, ds_remap_months);
}

/////////////////////////////////////////////////////////////////////////////////
// RTS / thermokarst (model_settings.thermokarst = 1 only; port of rts-regrow 7c9fd634)
/** Thermokarst Disturbance module. */
void Cohort::updateMonthly_Thermokarst(const int & year, const int & midx, std::string stage) {
  BOOST_LOG_NAMED_SCOPE("thermokarst")

  // This does not current 
  if (midx == 0) {
    tkdata->beginOfYear();
  }
  tkdata->clear(); // zero monthly thermokarst fluxes/diagnostics
  tkdata->thermokarst_soid.drainage_type = cd.drainage_type;
  // NBAL_DIAG water check of this RTS step: column soil water incl. excess ice (kg/m2) at the start,
  // just before / after the slump restructuring, at the end; W0 - W1 = TKWDRAIN + TKWLAT (Wpre - Wrm)
  static const bool wbal_diag = getenv("NBAL_DIAG") != NULL;
  auto tk_colwater = [this]() {
    double w = 0.0;
    for (Layer* l = ground.fstsoill; l != NULL && l->isSoil; l = l->nextl) { w += l->liq + l->ice + l->excess_ice; }
    return w;
  };
  const double tk_w0 = wbal_diag ? tk_colwater() : 0.0;
  double tk_wpre = 0.0, tk_wrm = 0.0;

  // RTS CH4 (opt-in): computed on this month's soil state/RH before any slump
  // restructuring, so layer indices match the integrated fluxes.
  if (md->tk_ch4) { updateMonthly_RTSMethane(midx); }

  // Excess ground ice: one-time initialization, then monthly melt/subsidence
  if (md->tk_excess_fraction > 0.0 && !ground.tk_excess_initialized) {
    ground.initExcessIce(md->tk_excess_fraction, md->tk_excess_top, md->tk_excess_bottom);
  }
  double xs_melt = 0.0, xs_drain = 0.0;
  if (ground.tk_excess_initialized) {
    ground.meltExcessIce(xs_melt, xs_drain);
    tkdata->thermokarst_soid.excess_melted += xs_melt;
    tkdata->thermokarst_soid.water_drained += xs_drain;
  }

  if (md->tk_regrow.on && ground.tk_months_since_init < 0) {  // pre-slump GPP record (last 60 months)
    tk_gpp_ring[tk_gpp_i] = bdall->m_a2v.gppall; tk_ingpp_ring[tk_gpp_i] = bdall->m_a2v.ingppall;
    tk_gpp_i = (tk_gpp_i + 1) % 60; tk_gpp_n = std::min(60, tk_gpp_n + 1);
  }
  // see if it is an appropriate time to initiate
  if (md->tk_initiation && thermokarst.should_initiate(year, midx, stage)) {

    BOOST_LOG_SEV(glg, debug) << "Right before thermokarst.initiate(..)  " << ground.layer_report_string();

    double thaw = max(ground.getThawDepth(), tk_prev_ald);

    if(thaw < 0.0){
      BOOST_LOG_SEV(glg, debug) << "Negative thaw depth or active layer depth value. Error in thermokarst prediction.";
    } else if(thaw == 0.0){
      BOOST_LOG_SEV(glg, debug) << "Soil column is completely frozen. No thermokarst can occur.";
    } else{
      thermokarst.setThawDepth(thaw);
      thermokarst.setRTSParams(md->tk_folr, md->tk_c_resp_frac, md->tk_veg_remove_frac);
      if (md->tk_regrow.on) {  // RTS regrow: record the pre-slump state
        for (int ip = 0; ip < NUM_PFT; ip++) {
          tk_rg_type[ip] = RTSRegrow::pftType(chtlu.ifwoody[ip], chtlu.ifdeciwoody[ip], chtlu.nonvascular[ip]);
          for (int i = 0; i < 3; i++) {
            tk_rg_cpre[ip][i] = cd.m_veg.vegcov[ip] > 0. ? std::max(0.0, bd[ip].m_vegs.c[i]) : 0.0;
            tk_rg_npre[ip][i] = cd.m_veg.vegcov[ip] > 0. ? std::max(0.0, bd[ip].m_vegs.strn[i]) : 0.0;
          }
        }
        double g = 0.0, gi = 0.0; for (int k = 0; k < tk_gpp_n; k++) { g += tk_gpp_ring[k]; gi += tk_ingpp_ring[k]; }
        tk_rg_gpp = tk_gpp_n > 0 ? 12.0 * g / tk_gpp_n : 0.0;   // gC/m2/yr
        tk_rg_ingpp = tk_gpp_n > 0 ? 12.0 * gi / tk_gpp_n : 0.0;
        tk_rg_s = RTSRegrow::tau(md->tk_regrow, tk_rg_gpp / 1000.0) / std::max(1e-9, md->tk_regrow.tau_ref);
        tk_rg_olpre = tk_rg_olc(); tk_rg_oladd = 0.0; tk_rg_have = true;
        BOOST_LOG_SEV(glg, info) << "RTS regrow: GPP_pre " << tk_rg_gpp << " gC/m2/yr, tau "
                                 << RTSRegrow::tau(md->tk_regrow, tk_rg_gpp / 1000.0) << " yr, s " << tk_rg_s;
      }
      tk_wpre = tk_colwater();   // TKWLAT: water removed with the slumped soil (output only)
      thermokarst.initiate(year);
      BOOST_LOG_SEV(glg, debug) << "Right after thermokarst.initiate(..)  " << ground.layer_report_string();

      // Rebuild bdall veg state from the post-RTS pft pools so this month's
      // outputs (VEGC etc.) show the removal in the same month as TKLATC/TKRESPC
      // (previously bdall kept its pre-RTS values until next month's aggregation).
      for (int i=0; i<NUM_PFT_PART; i++) { bdall->m_vegs.c[i] = 0.; bdall->m_vegs.strn[i] = 0.; }
      bdall->m_vegs.labn = 0.; bdall->m_vegs.call = 0.; bdall->m_vegs.strnall = 0.;
      bdall->m_vegs.nall = 0.; bdall->m_vegs.deadc = 0.; bdall->m_vegs.deadn = 0.;
      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.m_veg.vegcov[ip]>0.) {
          bd[ip].m_vegs.strnall = bd[ip].m_vegs.strn[I_leaf] + bd[ip].m_vegs.strn[I_stem] + bd[ip].m_vegs.strn[I_root];
        }
      }
      for (int ip=0; ip<NUM_PFT; ip++) {
        if (cd.m_veg.vegcov[ip]>0.) {
          for (int i=0; i<NUM_PFT_PART; i++) {
            bdall->m_vegs.c[i] += bd[ip].m_vegs.c[i];
            bdall->m_vegs.strn[i] += bd[ip].m_vegs.strn[i];
          }
          bdall->m_vegs.labn += bd[ip].m_vegs.labn;
          bdall->m_vegs.call += bd[ip].m_vegs.call;
          bdall->m_vegs.strnall += bd[ip].m_vegs.strnall;
          bdall->m_vegs.nall += bd[ip].m_vegs.nall;
          bdall->m_vegs.deadc += bd[ip].m_vegs.deadc;
          bdall->m_vegs.deadn += bd[ip].m_vegs.deadn;
        }
      }

      BOOST_LOG_SEV(glg, debug) << "Post-thermokarst, assign the updated C/N pools to double linked layer matrix in ground...";
      soilbgc.assignCarbonBd2LayerMonthly(); soilbgc.assignNitrogenBd2LayerMonthly();

      BOOST_LOG_SEV(glg, debug) << "Post-thermokarst, adjust soil structure...";
      // Update mineral soil properties
      ground.updateMineralProperties(&cd.m_soil);

      // May need to rename the below function as it is generic to soil removal
      ground.adjustSoilAfterburn(true); // RTS: also drop emptied mineral layers; after Bd2Layer
      if (md->moss.mode != 0) { updateMossThickness(true); } // moss_dyn: thin moss after the slump (water booked in tk_wrm)
      tk_wrm = tk_colwater();
      tkdata->thermokarst_soid.water_removed = tk_wpre - tk_wrm;

      BOOST_LOG_SEV(glg, debug) << "Post-thermokarst, save the data back to 'bdall'...";
      soilbgc.assignCarbonLayer2BdMonthly(); soilbgc.assignNitrogenLayer2BdMonthly();

      BOOST_LOG_SEV(glg, debug) << "Post-thermokarst, update all other pft's 'bd'...";
      assignSoilBd2pfts_monthly();

      BOOST_LOG_SEV(glg, debug) << "Post-thermokarst, update cd, ground, fine root fraction...";
      cd.yrsdist = 0;
      cd.mthsdist = 0;
      ground.retrieveSnowDimension(&cd.d_snow);
      ground.retrieveSoilDimension(&cd.m_soil);
      cd.d_soil = cd.m_soil;
      cd.y_soil = cd.m_soil;
      getSoilFineRootFrac_Monthly();

      // RTS: instant thaw of (ice-rich) layers down to thermokarst_thaw_depth
      if (md->tk_thaw_depth > 0.0) {
        double drained = 0.0;
        double melted = ground.thawToDepth(md->tk_thaw_depth, drained);
        tkdata->thermokarst_soid.thaw_depth = md->tk_thaw_depth;
        tkdata->thermokarst_soid.ice_melted = melted;
        tkdata->thermokarst_soid.water_drained += drained;
        if (ground.tk_excess_initialized) { // thawed layers release their excess ice
          ground.meltExcessIce(xs_melt, xs_drain);
          tkdata->thermokarst_soid.excess_melted += xs_melt;
          tkdata->thermokarst_soid.water_drained += xs_drain;
        }
        ground.retrieveSoilDimension(&cd.m_soil);
        cd.d_soil = cd.m_soil;
      }
      // RTS: drainage switch (Soil_Env reads cd.drainage_type each step)
      if (md->tk_post_drainage == 0 || md->tk_post_drainage == 1) {
        cd.drainage_type = md->tk_post_drainage;
      }
      tkdata->thermokarst_soid.drainage_type = cd.drainage_type;
      ground.tk_months_since_init = 0;
    }  
  } else { // checking whether thermokarst is expected due to input forcing
    BOOST_LOG_SEV(glg, debug) << "Not time for thermokarst. Nothing to do.";
  }
  if (md->tk_floor.exp_on && ground.tk_months_since_init >= 1) { updateMonthly_RTSFloorExport(); }
  if (md->tk_regrow.on && tk_rg_have && ground.tk_months_since_init >= 0) { updateMonthly_RTSRegrow(); }
  if (ground.tk_months_since_init >= 0) { ground.tk_months_since_init++; }
  tkdata->thermokarst_soid.subsidence = ground.tk_subsidence;
  tkdata->thermokarst_soid.excess_ice = ground.totalExcessIce();
  if (md->tk_ch4) { updateMonthly_RTSMethane_lateral(); }
  if (wbal_diag) {   // columns: yr m W0 Wpre Wrm W1 drained (Wpre = Wrm = 0 without a slump this month)
    fprintf(stderr, "WB %d %d %.6f %.6f %.6f %.6f %.6f\n", year, midx, tk_w0, tk_wpre, tk_wrm, tk_colwater(),
            tkdata->thermokarst_soid.water_drained);
  }
  // Transfer monthly thermokarst data, regardless of initiation
  year_tkdata[midx] = *tkdata;
}

/** RTS CH4 scheme (a): reduced-form partition of this month's RH (RTSMethane.h).
 *  No model state changes: C pools are identical with CH4 on or off. */
void Cohort::updateMonthly_RTSMethane(const int & midx) {
  if (md->tk_ch4_scheme == 2) { updateMonthly_RTSMethaneB(midx); return; }
  std::vector<RTSMethaneLayer> col;
  int il = 0;
  for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < cd.m_soil.numsl; l = l->nextl, il++) {
    RTSMethaneLayer c;
    c.ztop = l->z; c.dz = l->dz; c.tem = l->tem;
    c.rh = bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il]
         + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
    col.push_back(c);
  }
  double lai = 0.0;
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip] > 0.0 && cd.m_veg.lai[ip] > 0.0) { lai += cd.m_veg.lai[ip] * cd.m_veg.vegcov[ip]; }
  }
  const double pond = RTSMethane::pondSaturation(md->tk_ch4par, ground.tk_months_since_init);
  const double sx = 1.0 - (1.0 - pond) * (1.0 - std::max(0.0, std::min(1.0, md->tk_ch4par.bg_sat)));
  RTSMethaneParams p = md->tk_ch4par;
  p.ch4_frac *= RTSMethane::methanogenFactor(p, ground.tk_months_since_init);
  RTSMethaneFluxes f = RTSMethane::compute(col, p, edall->m_sois.watertab, sx, lai);
  soidiag_thermokarst & d = tk_ch4_month;  // copied into tkdata after the slump step
  d.ch4_prod = f.prod; d.ch4_oxid = f.oxid; d.ch4_emis = f.emis; d.ch4_plant = f.plant;
  d.ch4_pool = 0.0; d.pond_sat = pond;
  d.rh_co2 = bdall->m_soi2a.rhsom - f.prod + f.oxid;   // = RHSOM - emis
}

/** RTS CH4 scheme (b): monthly production/oxidation/plant transport with a
 *  per-layer CH4 pool (ground.tk_ch4pool, in restart). Production is an extra
 *  anaerobic decomposition pathway removed from the SOM pools (C conserved:
 *  the C leaves the soil into the CH4 pool, then as CO2 or CH4). */
void Cohort::updateMonthly_RTSMethaneB(const int & midx) {
  const int nsl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
  // keep the column CH4 if the layer count shrank (layer combination)
  for (int il = std::max(nsl, 1); il < MAX_SOI_LAY; il++) {
    if (nsl > 0 && ground.tk_ch4pool[il] != 0.0) {
      ground.tk_ch4pool[nsl - 1] += ground.tk_ch4pool[il];
      ground.tk_ch4pool[il] = 0.0;
    }
  }
  std::vector<RTSMethaneLayer> col;
  std::vector<Layer*> lay;
  int il = 0;
  for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < nsl; l = l->nextl, il++) {
    RTSMethaneLayer c;
    c.ztop = l->z; c.dz = l->dz; c.tem = l->tem;
    c.c[0] = bdall->m_sois.rawc[il]; c.c[1] = bdall->m_sois.soma[il];
    c.c[2] = bdall->m_sois.sompr[il]; c.c[3] = bdall->m_sois.somcr[il];
    c.kd[0] = soilbgc.bgcpar.kdrawc[il]; c.kd[1] = soilbgc.bgcpar.kdsoma[il];
    c.kd[2] = soilbgc.bgcpar.kdsompr[il]; c.kd[3] = soilbgc.bgcpar.kdsomcr[il];
    double fr = 0.0, cov = 0.0;
    for (int ip = 0; ip < NUM_PFT; ip++) {
      if (cd.m_veg.vegcov[ip] > 0.0 && cd.m_soil.frootfrac[il][ip] > 0.0) {
        fr += cd.m_soil.frootfrac[il][ip] * cd.m_veg.vegcov[ip];
      }
      if (cd.m_veg.vegcov[ip] > 0.0) { cov += cd.m_veg.vegcov[ip]; }
    }
    c.froot = cov > 0.0 ? fr / cov : 0.0;
    c.pool = ground.tk_ch4pool[il];
    col.push_back(c); lay.push_back(l);
  }
  double lai = 0.0;
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip] > 0.0 && cd.m_veg.lai[ip] > 0.0) { lai += cd.m_veg.lai[ip] * cd.m_veg.vegcov[ip]; }
  }
  const double pond = RTSMethane::pondSaturation(md->tk_ch4par, ground.tk_months_since_init);
  const double sx = 1.0 - (1.0 - pond) * (1.0 - std::max(0.0, std::min(1.0, md->tk_ch4par.bg_sat)));
  RTSMethaneFluxes f = RTSMethane::computeB(col, md->tk_ch4par, edall->m_sois.watertab, sx, lai, DINM[midx]);
  double removed = 0.0;
  for (size_t i = 0; i < col.size(); i++) {
    const RTSMethaneLayer & c = col[i];
    bdall->m_sois.rawc[i] -= c.dc[0]; bdall->m_sois.soma[i] -= c.dc[1];
    bdall->m_sois.sompr[i] -= c.dc[2]; bdall->m_sois.somcr[i] -= c.dc[3];
    lay[i]->rawc = bdall->m_sois.rawc[i]; lay[i]->soma = bdall->m_sois.soma[i];
    lay[i]->sompr = bdall->m_sois.sompr[i]; lay[i]->somcr = bdall->m_sois.somcr[i];
    removed += c.dc[0] + c.dc[1] + c.dc[2] + c.dc[3];
    ground.tk_ch4pool[i] = c.pool;
  }
  if (removed > 0.0) { assignSoilBd2pfts_monthly(); }
  soidiag_thermokarst & d = tk_ch4_month;  // copied into tkdata after the slump step
  d.ch4_prod = f.prod; d.ch4_oxid = f.oxid; d.ch4_emis = f.emis; d.ch4_plant = f.plant;
  d.ch4_pool = f.pool; d.pond_sat = pond;
  d.rh_co2 = bdall->m_soi2a.rhsom + f.oxid;
}

/** RTS floor (RTSFloor.h): per-layer RH modifiers used inside Soil_Bgc::deltac. Only after initiation. */
void Cohort::updateMonthly_RTSFloorPrep() {
  const int m = ground.tk_months_since_init;
  const RTSFloorParams & p = md->tk_floor;
  soilbgc.tk_rmin_target = -1.0;
  if (p.rmin_on && m >= 0 && tk_rh_nyr[tk_cur_month] > 0) {
    double s = 0.0;
    for (int k = 0; k < tk_rh_nyr[tk_cur_month]; k++) { s += tk_rh_hist[k][tk_cur_month]; }
    soilbgc.tk_rmin_target = RTSFloor::rminFactor(p, m) * s / tk_rh_nyr[tk_cur_month];
  }
  soilbgc.tk_floor_on = (m >= 0) && (p.rh_cap || p.anox || soilbgc.tk_rmin_target > 0.0);
  if (!soilbgc.tk_floor_on) { return; }
  soilbgc.tk_cap_on = p.rh_cap; soilbgc.tk_months = m; soilbgc.tk_floorpar = p;
  for (int il = 0; il < MAX_SOI_LAY; il++) { soilbgc.tk_rhmult[il] = 1.0; soilbgc.tk_capmask[il] = false; }
  const double pond = RTSMethane::pondSaturation(md->tk_ch4par, m);
  int il = 0;
  for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
    soilbgc.tk_capmask[il] = l->isMineral;
    if (p.anox) {
      double sat = RTSMethane::saturatedFraction(l->z, l->dz, edall->m_sois.watertab);
      sat += (1.0 - sat) * pond;
      soilbgc.tk_rhmult[il] = RTSFloor::anoxFactor(p, sat);
    }
  }
}

/** RTS floor (RTSFloor.h): lateral export of a monthly fraction of mineral-layer SOM C and orgN
 *  (floor mass wasting / mudflows). Added to TKLATC/TKLATN, so the cell C/N balance closes. */
void Cohort::updateMonthly_RTSFloorExport() {
  const double f = RTSFloor::exportFraction(md->tk_floor, ground.tk_months_since_init);
  if (f <= 0.0) { return; }
  double dc = 0.0, dn = 0.0;
  int il = 0;
  for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
    if (!l->isMineral) { continue; }
    double * pools[4] = { &bdall->m_sois.rawc[il], &bdall->m_sois.soma[il], &bdall->m_sois.sompr[il], &bdall->m_sois.somcr[il] };
    for (double * q : pools) { if (*q > 0.0) { const double x = f * (*q); *q -= x; dc += x; } }
    if (bdall->m_sois.orgn[il] > 0.0) { const double x = f * bdall->m_sois.orgn[il]; bdall->m_sois.orgn[il] -= x; dn += x; }
  }
  tkdata->thermokarst_soi2lat.orgc += dc;
  tkdata->thermokarst_soi2lat.orgn += dn;
  soilbgc.assignCarbonBd2LayerMonthly(); soilbgc.assignNitrogenBd2LayerMonthly();
  assignSoilBd2pfts_monthly();
}

void Cohort::updateMonthly_RTSMethane_lateral() {
  // the initiation step resets tkdata->thermokarst_soid: copy this month's CH4 now
  soidiag_thermokarst & t = tkdata->thermokarst_soid;
  t.ch4_prod = tk_ch4_month.ch4_prod; t.ch4_oxid = tk_ch4_month.ch4_oxid; t.ch4_emis = tk_ch4_month.ch4_emis;
  t.ch4_plant = tk_ch4_month.ch4_plant; t.ch4_pool = tk_ch4_month.ch4_pool; t.rh_co2 = tk_ch4_month.rh_co2;
  t.pond_sat = tk_ch4_month.pond_sat;
  const double latc = tkdata->thermokarst_soi2lat.orgc + tkdata->thermokarst_soi2lat.vegc;
  tkdata->thermokarst_soid.lat_ch4 = md->tk_ch4par.lat_ch4_frac * latc;
  // scheme (b), slump month: the disturbed column degasses its CH4 pool
  if (md->tk_ch4_scheme == 2 && (tkdata->thermokarst_soid.removal_thickness > 0.0 || latc > 0.0)) {
    double p = 0.0;
    for (int il = 0; il < MAX_SOI_LAY; il++) { p += ground.tk_ch4pool[il]; ground.tk_ch4pool[il] = 0.0; }
    tkdata->thermokarst_soid.ch4_emis += p;
    tkdata->thermokarst_soid.ch4_pool = 0.0;
  }
}

/////////////////////////////////////////////////////////////////////////////////
// RTS post-slump regrowth (RTSRegrow.h)
double Cohort::tk_rg_olc() const {
  double c = 0.0; int il = 0;
  for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
    if (l->isMineral) { continue; }
    c += bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
  }
  return c;
}

void Cohort::rebuildBdallVeg() {
  for (int i=0; i<NUM_PFT_PART; i++) { bdall->m_vegs.c[i] = 0.; bdall->m_vegs.strn[i] = 0.; }
  bdall->m_vegs.labn = 0.; bdall->m_vegs.call = 0.; bdall->m_vegs.strnall = 0.;
  bdall->m_vegs.nall = 0.; bdall->m_vegs.deadc = 0.; bdall->m_vegs.deadn = 0.;
  for (int ip=0; ip<NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip]>0.) {
      for (int i=0; i<NUM_PFT_PART; i++) {
        bdall->m_vegs.c[i] += bd[ip].m_vegs.c[i];
        bdall->m_vegs.strn[i] += bd[ip].m_vegs.strn[i];
      }
      bdall->m_vegs.labn += bd[ip].m_vegs.labn;
      bdall->m_vegs.call += bd[ip].m_vegs.call;
      bdall->m_vegs.strnall += bd[ip].m_vegs.strnall;
      bdall->m_vegs.nall += bd[ip].m_vegs.nall;
      bdall->m_vegs.deadc += bd[ip].m_vegs.deadc;
      bdall->m_vegs.deadn += bd[ip].m_vegs.deadn;
    }
  }
}

/** v2 (2): shrub boost only. B >= 1 for deciduous shrubs and 1 otherwise, so cmax/nmax are never scaled
 *  below their natural (parameter-file) values; there is no growth ceiling in v2 (vegetation equations
 *  unchanged, as in v1). */
void Cohort::updateMonthly_RTSRegrowVeg() {
  const RTSRegrowParams & p = md->tk_regrow;
  const double t = RTSRegrow::tYears(p, ground.tk_months_since_init);
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
    const double B = RTSRegrow::boost(p, tk_rg_type[ip], t);
    vegbgc[ip].calpar.cmax = chtlu.cmax[ip] * B;
    vegbgc[ip].calpar.nmax = chtlu.nmax[ip] * B;
  }
}

/** (1) reseed at stabilization, (4) organic-layer rebuild. External inputs -> TKREGROWC/TKREGROWN. */
void Cohort::updateMonthly_RTSRegrow() {
  const RTSRegrowParams & p = md->tk_regrow;
  const int m = ground.tk_months_since_init;
  const double t = RTSRegrow::tYears(p, m);
  double addc = 0.0, addn = 0.0;
  bool vegchanged = false;
  if (m == RTSRegrow::stabMonth(p) && p.f_reseed > 0.0) {
    for (int ip = 0; ip < NUM_PFT; ip++) {
      if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }
      const double cpre = tk_rg_cpre[ip][0] + tk_rg_cpre[ip][1] + tk_rg_cpre[ip][2];
      const double cnow = bd[ip].m_vegs.c[I_leaf] + bd[ip].m_vegs.c[I_stem] + bd[ip].m_vegs.c[I_root];
      const double need = p.f_reseed * cpre - cnow;
      if (!(need > 0.0) || !(cpre > 0.0)) { continue; }
      for (int i = 0; i < 3; i++) {
        const double dc = need * tk_rg_cpre[ip][i] / cpre;
        const double dn = tk_rg_cpre[ip][i] > 0.0 ? dc * tk_rg_npre[ip][i] / tk_rg_cpre[ip][i] : 0.0;
        bd[ip].m_vegs.c[i] += dc; bd[ip].m_vegs.strn[i] += dn;
        bd[ip].m_vegs.call += dc; bd[ip].m_vegs.strnall += dn; bd[ip].m_vegs.nall += dn;
        addc += dc; addn += dn;
      }
      vegchanged = true;
    }
    if (vegchanged) { rebuildBdallVeg(); }
    tk_rg_olstab = tk_rg_olc();
  }
  if (m >= RTSRegrow::stabMonth(p)) {
    // organic-layer rebuild toward olstab + integral of the rate, never above the pre-slump organic C
    const double tt = std::max(0.0, t + 1.0 / 12.0);  // end of this month
    const double cum = std::min(tt, p.ol_T) * p.ol_rate1 + std::max(0.0, tt - p.ol_T) * p.ol_rate2;
    const double target = std::min(tk_rg_olpre, tk_rg_olstab + cum);
    double x = std::min(std::max(1.0, p.ol_maxmult) * RTSRegrow::olRate(p, t) / 12.0, std::max(0.0, target - tk_rg_olc()));
    x = std::min(x, std::max(0.0, tk_rg_olpre - tk_rg_olstab - tk_rg_oladd));  // never import more than the slump removed
    if (x > 0.0) {
      int il = 0, itop = 0; bool found = false;
      for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
        if (l->isOrganic && !l->isMoss) { itop = il; found = true; break; }   // moss C follows moss thickness
      }
      if (!found) {  // no fibric/humic layer left: first non-moss soil layer
        il = 0;
        for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
          if (!l->isMoss) { itop = il; break; }
        }
      }
      const double xn = p.ol_cn > 0.0 ? x / p.ol_cn : 0.0;
      const double fr = std::max(0.0, std::min(1.0, p.ol_frac_raw));
      bdall->m_sois.rawc[itop] += fr * x; bdall->m_sois.sompr[itop] += (1.0 - fr) * x; bdall->m_sois.orgn[itop] += xn;
      addc += x; addn += xn; tk_rg_oladd += x;
      soilbgc.assignCarbonBd2LayerMonthly(); soilbgc.assignNitrogenBd2LayerMonthly();
      assignSoilBd2pfts_monthly();
    }
  }
  tkdata->thermokarst_soid.regrow_c += addc;
  tkdata->thermokarst_soid.regrow_n += addn;
}

/** RTS (thermokarst = 1 only): base fixes the RTS needs (rts-regrow, there always on) are switched
 *  on only after an RTS initiation, so thermokarst = 1 without a slump equals thermokarst = 0. */
void Cohort::tk_set_month_flags() {
  const bool after = (ground.tk_months_since_init >= 0);
  soilbgc.tk_litter_fix = after;
  soilenv.tk_nofibric_fix = after;
  // after an RTS initiation the soil safety net conserves C and N in this cell (Integrator.h,
  // n_safetynet_conserve level 2 = L1 + exact soil accumulation); before it, and in cells without
  // an RTS, the global model_settings.n_safetynet_conserve applies unchanged
  Integrator::n_safetynet_conserve = (after && md->tk_safetynet_conserve) ? std::max(md->n_safetynet_conserve, 2)
                                                                          : md->n_safetynet_conserve;
}

/** RTS (thermokarst = 1 only): RTS state from the restart file. Old restarts (no tk_* variables):
 *  WARNING, the RTS starts as not initiated with no excess ice. */
void Cohort::set_tk_state_from_restartdata() {
  if (md->thermokarst != 1) { return; }
  if (!restartdata.has_tk_state) {
    static bool warned = false;
    if (!warned) {
      std::cerr << "WARNING: restart file has no RTS state (tk_drainage_type, tk_init, tk_exinit, "
                << "tk_subsidence, tk_exice; written by runs with thermokarst = 1). The RTS starts as "
                << "not initiated, with no excess ice." << std::endl;
      warned = true;
    }
    return;
  }
  if (restartdata.tk_exinit == 1) {
    ground.tk_excess_initialized = true;
    ground.tk_subsidence = restartdata.tk_subsidence;
    ground.tk_prev_subsidence = restartdata.tk_subsidence;
    int il = 0;
    for (Layer* l = ground.fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
      double x = restartdata.tk_exice[il];
      l->excess_ice = (x == MISSING_D || x < 0.0) ? 0.0 : x;
    }
  }
  if (restartdata.tk_init > 0) { ground.tk_months_since_init = restartdata.tk_init - 1; }
  if (restartdata.tk_drainage_type == 0 || restartdata.tk_drainage_type == 1) {
    cd.drainage_type = restartdata.tk_drainage_type;
  }
  if (md->tk_ch4 && md->tk_ch4_scheme == 2 && restartdata.has_tk_ch4pool) {   // RTS CH4 scheme (b) pool
    for (int il = 0; il < MAX_SOI_LAY; il++) {
      double x = restartdata.tk_ch4pool[il];
      ground.tk_ch4pool[il] = (x == MISSING_D || !(x > 0.0)) ? 0.0 : x;
    }
  }
  if (restartdata.has_tk_rg_state) {
    tk_rg_unpack(restartdata.tk_rg_state);
  } else {
    static bool warned_rg = false;
    if (!warned_rg) {
      std::cerr << "WARNING: restart file has RTS state but no tk_regrow_state (older thermokarst "
                << "restart): post-slump regrowth and floor-RH history start from scratch." << std::endl;
      warned_rg = true;
    }
  }
}

/** RTS: flat copy of the regrowth / floor-RH state (layout version 1, RestartData::TK_RG_NSTATE
 *  values; ints and bools stored as exact doubles). Order must match tk_rg_unpack. */
void Cohort::tk_rg_pack(double * s) const {
  int k = 0;
  s[k++] = tk_rg_have ? 1.0 : 0.0;
  for (int ip = 0; ip < NUM_PFT; ip++) for (int j = 0; j < 3; j++) { s[k++] = tk_rg_cpre[ip][j]; }
  for (int ip = 0; ip < NUM_PFT; ip++) for (int j = 0; j < 3; j++) { s[k++] = tk_rg_npre[ip][j]; }
  for (int ip = 0; ip < NUM_PFT; ip++) { s[k++] = tk_rg_type[ip]; }
  for (double x : {tk_rg_s, tk_rg_gpp, tk_rg_olpre, tk_rg_olstab, tk_rg_oladd, tk_rg_ncarry}) { s[k++] = x; }
  for (int i = 0; i < 12; i++) { s[k++] = tk_rg_gpp12[i]; }
  s[k++] = tk_rg_gpp12_n; s[k++] = tk_rg_gpp12_i;
  s[k++] = tk_rg_ingpp;
  for (int i = 0; i < 12; i++) { s[k++] = tk_rg_ingpp12[i]; }
  s[k++] = tk_rg_taper;
  for (int i = 0; i < 60; i++) { s[k++] = tk_gpp_ring[i]; }
  for (int i = 0; i < 60; i++) { s[k++] = tk_ingpp_ring[i]; }
  s[k++] = tk_gpp_n; s[k++] = tk_gpp_i;
  for (int y = 0; y < 10; y++) for (int m = 0; m < 12; m++) { s[k++] = tk_rh_hist[y][m]; }
  for (int m = 0; m < 12; m++) { s[k++] = tk_rh_nyr[m]; }
  for (int m = 0; m < 12; m++) { s[k++] = tk_rh_next[m]; }
  assert(k == RestartData::TK_RG_NSTATE);
}

void Cohort::tk_rg_unpack(const double * s) {
  int k = 0;
  tk_rg_have = (s[k++] != 0.0);
  for (int ip = 0; ip < NUM_PFT; ip++) for (int j = 0; j < 3; j++) { tk_rg_cpre[ip][j] = s[k++]; }
  for (int ip = 0; ip < NUM_PFT; ip++) for (int j = 0; j < 3; j++) { tk_rg_npre[ip][j] = s[k++]; }
  for (int ip = 0; ip < NUM_PFT; ip++) { tk_rg_type[ip] = (int)std::lround(s[k++]); }
  tk_rg_s = s[k++]; tk_rg_gpp = s[k++]; tk_rg_olpre = s[k++];
  tk_rg_olstab = s[k++]; tk_rg_oladd = s[k++]; tk_rg_ncarry = s[k++];
  for (int i = 0; i < 12; i++) { tk_rg_gpp12[i] = s[k++]; }
  tk_rg_gpp12_n = (int)std::lround(s[k++]); tk_rg_gpp12_i = (int)std::lround(s[k++]);
  tk_rg_ingpp = s[k++];
  for (int i = 0; i < 12; i++) { tk_rg_ingpp12[i] = s[k++]; }
  tk_rg_taper = s[k++];
  for (int i = 0; i < 60; i++) { tk_gpp_ring[i] = s[k++]; }
  for (int i = 0; i < 60; i++) { tk_ingpp_ring[i] = s[k++]; }
  tk_gpp_n = (int)std::lround(s[k++]); tk_gpp_i = (int)std::lround(s[k++]);
  for (int y = 0; y < 10; y++) for (int m = 0; m < 12; m++) { tk_rh_hist[y][m] = s[k++]; }
  for (int m = 0; m < 12; m++) { tk_rh_nyr[m] = (int)std::lround(s[k++]); }
  for (int m = 0; m < 12; m++) { tk_rh_next[m] = (int)std::lround(s[k++]); }
  assert(k == RestartData::TK_RG_NSTATE);
}


// ---- Hg tracer (model_settings.hg_tracer = 1 only). See include/HgTracer.h.
/** C snapshot (g C/m2): live veg parts and standing dead of the PFTs with cover, woody debris, soil layers. */
void Cohort::hg_snap(hgtr::Snap & s) const {
  s = hgtr::Snap();
  for (int ip = 0; ip < NUM_PFT; ip++) {
    if (cd.m_veg.vegcov[ip] > 0.) {
      for (int j = 0; j < NUM_PFT_PART; j++) { s.veg[ip][j] = bd[ip].m_vegs.c[j]; }
      s.dead[ip] = bd[ip].m_vegs.deadc;
    }
  }
  s.wd = bdall->m_sois.wdebrisc;
  s.nsl = std::min(cd.m_soil.numsl, MAX_SOI_LAY);
  for (int il = 0; il < s.nsl; il++) {
    s.soil[il] = bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
    s.dz[il] = cd.m_soil.dz[il];
    s.type[il] = cd.m_soil.type[il];
  }
}

/** One tracer step from snapshot a to now; a becomes the new snapshot. HG_DIAG (env) prints the step. */
void Cohort::hg_track(hgtr::Snap & a, const hgtr::Flux & f, const char * label) {
  hgtr::Snap b; hg_snap(b);
  const hgtr::Acc m0 = hg.m;
  hg_do_step(a, b, f);
  static const bool diag = getenv("HG_DIAG") != NULL;
  if (diag) {
    const double ul = hg.m.unexpl_closs - m0.unexpl_closs, ug = hg.m.unexpl_cgain - m0.unexpl_cgain;
    fprintf(stderr, "HG %s %d %d nsl %d->%d unexplC_loss %.6g unexplC_gain %.6g Hgtot %.9g balerr %.3g\n", label,
            cd.year, cd.month, a.nsl, b.nsl, ul, ug, hg.total(), hg.balance_error());
  }
  a = b;
}

/** One tracer step (recorded for the spin-up while hg_recording). */
void Cohort::hg_do_step(const hgtr::Snap & a, const hgtr::Snap & b, const hgtr::Flux & f) {
  if (hg_recording) { hgtr::Rec r; r.a = a; r.b = b; r.f = f; hg_rec.push_back(r); }
  static const bool diag2 = getenv("HG_DIAG2") != NULL;   // diagnostic: Hg in organic / mineral layers per step
  double o0 = 0, m0 = 0;
  if (diag2) { for (int l = 0; l < std::min(a.nsl, MAX_SOI_LAY); l++) { (hgtr::is_mineral(a.type[l]) ? m0 : o0) += hg.soil[l]; } }
  hgtr::step(md->hg, hg, a, b, f);
  if (diag2) {
    double o1 = 0, m1 = 0;
    for (int l = 0; l < std::min(b.nsl, MAX_SOI_LAY); l++) { (hgtr::is_mineral(b.type[l]) ? m1 : o1) += hg.soil[l]; }
    fprintf(stderr, "HG2 %d %d tr %d same %d nsl %d %d org %.6g min %.6g dorg %.6g dmin %.6g\n", cd.year, cd.month, f.tr,
            (int)hgtr::same_geometry(a, b), a.nsl, b.nsl, o1, m1, o1 - o0, m1 - m0);
  }
}

/** Calendar year for the deposition series: tr-run hg_tr_year0 + yrcnt, sc-run hg_sc_year0 + yrcnt,
 *  pre-run / eq-run / sp-run hg_dep_spin_year. */
int Cohort::hg_cal_year(const int yrcnt, const std::string & stage) const {
  if (stage.find("tr") != std::string::npos) { return md->hg.tr_year0 + yrcnt; }
  if (stage.find("sc") != std::string::npos) { return md->hg.sc_year0 + yrcnt; }
  return md->hg.spin_year;
}

/** Start of the month: initialize from C x RHgC if needed, apply the gap since last month, clear accumulators. */
void Cohort::hg_month_begin(const int currmind, hgtr::Snap & a) {
  hg_snap(a);
  if (!hg.init) {
    hgtr::initialize(md->hg, hg, a);
    hg_have_prev = false;
  } else if (hg_have_prev) {
    const hgtr::Flux none;
    const hgtr::Acc m0 = hg.m;
    hg_do_step(hg_prev, a, none);
    hg.m = m0;   // the gap belongs to the previous month's totals (cum keeps it)
  }
  // Hg spin-up (hg_spinup = 1): record hg_spinup_cycle full years (Jan to Jan) after the C x RHgC
  // initialization, then jump hg_spinup_years ahead (hgtr::spinup_jump); once per state (hg.spun, restart).
  if (md->hg.spinup == 1 && hg.init && hg.spun == 0 && currmind == 0) {
    if (hg_recording) {
      hg_rec_years++;
      hg_rec_ys.push_back(hg_rec.size()); hg_rec_yn.push_back(hg.nsl);
      // T1d: the first hg_spinup_cycle full years (Jan to Jan) after the initialization; the jump closes the
      // record with a C-neutral step back to its start (hgtr::spinup_jump), so the geometry may differ at the two ends
      if (hg_rec_years >= md->hg.spinup_cycle) {
        hg_recording = false;
        hg_rec_nsl0 = hg_rec_yn[0];
        const double t0 = hg.total();
        static const bool sdiag = getenv("HG_DIAG") != NULL;
        hgtr::State pre = hg;
        const double cdrift = hgtr::rec_c_drift(hg_rec);
        if (hgtr::spinup_jump(md->hg, hg, hg_rec, hg_rec_nsl0)) {
          hg.spun = 1;
          if (sdiag) {
            fprintf(stderr, "HGSPIN nrec %d nsl %d -> %d Cdrift %.4g total %.6g -> %.6g\n", (int)hg_rec.size(), hg_rec_nsl0, hg.nsl, cdrift, pre.total(), hg.total());
          }
          BOOST_LOG_SEV(glg, info) << "Hg spin-up: " << md->hg.spinup_years << " yr jump (" << md->hg.spinup_cycle << "-yr record, soil C drift " << cdrift << "), total Hg " << t0 << " -> " << hg.total() << " ug/m2";
        } else {
          hg.spun = 2;
          BOOST_LOG_SEV(glg, warn) << "Hg spin-up: jump not finite; spin-up skipped";
        }
        hg_rec.clear(); hg_rec.shrink_to_fit(); hg_rec_ys.clear(); hg_rec_yn.clear();
      }
    }
    if (hg.spun == 0 && !hg_recording) {
      hg_recording = true; hg_rec_years = 0; hg_rec_nsl0 = hg.nsl; hg_rec.clear();
      hg_rec_ys.assign(1, 0); hg_rec_yn.assign(1, hg.nsl);
    }
  }
  hg.m.clear(); hg.mehg_prod_m = 0.0; hg.mehg_hsub_m = 0.0; hg.mehg_kdp_m = 0.0; hg.mehg_exp_m = 0.0; hg.mehg_tbal_m = 0.0; hg.mehg_dem_m = 0.0;
  if (currmind == 0) { hg.y.clear(); hg.mehg_prod_y = 0.0; hg.mehg_hsub_y = 0.0; hg.mehg_kdp_y = 0.0; hg.mehg_exp_y = 0.0; hg.mehg_tbal_y = 0.0; hg.mehg_dem_y = 0.0; }
}

/** MeHg index for this month (hg_mehg = 1). Driver: CH4 production / layer C where the CH4 module is on
 *  (cd.ch4_on, hg_mehg_driver 0), else saturated fraction (water table) x RH / layer C. */
void Cohort::hg_mehg_month(const hgtr::Flux & fbgc) {
  const int nsl = std::min(cd.m_soil.numsl, MAX_SOI_LAY);
  hg.cmt = cd.cmttype;   // T3: CMT class map / sulfate class (hg_t3_class, hg_t3_so4_class)
  const bool ch4drv = cd.ch4_on && md->hg.mehg_driver == 0;
  double aturn[MAX_SOI_LAY] = {}, ts[MAX_SOI_LAY] = {};
  const double wt = edall->m_sois.watertab;
  for (int il = 0; il < nsl; il++) {
    const double c = bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
    ts[il] = edall->m_sois.ts[il];
    if (!(c > 1.0e-9)) { continue; }
    if (ch4drv) {
      aturn[il] = (bdall->m_soi2soi.ch4_rawc[il] + bdall->m_soi2soi.ch4_soma[il]
                 + bdall->m_soi2soi.ch4_sompr[il] + bdall->m_soi2soi.ch4_somcr[il]) / c;
    } else {
      const double dz = cd.m_soil.dz[il];
      double sat = 0.0;
      if (std::isfinite(wt) && dz > 0.0) { sat = fmax(0.0, fmin(1.0, ((cd.m_soil.z[il] + dz) - wt) / dz)); }
      const double rh = bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il] + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
      aturn[il] = sat * fmax(0.0, rh) / c;
    }
  }
  (void)fbgc;
  double ffz[MAX_SOI_LAY] = {};
  if (md->hg.t2_mehg_frzd == 1) {   // phase M3: month mean of the daily freeze factors per layer
    for (int il = 0; il < MAX_SOI_LAY; il++) {
      double dts[31] = {}; for (int id = 0; id < std::min(hg_dnd, 31); id++) { dts[id] = hg_dts[id][il]; }
      ffz[il] = hgtr::mehg_frz_daily(md->hg, dts, std::min(hg_dnd, 31));
    }
  }
  if (md->hg.t2_mehg_satd == 1 && !ch4drv) {   // phase M4 A: proxy saturation from the daily water table x daily thaw state
    const int nd = std::min(hg_dnd, 31);
    for (int il = 0; il < nsl; il++) {
      const double c = bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
      if (!(c > 1.0e-9)) { aturn[il] = 0.0; continue; }
      double g[31] = {};
      for (int id = 0; id < nd; id++) {
        g[id] = (md->hg.t2_mehg_frzd == 1) ? hgtr::mehg_frz_factor(md->hg, hg_dts[id][il])
              : ((hg_dice[id][il] > 0.5 && hg_dice[id][il] > hg_dliq[id][il]) ? 0.0 : 1.0);
      }
      const double sd = hgtr::sat_daily(cd.m_soil.z[il], cd.m_soil.dz[il], hg_dwt, g, nd);
      const double rh = bdall->m_soi2a.rhrawc[il] + bdall->m_soi2a.rhsoma[il] + bdall->m_soi2a.rhsompr[il] + bdall->m_soi2a.rhsomcr[il];
      aturn[il] = sd * fmax(0.0, rh) / c;
      if (md->hg.t2_mehg_frzd == 1) { ffz[il] = 1.0; }   // the daily freeze factor is already inside sd
    }
  }
  const double * ffp = (md->hg.t2_mehg_frzd == 1) ? ffz : nullptr;
  if (md->hg.t2_mehg_lag == 1) {   // phase M2: deferred to after the month's transport (Cohort::updateMonthly, "end")
    for (int il = 0; il < MAX_SOI_LAY; il++) { hg_mlag_a[il] = aturn[il]; hg_mlag_t[il] = ts[il]; hg_mlag_f[il] = ffz[il]; }
    hg_mlag_nsl = nsl; hg_mlag_ch4 = ch4drv; hg_mlag_pend = true; return;
  }
  hgtr::mehg_month(md->hg, hg, aturn, ts, nsl, ch4drv, ffp);
}

// BAGEQ (section 80): monthly per-layer gross / immobilisation / net N mineralisation (see include/BagEq.h). Output only (model_settings.bageq_diag 1;
// all stages; years of the stage restricted by env BAGEQ_Y0..BAGEQ_Y1). Columns: stage, yr (stage year, 0-based), m (0 = Jan), il, type (0 moss, 1 fibric, 2 humic, 3 mineral,
// as CohortData m_soil.type), z, dz, then the monthly integrals gC or gN m-2 month-1: gross_plain, immob_plain, gross_eff, immob_eff, net_raw, net_post, rh,
// and the integrator flag blackhole (1 = the month ended with a forced step, the values are the pre-safety-net integrals).
void bageqWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage) {
  static const long y0 = getenv("BAGEQ_Y0") ? atol(getenv("BAGEQ_Y0")) : 0;
  static const long y1 = getenv("BAGEQ_Y1") ? atol(getenv("BAGEQ_Y1")) : 1000000000L;
  if (yrcnt < y0 || yrcnt > y1) { return; }
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(co.md->output_dir) / "bageq_layer.csv").string().c_str(), std::ios::app);
    fo << "stage,yr,m,il,type,z,dz,gross_plain,immob_plain,gross_eff,immob_eff,net_raw,net_post,rh,blackhole\n";
  }
  const int nl = std::min(co.cd.m_soil.numsl, (int)MAX_SOI_LAY);
  for (int il = 0; il < nl; il++) {
    char b[400];
    snprintf(b, sizeof(b), "%s,%d,%d,%d,%d,%.5f,%.5f,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d\n", stage.substr(0, 2).c_str(), yrcnt, currmind, il, co.cd.m_soil.type[il],
             co.cd.m_soil.z[il], co.cd.m_soil.dz[il], bageq::last[bageq::GROSS_PLAIN][il], bageq::last[bageq::IMMOB_PLAIN][il],
             bageq::last[bageq::GROSS_EFF][il], bageq::last[bageq::IMMOB_EFF][il], bageq::last[bageq::NET_RAW][il], bageq::last[bageq::NET_POST][il],
             bageq::last[bageq::RH_USED][il], bageq::last_blackhole);
    fo << b;
  }
  fo.flush();
}

// NLSPLIT (section 91): monthly overland / drainage AVLN leaching (see include/NLeachSplit.h). Output only (model_settings.nleach_split_out 1).
void nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage) {
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(co.md->output_dir) / "nleach_split.csv").string().c_str(), std::ios::app);
    fo << "stage,yr,m,over,drain,avlnlost,orgnlost,blackhole\n";
  }
  char b[300];
  snprintf(b, sizeof(b), "%s,%d,%d,%.9g,%.9g,%.9g,%.9g,%d\n", stage.substr(0, 2).c_str(), yrcnt, currmind, nlsplit::last[0], nlsplit::last[1],
           co.bdall->m_soi2l.avlnlost, co.bdall->m_soi2l.orgnlost, nlsplit::last_blackhole);
  fo << b; fo.flush();
}

// DIAGP0 (section 69): per-layer N-state diagnostic, output only (model_settings.diag_layer_nstate 1; eq stage; years by env
// DIAG_LN_Y0..DIAG_LN_Y1). Called after the monthly Bgc step; reads state, changes nothing. NETNMIN, NIMMOB and the RH terms are the
// monthly integrator values; term1 = ORGN/C and term2 = micbnup*nimmob*decay are the two terms of Soil_Bgc::getNetmin (nmin sign =
// sign(term1 - term2*...)), decay is the current Soil_Bgc value. N is one ORGN pool per layer (no separate raw/soma/sompr/somcr N).
void Cohort::diagLayerNstate(const int & yrcnt, const int & currmind, const std::string & stage) {
  if (stage.compare(0, 2, "eq") != 0 && !(getenv("DIAG_LN_SP") && stage.compare(0, 2, "sp") == 0)) { return; }   // stage names are "eq-run" etc.; DIAG_LN_SP (section 80) also allows the sp stage
  static const long y0 = getenv("DIAG_LN_Y0") ? atol(getenv("DIAG_LN_Y0")) : 0;
  static const long y1 = getenv("DIAG_LN_Y1") ? atol(getenv("DIAG_LN_Y1")) : 1000000000L;
  if (yrcnt < y0 || yrcnt > y1) { return; }
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(md->output_dir) / "diag_layer_nstate.csv").string().c_str(), std::ios::app);
    fo << "yr,m,il,type,z,dz,numsl,mossthick,ts,liq,ice,sws,froot,knmoist,thawshare,rh_raw,rh_soma,rh_sompr,rh_somcr,rawc,soma,sompr,somcr,orgn,avln,"
          "netnmin,nimmob,term1_orgn_over_c,term2_micb_nimmob_decay,decay,micbnup,nmincnsoil,kdrawc,kdsoma,kdsompr,kdsomcr,ltrfcn_q_mean,ltrfcn_q_n,nextract,nextract_org,nextract_rtf,fthaw\n";
  }
  const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);
  for (int il = 0; il < nl; il++) {
    double fr = 0.0, nex = 0.0, nexo = 0.0, nexr = 0.0;
    for (int ip = 0; ip < NUM_PFT; ip++) {
      fr += cd.m_soil.frootfrac[il][ip];
      if (cd.m_veg.vegcov[ip] > 0.) { nex += bd[ip].m_soi2v.nextract[il]; nexo += bd[ip].m_soi2v.nextract_org[il]; if (vegbgc[ip].rtf_gate[il]) { nexr += bd[ip].m_soi2v.nextract[il]; } }
    }
    const double c = bdall->m_sois.rawc[il] + bdall->m_sois.soma[il] + bdall->m_sois.sompr[il] + bdall->m_sois.somcr[il];
    const double t1 = (c > 0.0) ? bdall->m_sois.orgn[il] / c : 0.0;
    const double t2 = soilbgc.calpar.micbnup * bdall->m_soi2soi.nimmob[il] * soilbgc.diag_decay();
    double qm = 0.0; const int qn = (int)bdall->prvltrfcnque[il].size();
    for (int i = 0; i < qn; i++) { qm += bdall->prvltrfcnque[il][i] / qn; }
    char b[1500];
    snprintf(b, sizeof(b), "%d,%d,%d,%d,%.5f,%.5f,%d,%.5f,%.5f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.9g,%.9g,%.9g,%.6g\n",
             yrcnt, currmind, il, cd.m_soil.type[il], cd.m_soil.z[il], cd.m_soil.dz[il], cd.m_soil.numsl, cd.m_soil.mossthick,
             edall->m_sois.ts[il], edall->m_sois.liq[il], edall->m_sois.ice[il], edall->m_soid.sws[il], fr, bdall->m_soid.knmoist[il],
             soilbgc.tfd_thawshare[il], bdall->m_soi2a.rhrawc[il], bdall->m_soi2a.rhsoma[il], bdall->m_soi2a.rhsompr[il], bdall->m_soi2a.rhsomcr[il],
             bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il], bdall->m_sois.orgn[il], bdall->m_sois.avln[il],
             bdall->m_soi2soi.netnmin[il], bdall->m_soi2soi.nimmob[il], t1, t2, soilbgc.diag_decay(), soilbgc.calpar.micbnup, soilbgc.bgcpar.nmincnsoil,
             soilbgc.bgcpar.kdrawc[il], soilbgc.bgcpar.kdsoma[il], soilbgc.bgcpar.kdsompr[il], soilbgc.bgcpar.kdsomcr[il], qm, qn, nex, nexo, nexr, Soil_Bgc::thawFraction(edall->m_sois.frozenfrac[il], edall->m_sois.ts[il]));
    fo << b;
  }
  fo.flush();
}

// SBDIAG (section 96): monthly n_sink_budget ORGN fallback (see include/SinkBudgetDiag.h). Output only (model_settings.sink_budget_diag 1).
void sbdiagWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage) {
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(co.md->output_dir) / "sink_budget_fallback.csv").string().c_str(), std::ios::app);
    fo << "stage,yr,m,rx_col,d2_col";
    for (int l = 0; l < sbdiag::NW; l++) { fo << ",rx_L" << l; }
    for (int l = 0; l < sbdiag::NW; l++) { fo << ",d2_L" << l; }
    fo << ",blackhole\n";
  }
  char b[64];
  fo << stage.substr(0, 2) << "," << yrcnt << "," << currmind;
  snprintf(b, sizeof(b), ",%.9g,%.9g", sbdiag::col(0), sbdiag::col(1)); fo << b;
  for (int q = 0; q < 2; q++) { for (int l = 0; l < sbdiag::NW; l++) { snprintf(b, sizeof(b), ",%.9g", sbdiag::last[q][l]); fo << b; } }
  fo << "," << sbdiag::last_blackhole << "\n"; fo.flush();
}
