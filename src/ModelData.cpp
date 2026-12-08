#include <exception>
#include <iostream>
#include <cstdlib>
#include <json/value.h>
#include <boost/filesystem.hpp>
#include "../include/ModelData.h"
#include "../include/RhmoistfrozenOverride.h"
#include "../include/DailyCSplit.h"
#include "../include/BagEq.h"   // BAGEQ (section 80)
#include "../include/WinterNmin.h"   // WINTERN (section 83)
#include "../include/RescaleMode.h"   // RESC (section 85)
#include "../include/FnlossSplit.h"
#include "../include/AvlnPerc.h"
#include "../include/AvlnPool.h"
#include "../include/SinkBudget.h"
#include "../include/SinkBudgetDiag.h"
#include "../include/SinkBudget2.h"
#include "../include/FrozenGate98.h"
#include "../include/FrozenRel100.h"
#include "../include/B2Warm101.h"
#include "../include/Restart102.h"
#include "../include/Restart104.h"   // S104 F4 restart_bgc_queue (parsed here since section 116)
#include "../include/Restart105.h"   // S105 F5 restart_growingttime (parsed here since section 116)
#include "../include/Restart107.h"   // S107 restart_debug_log (parsed here since section 116)
#include "../include/Restart109.h"   // S108/S109 d2m_transfer_cn* (includes Restart108.h; parsed here since section 117)
#include "../include/Restart110.h"   // S110 org_reinit_cn* (parsed here since section 117)
#include "../include/NLeachSplit.h"
#include "../include/timeconst.h"

#include "../include/TEMLogger.h"
#include "../include/TEMUtilityFunctions.h"
#include <cmath>

extern src::severity_logger< severity_level > glg;


/** Returns a string with first colum r justified and
 * of with 'w'. Can be used to build tables likle this:
 *
 *       somestr: 0
 *       somestr: 0
 *       somestr: 0
 *
 *  with a newline, for use in a table.
 */
std::string table_row(int w, std::string d, bool v) {
  std::stringstream s;
  s << std::setw(w) << std::setfill(' ') << d << ": " << v << "\n";
  return s.str();
}

ModelData::~ModelData() {}

ModelData::ModelData(Json::Value controldata):force_cmt(-1) {

  BOOST_LOG_SEV(glg, debug) << "Creating a ModelData. New style constructor with injected controldata...";

  //General config settings
  run_name = controldata["general"]["output_global_attributes"]["run_name"].asString();
  run_description = controldata["general"]["output_global_attributes"]["description"].asString();

  //Config Stage Settings  
//  std::string stgstr(controldata["stage_settings"]["run_stage"].asString());

  inter_stage_pause = controldata["stage_settings"]["inter_stage_pause"].asBool();
  tr_yrs = controldata["stage_settings"]["tr_yrs"].asInt();
  sc_yrs = controldata["stage_settings"]["sc_yrs"].asInt();

  //PR stage module settings
  pr_env = controldata["stage_settings"]["pr"]["env"].asBool();
  pr_bgc = controldata["stage_settings"]["pr"]["bgc"].asBool();
  pr_nfeed = controldata["stage_settings"]["pr"]["nfeed"].asBool();
  pr_avln = controldata["stage_settings"]["pr"]["avlnflg"].asBool();
  pr_baseline = controldata["stage_settings"]["pr"]["baseline"].asBool();
  pr_dsb = controldata["stage_settings"]["pr"]["dsb"].asBool();
  pr_dsl = controldata["stage_settings"]["pr"]["dsl"].asBool();
  pr_dyn_lai = controldata["stage_settings"]["pr"]["dyn_lai"].asBool();
  //EQ stage module settings
  eq_env = controldata["stage_settings"]["eq"]["env"].asBool();
  eq_bgc = controldata["stage_settings"]["eq"]["bgc"].asBool();
  eq_nfeed = controldata["stage_settings"]["eq"]["nfeed"].asBool();
  eq_avln = controldata["stage_settings"]["eq"]["avlnflg"].asBool();
  eq_baseline = controldata["stage_settings"]["eq"]["baseline"].asBool();
  eq_dsb = controldata["stage_settings"]["eq"]["dsb"].asBool();
  eq_dsl = controldata["stage_settings"]["eq"]["dsl"].asBool();
  eq_dyn_lai = controldata["stage_settings"]["eq"]["dyn_lai"].asBool();
  //SP stage module settings
  sp_env = controldata["stage_settings"]["sp"]["env"].asBool();
  sp_bgc = controldata["stage_settings"]["sp"]["bgc"].asBool();
  sp_nfeed = controldata["stage_settings"]["sp"]["nfeed"].asBool();
  sp_avln = controldata["stage_settings"]["sp"]["avlnflg"].asBool();
  sp_baseline = controldata["stage_settings"]["sp"]["baseline"].asBool();
  sp_dsb = controldata["stage_settings"]["sp"]["dsb"].asBool();
  sp_dsl = controldata["stage_settings"]["sp"]["dsl"].asBool();
  sp_dyn_lai = controldata["stage_settings"]["sp"]["dyn_lai"].asBool();
  //TR stage module settings
  tr_env = controldata["stage_settings"]["tr"]["env"].asBool();
  tr_bgc = controldata["stage_settings"]["tr"]["bgc"].asBool();
  tr_nfeed = controldata["stage_settings"]["tr"]["nfeed"].asBool();
  tr_avln = controldata["stage_settings"]["tr"]["avlnflg"].asBool();
  tr_baseline = controldata["stage_settings"]["tr"]["baseline"].asBool();
  tr_dsb = controldata["stage_settings"]["tr"]["dsb"].asBool();
  tr_dsl = controldata["stage_settings"]["tr"]["dsl"].asBool();
  tr_dyn_lai = controldata["stage_settings"]["tr"]["dyn_lai"].asBool();
  //SC stage module settings
  sc_env = controldata["stage_settings"]["sc"]["env"].asBool();
  sc_bgc = controldata["stage_settings"]["sc"]["bgc"].asBool();
  sc_nfeed = controldata["stage_settings"]["sc"]["nfeed"].asBool();
  sc_avln = controldata["stage_settings"]["sc"]["avlnflg"].asBool();
  sc_baseline = controldata["stage_settings"]["sc"]["baseline"].asBool();
  sc_dsb = controldata["stage_settings"]["sc"]["dsb"].asBool();
  sc_dsl = controldata["stage_settings"]["sc"]["dsl"].asBool();
  sc_dyn_lai = controldata["stage_settings"]["sc"]["dyn_lai"].asBool();

  //Config IO Settings
  parameter_dir     = controldata["IO"]["parameter_dir"].asString();
  hist_climate_file = controldata["IO"]["hist_climate_file"].asString();
  proj_climate_file = controldata["IO"]["proj_climate_file"].asString();
  veg_class_file    = controldata["IO"]["veg_class_file"].asString();
  fri_fire_file     = controldata["IO"]["fri_fire_file"].asString();
  hist_exp_fire_file= controldata["IO"]["hist_exp_fire_file"].asString();
  proj_exp_fire_file= controldata["IO"]["proj_exp_fire_file"].asString();
  topo_file         = controldata["IO"]["topo_file"].asString();
  drainage_file     = controldata["IO"]["drainage_file"].asString();
  soil_texture_file = controldata["IO"]["soil_texture_file"].asString();
  co2_file          = controldata["IO"]["co2_file"].asString();
  proj_co2_file     = controldata["IO"]["proj_co2_file"].asString();
  ch4_file          = controldata["IO"]["ch4_file"].asString();
  proj_ch4_file     = controldata["IO"]["proj_ch4_file"].asString();
  runmask_file      = controldata["IO"]["runmask_file"].asString();
  fire_fuel_model_file = controldata["IO"]["fire_fuel_model_file"].asString();//FW_MOD
  fire_fosberg_a_file  = controldata["IO"]["fire_fosberg_a_file"].asString();//FW_MOD
  fire_fosberg_b_file  = controldata["IO"]["fire_fosberg_b_file"].asString();//FW_MOD
  fire_fosberg_c_file  = controldata["IO"]["fire_fosberg_c_file"].asString();//FW_MOD
  fire_fosberg_d_file  = controldata["IO"]["fire_fosberg_d_file"].asString();//FW_MOD
  output_dir        = controldata["IO"]["output_dir"].asString();
  restart_from      = controldata["IO"]["restart_from"].asString();
  output_spec_file  = controldata["IO"]["output_spec_file"].asString();
  output_monthly    = controldata["IO"]["output_monthly"].asInt();
  nc_eq             = controldata["IO"]["output_nc_eq"].asBool();
  nc_sp             = controldata["IO"]["output_nc_sp"].asBool();
  nc_tr             = controldata["IO"]["output_nc_tr"].asBool();
  nc_sc             = controldata["IO"]["output_nc_sc"].asBool();
  output_interval   = controldata["IO"]["output_interval"].asInt();

  //Config Calibration IO Settings
  pid_tag           = controldata["calibration-IO"]["pid_tag"].asString();
  caldata_tree_loc  = controldata["calibration-IO"]["caldata_tree_loc"].asString();

  cell_timelimit = controldata["model_settings"]["cell_timelimit"].asInt();
  dynamic_LAI       = controldata["model_settings"]["dynamic_lai"].asInt(); // checked in Cohort::updateMonthly_DIMVeg
  baseline_start = controldata["model_settings"]["baseline_start"].asInt();
  baseline_end   = controldata["model_settings"]["baseline_end"].asInt();
  // wetland block (phase 3), parsed below after the IO keys; see ModelData.h

  // Opt-in daily climate mode. Absent/empty key keeps original monthly
  // behavior. Any value other than "monthly" or "daily" is a hard error.
  climate_timestep = controldata["model_settings"]["climate_timestep"].asString();
  frozen_infil_eice = controldata["model_settings"].get("frozen_infil_eice", -1.0).asDouble();
  kersten_form = controldata["model_settings"].get("kersten_form", 0).asInt();
  soil_evap_beta = controldata["model_settings"].get("soil_evap_beta", 0).asInt();
  // Option 1 (v5h), defaults = off / CLASS organic values
  org_tc_scheme = controldata["model_settings"].get("org_tc_scheme", 0).asInt();
  org_tc_kunf   = controldata["model_settings"].get("org_tc_kunf", 0.6).asDouble();
  org_tc_kfrz   = controldata["model_settings"].get("org_tc_kfrz", 0.25).asDouble();
  org_tc_dry    = controldata["model_settings"].get("org_tc_dry", -1.0).asDouble();
  org_tc_thre_f = controldata["model_settings"].get("org_tc_thre_f", 0.275).asDouble();
  org_tc_thre_h = controldata["model_settings"].get("org_tc_thre_h", 0.62).asDouble();
  org_tc_depth  = controldata["model_settings"].get("org_tc_depth", 10.0).asDouble();
  // Option 2 (v5h), default rate 0 = off
  org_drain_rate   = controldata["model_settings"].get("org_drain_rate", 0.0).asDouble();
  org_drain_thre_f = controldata["model_settings"].get("org_drain_thre_f", 0.275).asDouble();
  org_drain_thre_h = controldata["model_settings"].get("org_drain_thre_h", 0.62).asDouble();
  org_drain_depth  = controldata["model_settings"].get("org_drain_depth", 0.3).asDouble();
  // Option 3 (v5h), defaults = legacy
  mineral_tcsolid    = controldata["model_settings"].get("mineral_tcsolid", -1.0).asDouble();
  mineral_vhcsolid   = controldata["model_settings"].get("mineral_vhcsolid", -1.0).asDouble();
  mineral_tcdry_form = controldata["model_settings"].get("mineral_tcdry_form", 0).asInt();
  // Fix (a) (v5i), default 0 = off (legacy)
  vp_hpa_fix = controldata["model_settings"].get("vp_hpa_fix", 0).asInt();
  // Fix (b) (v5i), default 0 = off (legacy)
  nfactor_sameday = controldata["model_settings"].get("nfactor_sameday", 0).asInt();
  // Fix (c) (v5j), default 0 = off (legacy)
  nonvasc_trans_withdraw = controldata["model_settings"].get("nonvasc_trans_withdraw", 0).asInt();
  // Fixes B1-B4 (v5k), default 0 = off (legacy)
  svp_ice_fix        = controldata["model_settings"].get("svp_ice_fix", 0).asInt();
  richards_infil_fix = controldata["model_settings"].get("richards_infil_fix", 0).asInt();
  {
    Json::Value v = controldata["model_settings"].get("richards_dt_fix", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.richards_dt_fix must be 0 (legacy, default) or 1 (recompute dt_dz on Richards substep rejection)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_dt_fix = v.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("richards_mass_guard", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.richards_mass_guard must be 0 (legacy, default) or 1 (reject a Richards day whose column liquid does not close)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_mass_guard = v.asInt();
    Json::Value t = controldata["model_settings"].get("richards_mass_tol_mm", 1.0);
    if (!t.isNumeric() || t.isBool() || !(t.asDouble() > 0.0)) {
      std::cerr << "FATAL: model_settings.richards_mass_tol_mm must be a number > 0 (default 1.0 mm)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_mass_tol_mm = t.asDouble();
    Json::Value sd = controldata["model_settings"].get("richards_sat_deriv_fix", 0);
    if (!bnf::valid_int(sd, 0, 1)) {
      std::cerr << "FATAL: model_settings.richards_sat_deriv_fix must be 0 (legacy, default) or 1 (d hk/d theta = 0 at the s1 = 1 clamp)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_sat_deriv_fix = sd.asInt();
    Json::Value kh = controldata["model_settings"].get("richards_ksat_harmonic", 0);
    if (!bnf::valid_int(kh, 0, 1)) {
      std::cerr << "FATAL: model_settings.richards_ksat_harmonic must be 0 (legacy, default: upper-layer ksat) or 1 (thickness-weighted harmonic interface ksat)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_ksat_harmonic = kh.asInt();
    Json::Value ld = controldata["model_settings"].get("richards_lowsat_deriv_fix", 0);
    if (!bnf::valid_int(ld, 0, 1)) {
      std::cerr << "FATAL: model_settings.richards_lowsat_deriv_fix must be 0 (legacy, default) or 1 (d hk/d theta_lower = 0 when the lower layer is saturated)" << std::endl;
      exit(EXIT_FAILURE);
    }
    richards_lowsat_deriv_fix = ld.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("eq_nunlim_years", 0);
    if (!bnf::valid_int(v, 0, 100000)) {
      std::cerr << "FATAL: model_settings.eq_nunlim_years must be an integer 0 (legacy, default) .. 100000 (first K eq years with nfeed off)" << std::endl;
      exit(EXIT_FAILURE);
    }
    eq_nunlim_years = v.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("frozen_layer_liq_cap", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.frozen_layer_liq_cap must be 0 (legacy, default) or 1 (liquid in partly frozen layers limited to the pore space left by ice)" << std::endl;
      exit(EXIT_FAILURE);
    }
    frozen_layer_liq_cap = v.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("snow_scheme", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.snow_scheme must be 0 (legacy, default) or 1 (Schaefer et al. 2009 snow classes)" << std::endl;
      exit(EXIT_FAILURE);
    }
    snow_scheme = v.asInt();
    snow_class_file = controldata["model_settings"].get("snow_class_file", "").asString();
    snow_class_override = controldata["model_settings"].get("snow_class_override", "").asString();
    snow_class_wind = controldata["model_settings"].get("snow_class_wind", -1.0).asDouble();
    snow_diag = controldata["model_settings"].get("snow_diag", 0).asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("snow_empty_cleanup", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.snow_empty_cleanup must be 0 (legacy, default) or 1 (remove emptied snow layers daily)" << std::endl;
      exit(EXIT_FAILURE);
    }
    snow_empty_cleanup = v.asInt();
  }
  {
    // wetland (regional_wetland_deepc merge, phase 3): see ModelData.h. Default OFF.
    const Json::Value& ms = controldata["model_settings"];
    auto bad = [](const std::string& m) {
      std::cerr << "FATAL: model_settings.wetland: " << m << std::endl;
      exit(EXIT_FAILURE);
    };
    auto flag = [&bad](const Json::Value& v, const std::string& k, bool dflt) -> bool {
      if (v.isNull()) { return dflt; }
      if (v.isBool()) { return v.asBool(); }
      if (bnf::valid_int(v, 0, 1)) { return v.asInt() == 1; }
      bad(k + " must be true/false (or 0/1)");
      return dflt;
    };
    wetland_enabled = false; wetland_ch4 = true; wetland_runon = false; wetland_groundwater = false;
    { const int wc[] = {6, 31, 32, 55, 61, 75, 92, 93}; wetland_cmts.assign(wc, wc + 8); }
    interception_scheme = 0; wetland_diag = 0; runon_energy_mode = 0; ch4_conserve = 0; ch4_daily = 0; reco_ch4ox_output = 0; keep_expelled_water = 0;
    const bool has_block = ms.isMember("wetland");
    const bool has_flat = ms.isMember("ch4") || ms.isMember("run-on") || ms.isMember("groundwater");
    if (has_flat) {
      std::cerr << "WARNING: model_settings.ch4 / run-on / groundwater are deprecated; use the "
                << "model_settings.wetland block" << (has_block ? " (flat keys ignored: wetland block present)" : "")
                << std::endl;
    }
    if (has_block) {
      const Json::Value& w = ms["wetland"];
      if (!w.isObject()) { bad("must be an object"); }
      const char* known[] = {"enabled", "ch4", "run_on", "groundwater", "cmts", "interception_scheme", "diag", "runon_energy_mode", "ch4_conserve", "ch4_daily", "reco_ch4ox_output", "keep_expelled_water"};
      std::vector<std::string> keys = w.getMemberNames();
      for (size_t i = 0; i < keys.size(); i++) {
        bool ok = false;
        for (size_t j = 0; j < sizeof(known) / sizeof(known[0]); j++) { if (keys[i] == known[j]) { ok = true; } }
        if (!ok) { bad("unknown key '" + keys[i] + "'"); }
      }
      wetland_enabled     = flag(w["enabled"], "enabled", false);
      wetland_ch4         = flag(w["ch4"], "ch4", true);
      wetland_runon       = flag(w["run_on"], "run_on", false);
      wetland_groundwater = flag(w["groundwater"], "groundwater", false);
      if (w.isMember("cmts")) {
        const Json::Value& c = w["cmts"];
        if (!c.isArray()) { bad("cmts must be an array of CMT numbers"); }
        wetland_cmts.clear();
        for (Json::ArrayIndex i = 0; i < c.size(); i++) {
          if (!bnf::valid_int(c[i], 0, 99)) { bad("cmts entries must be integers 0-99"); }
          wetland_cmts.push_back(c[i].asInt());
        }
      }
      Json::Value is = w.get("interception_scheme", 0);
      if (!bnf::valid_int(is, 0, 1)) { bad("interception_scheme must be 0 (legacy, default) or 1 (upstream CLM5-style)"); }
      interception_scheme = is.asInt();
      Json::Value dg = w.get("diag", 0);
      if (!bnf::valid_int(dg, 0, 1)) { bad("diag must be 0 (default) or 1"); }
      wetland_diag = dg.asInt();
      Json::Value re = w.get("runon_energy_mode", 0);
      if (!bnf::valid_int(re, 0, 2)) { bad("runon_energy_mode must be 0 (default, legacy), 1 (energy, no self-recycling) or 2 (energy, upstream recycling kept)"); }
      runon_energy_mode = re.asInt();
      Json::Value cc = w.get("ch4_conserve", 0);
      if (!bnf::valid_int(cc, 0, 1)) { bad("ch4_conserve must be 0 (default, legacy) or 1"); }
      ch4_conserve = cc.asInt();
      Json::Value cd = w.get("ch4_daily", 0);
      if (!bnf::valid_int(cd, 0, 1)) { bad("ch4_daily must be 0 (default, monthly snapshot) or 1"); }
      ch4_daily = cd.asInt();
      Json::Value ro = w.get("reco_ch4ox_output", 0);
      if (!bnf::valid_int(ro, 0, 2)) { bad("reco_ch4ox_output must be 0 (default, legacy), 1 (CH4 oxidation CO2 in RH/RECO/NEE) or 2 (also CH4 efflux)"); }
      reco_ch4ox_output = ro.asInt();
      Json::Value kx = w.get("keep_expelled_water", 0);
      if (!bnf::valid_int(kx, 0, 1)) { bad("keep_expelled_water must be 0 (default, legacy: expelled water drains) or 1 (kept in poorly drained cells)"); }
      keep_expelled_water = kx.asInt();
    } else if (has_flat) {
      wetland_ch4         = flag(ms["ch4"], "ch4", false);
      wetland_runon       = flag(ms["run-on"], "run-on", false);
      wetland_groundwater = flag(ms["groundwater"], "groundwater", false);
      wetland_enabled     = wetland_ch4 || wetland_runon || wetland_groundwater;
    }
    if (wetland_enabled && wetland_ch4 && controldata["IO"]["ch4_file"].asString().empty()) {
      bad("enabled with ch4 needs IO.ch4_file (and IO.proj_ch4_file for the scenario stage)");
    }
    Json::Value ec = ms.get("eq_co2_mode", 0);
    if (!bnf::valid_int(ec, 0, 1)) {
      std::cerr << "FATAL: model_settings.eq_co2_mode must be 0 (first co2 value, default) or 1 (baseline-mean co2)" << std::endl;
      exit(EXIT_FAILURE);
    }
    eq_co2_mode = ec.asInt();
    ch4_module          = wetland_enabled && wetland_ch4;
    runon_enabled       = wetland_enabled && wetland_runon;
    groundwater_enabled = wetland_enabled && wetland_groundwater;
  }
  stefan_fronts_fix  = controldata["model_settings"].get("stefan_fronts_fix", 0).asInt();
  // m2d: mean-preserving monthly->daily forcing (Killworth 1996), port of 5f387b4c; default off
  {
    Json::Value v = controldata["model_settings"].get("monthly2daily_mean_preserving", false);
    if (!(v.isBool() || bnf::valid_int(v, 0, 1))) {
      std::cerr << "FATAL: model_settings.monthly2daily_mean_preserving must be false/0 (legacy interpolation, default) or true/1 (mean-preserving)" << std::endl;
      exit(EXIT_FAILURE);
    }
    m2d_mean_preserving = v.asBool();
  }
  snow_albedo_fix    = controldata["model_settings"].get("snow_albedo_fix", 0).asInt();
  // Fix C1 (v5k), default 0 = off (legacy)
  soil_nmin_tol_fix  = controldata["model_settings"].get("soil_nmin_tol_fix", 0).asInt();
  if (soil_nmin_tol_fix < 0 || soil_nmin_tol_fix > 1) {
    std::cerr << "FATAL: model_settings soil_nmin_tol_fix must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  // Fix L1 (v5m), default 0 = off (legacy). Refs (L1): see Integrator.h.
  n_safetynet_conserve = controldata["model_settings"].get("n_safetynet_conserve", 0).asInt();
  if (n_safetynet_conserve < 0 || n_safetynet_conserve > 2) {
    std::cerr << "FATAL: model_settings n_safetynet_conserve must be 0, 1 or 2" << std::endl;
    exit(EXIT_FAILURE);
  }
  // veg_rm_n_release (section 50), default 0 = off (legacy). See ModelData.h / Vegetation_Bgc.h.
  veg_rm_n_release = controldata["model_settings"].get("veg_rm_n_release", 0).asInt();
  if (veg_rm_n_release < 0 || veg_rm_n_release > 1) {
    std::cerr << "FATAL: model_settings veg_rm_n_release must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  // n_cut_cn_neutral (section 52), default 0 = off (legacy). See ModelData.h / Vegetation_Bgc.h.
  n_cut_cn_neutral = controldata["model_settings"].get("n_cut_cn_neutral", 0).asInt();
  if (n_cut_cn_neutral < 0 || n_cut_cn_neutral > 1) {
    std::cerr << "FATAL: model_settings n_cut_cn_neutral must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  // v5n (G1, G2, diagnostics), default 0 = off (legacy). Refs: see Soil_Bgc.h / Integrator.h.
  n_extract_limiter = controldata["model_settings"].get("n_extract_limiter", 0).asInt();
  n_extract_tau     = controldata["model_settings"].get("n_extract_tau", 0.2).asDouble();
  soil_giveup_retry = controldata["model_settings"].get("soil_giveup_retry", 0).asInt();
  soil_giveup_diag  = controldata["model_settings"].get("soil_giveup_diag", 0).asInt();
  {  // DIAGP0 (section 69): output-only per-layer N-state diagnostic
    Json::Value dl = controldata["model_settings"].get("diag_layer_nstate", 0);
    if (!bnf::valid_int(dl, 0, 1)) {
      std::cerr << "FATAL: model_settings.diag_layer_nstate must be 0 (off) or 1 (per-layer N-state CSV, output only)" << std::endl;
      exit(EXIT_FAILURE);
    }
    diag_layer_nstate = dl.asInt();
  }
  {  // BAGEQ (section 80): output-only per-layer gross / immobilisation / net N mineralisation CSV (<output_dir>/bageq_layer.csv), default off
    Json::Value bq = controldata["model_settings"].get("bageq_diag", 0);
    if (!bnf::valid_int(bq, 0, 1)) {
      std::cerr << "FATAL: model_settings.bageq_diag must be 0 (off) or 1 (per-layer bag-equivalent N mineralisation CSV, output only)" << std::endl;
      exit(EXIT_FAILURE);
    }
    bageq::on = bq.asInt();
  }
  // NEXTRACT (c): n_uptake_shared_cap, 0 = off (legacy, default). Refs: see NUptakeShare.h.
  n_uptake_shared_cap = controldata["model_settings"].get("n_uptake_shared_cap", 0).asInt();
  if (n_uptake_shared_cap < 0 || n_uptake_shared_cap > 3) {   // NSTARVE: 3
    std::cerr << "FATAL: model_settings n_uptake_shared_cap must be 0 (legacy), 1 (v1 claim-based shared budget) 2 (v2 post-hoc per-layer scaling of actual uptake) or 3 (v2 + bounded debit and N debt, NSTARVE)" << std::endl;
    exit(EXIT_FAILURE);
  }
  // NORG: n_org_uptake (0 = off, default) and n_org_param_file. Refs: see NOrgUptake.h.
  n_org_uptake = controldata["model_settings"].get("n_org_uptake", 0).asInt();
  n_org_param_file = controldata["model_settings"].get("n_org_param_file", "").asString();
  if (n_org_uptake < 0 || n_org_uptake > 1) {
    std::cerr << "FATAL: model_settings n_org_uptake must be 0 (off) or 1 (organic-N uptake, NORG)" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (n_org_uptake == 1) {
    if (n_uptake_shared_cap != 3) {
      std::cerr << "FATAL: model_settings n_org_uptake 1 requires n_uptake_shared_cap 3 (NSTARVE)" << std::endl;
      exit(EXIT_FAILURE);
    }
    if (n_extract_limiter != 0) {
      std::cerr << "FATAL: model_settings n_org_uptake 1 cannot be combined with n_extract_limiter 1 (bulk-ORGN draw)" << std::endl;
      exit(EXIT_FAILURE);
    }
    if (n_org_param_file.empty()) {
      std::cerr << "FATAL: model_settings n_org_uptake 1 requires n_org_param_file" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  n_netnmin_rescale_guard = controldata["model_settings"].get("n_netnmin_rescale_guard", 0).asInt(); // Fix G3
  if (n_netnmin_rescale_guard < 0 || n_netnmin_rescale_guard > 1) {
    std::cerr << "FATAL: model_settings n_netnmin_rescale_guard must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (n_extract_limiter < 0 || n_extract_limiter > 1 || soil_giveup_retry < 0 || soil_giveup_retry > 1
      || soil_giveup_diag < 0 || soil_giveup_diag > 1) {
    std::cerr << "FATAL: model_settings n_extract_limiter, soil_giveup_retry and soil_giveup_diag must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (!(n_extract_tau > 0.0 && n_extract_tau <= 1.0)) {
    std::cerr << "FATAL: model_settings n_extract_tau must be in (0, 1] (month fraction)" << std::endl;
    exit(EXIT_FAILURE);
  }
  // v5o: N1-N3 fixes ON by default (2/1/1); legacy = explicit 0 (bit-identical to v5n).
  // Refs (v5o defaults N1-N3 on): no published source for the fixes (code bugs, see Soil_Bgc.h / Vegetation_Bgc.h);
  // a closed TEM N cycle (no unbooked N sources/sinks): McGuire et al. 1992, doi:10.1029/92GB00219; Raich et al. 1991,
  // doi:10.2307/1941899. Legacy values (0/0/0) stay selectable and reproduce v5n bit-for-bit. See docs/daily-mode-REFERENCES.md.
  n_rootless_fix     = controldata["model_settings"].get("n_rootless_fix", 2).asInt(); // Fix N1 (v5k), default 2 since v5o
  n_som_move_fix     = controldata["model_settings"].get("n_som_move_fix", 1).asInt();     // Fix N2 (v5k), default 1 since v5o
  n_nonvasc_extract  = controldata["model_settings"].get("n_nonvasc_extract", 1).asInt();  // Fix N3 (v5k), default 1 since v5o
  if (n_som_move_fix < 0 || n_som_move_fix > 1 || n_nonvasc_extract < 0 || n_nonvasc_extract > 1) {
    std::cerr << "FATAL: model_settings n_som_move_fix and n_nonvasc_extract must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (n_rootless_fix < 0 || n_rootless_fix > 2) {
    std::cerr << "FATAL: model_settings.n_rootless_fix must be 0, 1 or 2" << std::endl;
    exit(EXIT_FAILURE);
  }
  // v5p: daily_c_split (output only), default 0; only the numbers 0 and 1 are valid.
  // Refs: see DailyCSplit.h / ModelData.h.
  {
    Json::Value dcs = controldata["model_settings"].get("daily_c_split", 0);
    if (!dcsplit::valid_switch(dcs)) {
      std::cerr << "FATAL: model_settings.daily_c_split must be 0 or 1" << std::endl;
      exit(EXIT_FAILURE);
    }
    daily_c_split = dcs.asInt();
  }
  // v5q: biological N fixation (bnf_scheme 0 = off, default). Refs: see Bnf.h.
  {
    std::string err = bnf::parse(controldata["model_settings"], n_rootless_fix, bnf);
    if (!err.empty()) {
      std::cerr << err << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // v5q-ndrain: n_leach_fix (0 = legacy, default; 1 = pools lose exactly NLOST). Refs: see Soil_Bgc.h.
  {
    Json::Value nl = controldata["model_settings"].get("n_leach_fix", 0);
    if (!bnf::valid_int(nl, 0, 1)) {
      std::cerr << "FATAL: model_settings.n_leach_fix must be 0 (legacy) or 1 (leaching removed = NLOST)" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_leach_fix = nl.asInt();
  }
  // v5q-negpool: soil_negpool_fix (0 = legacy, default). Refs: see Integrator.h.
  {
    Json::Value np = controldata["model_settings"].get("soil_negpool_fix", 0);
    if (!bnf::valid_int(np, 0, 1)) {
      std::cerr << "FATAL: model_settings.soil_negpool_fix must be 0 (legacy) or 1 (no negative soil N pools)" << std::endl;
      exit(EXIT_FAILURE);
    }
    soil_negpool_fix = np.asInt();
  }
  // v5q-d2m-gate: d2m_transfer_gate (0 = legacy, default). Refs: see Soil_Bgc.h.
  {
    Json::Value dg = controldata["model_settings"].get("d2m_transfer_gate", 0);
    if (!frzrh::validGate(dg)) {   // S98: 3 = gate-1 receivers with the full gate-0 donor amount
      std::cerr << "FATAL: model_settings.d2m_transfer_gate must be 0 (legacy), 1 (thaw-gated), 2 (off) or 3 (thaw-gated receivers, full donor amount)" << std::endl;
      exit(EXIT_FAILURE);
    }
    d2m_transfer_gate = dg.asInt();
  }
  // wetland_deep_C phase 2: deep_carbon (1 = deep-C burial scheme; 0 = legacy, binary default since prod/deepc-default-off). See Soil_Bgc.h.
  {
    Json::Value dc = controldata["model_settings"].get("deep_carbon", 0);
    if (!bnf::valid_int(dc, 0, 1)) {
      std::cerr << "FATAL: model_settings.deep_carbon must be 0 (legacy v5q burial, default) or 1 (deep soil C burial scheme)" << std::endl;
      exit(EXIT_FAILURE);
    }
    deep_carbon = dc.asInt();
  }
  // rhmoistfrozen_override (absent/{} = none, default). See include/RhmoistfrozenOverride.h.
  {
    std::string err;
    if (!rmfo::parse(controldata["model_settings"].get("rhmoistfrozen_override", Json::Value()), rhmoistfrozen_override, err)) {
      std::cerr << "FATAL: " << err << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // moss_dyn (absent/0 = legacy static 0.01 m moss, default). See include/MossDyn.h.
  {
    std::string err = mossdyn::parse(controldata["model_settings"], moss);
    if (!err.empty()) {
      std::cerr << "FATAL: " << err << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // Hg tracer (absent / hg_tracer 0 = off, default; diagnostic only). See include/HgTracer.h.
  {
    std::string err = hgtr::parse(controldata["model_settings"], hg);
    if (!err.empty()) {
      std::cerr << "FATAL: " << err << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // v5q-layern-fix: layer_n_remap_fix (0 = legacy, default). Refs: see Ground.h.
  {
    Json::Value lf = controldata["model_settings"].get("layer_n_remap_fix", 0);
    if (!bnf::valid_int(lf, 0, 1)) {
      std::cerr << "FATAL: model_settings.layer_n_remap_fix must be 0 (legacy) or 1 (layer N follows C in layer split/combine)" << std::endl;
      exit(EXIT_FAILURE);
    }
    layer_n_remap_fix = lf.asInt();
  }
  // v5q-layer-bookkeep: layer_bookkeep_fix (0 = legacy, default). Refs: see Ground.h.
  {
    Json::Value bk = controldata["model_settings"].get("layer_bookkeep_fix", 0);
    if (!bnf::valid_int(bk, 0, 1)) {
      std::cerr << "FATAL: model_settings.layer_bookkeep_fix must be 0 (legacy) or 1 (dynamic soil-layer C/N bookkeeping fixes)" << std::endl;
      exit(EXIT_FAILURE);
    }
    layer_bookkeep_fix = bk.asInt();
    if (layer_bookkeep_fix == 1 && layer_n_remap_fix != 1) {
      std::cerr << "FATAL: model_settings.layer_bookkeep_fix = 1 requires layer_n_remap_fix = 1 (layer N must follow C)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // v5q-thawfrac-decomp: thawfrac_decomp (0 = legacy, default). Refs: see Soil_Bgc.h.
  {
    Json::Value tf = controldata["model_settings"].get("thawfrac_decomp", 0);
    if (!bnf::valid_int(tf, 0, 1)) {
      std::cerr << "FATAL: model_settings.thawfrac_decomp must be 0 (legacy) or 1 (decomposition modifier blended by the layer thawed fraction)" << std::endl;
      exit(EXIT_FAILURE);
    }
    thawfrac_decomp = tf.asInt();
  }
  // v5q-thawfrac-lmoist: thawfrac_moist_mode (0 = sws/f, default; 1 = layer-mean; 1 needs thawfrac_decomp = 1). Refs: see Soil_Bgc.h.
  {
    Json::Value tm = controldata["model_settings"].get("thawfrac_moist_mode", 0);
    if (!bnf::valid_int(tm, 0, 1)) {
      std::cerr << "FATAL: model_settings.thawfrac_moist_mode must be 0 (thawed-part moisture min(1, sws/f)) or 1 (layer-mean moisture)" << std::endl;
      exit(EXIT_FAILURE);
    }
    thawfrac_moist_mode = tm.asInt();
    if (thawfrac_moist_mode == 1 && thawfrac_decomp != 1) {
      std::cerr << "FATAL: model_settings.thawfrac_moist_mode = 1 requires thawfrac_decomp = 1 (it only acts in the thawed-fraction modifier)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  {  // NIMMOB_THAWSHARE (section 71): immobilisation scalar set follows the thawfrac_decomp decomposition scalars
    Json::Value nt = controldata["model_settings"].get("nimmob_thawshare", 0);
    if (!bnf::valid_int(nt, 0, 2)) {
      std::cerr << "FATAL: model_settings.nimmob_thawshare must be 0 (legacy), 1 (thawed-part moisture scalar) or 2 (nimmob x thawed share)" << std::endl;
      exit(EXIT_FAILURE);
    }
    nimmob_thawshare = nt.asInt();
    if (nimmob_thawshare != 0 && thawfrac_decomp != 1) {
      std::cerr << "FATAL: model_settings.nimmob_thawshare != 0 requires thawfrac_decomp = 1 (it uses the thawed fraction and share of that modifier)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  {  // ROOTTF (section 74): uptake access of graminoid PFTs to unrooted layers at the thaw front (default off)
    const Json::Value ms = controldata["model_settings"];
    roottf_access = 0.0; roottf_pft_mask = 6; roottf_fthaw_min = 0.05; roottf_liq_min = 1.0;
    if (ms.isMember("roottf_access")) {
      const Json::Value v = ms["roottf_access"];
      if (!v.isNumeric() || !(v.asDouble() >= 0.0 && v.asDouble() <= 1.0)) {
        std::cerr << "FATAL: model_settings.roottf_access must be a number in [0, 1] (0 = off)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_access = v.asDouble();
    }
    if (ms.isMember("roottf_pft_mask")) {
      const Json::Value v = ms["roottf_pft_mask"];
      if (!v.isInt() || v.asInt() < 0 || v.asInt() > 1023) {
        std::cerr << "FATAL: model_settings.roottf_pft_mask must be an integer bit mask in [0, 1023] (bit ip = PFT ip)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_pft_mask = v.asInt();
    }
    if (ms.isMember("roottf_fthaw_min")) {
      const Json::Value v = ms["roottf_fthaw_min"];
      if (!v.isNumeric() || !(v.asDouble() > 0.0 && v.asDouble() <= 1.0)) {
        std::cerr << "FATAL: model_settings.roottf_fthaw_min must be a number in (0, 1]" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_fthaw_min = v.asDouble();
    }
    if (ms.isMember("roottf_liq_min")) {
      const Json::Value v = ms["roottf_liq_min"];
      if (!v.isNumeric() || !(v.asDouble() >= 0.0)) {
        std::cerr << "FATAL: model_settings.roottf_liq_min must be a number >= 0 (kg m-2)" << std::endl; exit(EXIT_FAILURE);
      }
      roottf_liq_min = v.asDouble();
    }
    if (roottf_access > 0.0 && n_rootless_fix != 2) {
      std::cerr << "FATAL: model_settings.roottf_access > 0 requires n_rootless_fix 2 (a rootless layer must accept the extraction)" << std::endl; exit(EXIT_FAILURE);
    }
  }
  // v5q-rh-frozen: rh_frozen_mode (0 = legacy, default; 1 = unfrozen-water frozen-part RH above the
  // permafrost table; 1 needs thawfrac_decomp = 1). Refs: see Soil_Bgc.h.
  {
    Json::Value rf = controldata["model_settings"].get("rh_frozen_mode", 0);
    if (!bnf::valid_int(rf, 0, 1)) {
      std::cerr << "FATAL: model_settings.rh_frozen_mode must be 0 (legacy frozen-part rate) or 1 (unfrozen-water frozen-part rate above the permafrost table, Schaefer & Jafarov 2016)" << std::endl;
      exit(EXIT_FAILURE);
    }
    rh_frozen_mode = rf.asInt();
    if (rh_frozen_mode == 1 && thawfrac_decomp != 1) {
      std::cerr << "FATAL: model_settings.rh_frozen_mode = 1 requires thawfrac_decomp = 1 (it only acts in the frozen part of the thawed-fraction modifier)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  {  // WINTERN (section 83): winter_nmin / winter_nimmob_mode (0 = off, default), see include/WinterNmin.h
    const std::string werr = winn::parse(controldata["model_settings"], thawfrac_decomp, nimmob_thawshare, winn::mode, winn::nimmob_mode);
    if (!werr.empty()) { std::cerr << werr << std::endl; exit(EXIT_FAILURE); }
  }
  {  // RESC (section 85): n_rescale_mode (0 = legacy column-wide rescale, default; 1 = per-layer own-AVLN immobilisation limit), see include/RescaleMode.h
    const std::string rerr = resc::parse(controldata["model_settings"], resc::mode);
    if (!rerr.empty()) { std::cerr << rerr << std::endl; exit(EXIT_FAILURE); }
  }
  {  // FNSPLIT / AVLNPERC / AVLNPOOL (section 90): default 1.0 / off / off; see include/FnlossSplit.h, AvlnPerc.h, AvlnPool.h
    std::string err = fnls::parse(controldata["model_settings"], fnls::over, fnls::drain);
    if (err.empty()) { err = avlnperc::parse(controldata["model_settings"], avlnperc::mode, avlnperc::r, avlnperc::qmode, avlnperc::maxdepth); }
    if (err.empty()) { err = avlnpool::parse(controldata["model_settings"], resc::mode, avlnpool::mode, avlnpool::maxdepth); }
    if (err.empty()) {   // SINKBUD (section 94); SINKBUD2 (section 97): value 2 parsed by sinkbud2::parseMode, 0/1 by the unchanged sinkbud::parse
      const Json::Value nsbv = controldata["model_settings"].get("n_sink_budget", 0);
      if (sinkbud2::vint(nsbv, 2, 2)) { err = sinkbud2::parseMode(controldata["model_settings"], avlnperc::mode, avlnpool::mode, n_uptake_shared_cap, sinkbud::mode); }
      else { err = sinkbud::parse(controldata["model_settings"], avlnperc::mode, avlnpool::mode, sinkbud::mode); }
    }
    if (err.empty()) { err = sinkbud2::parseTau(controldata["model_settings"], sinkbud::mode, sinkbud2::tau); }   // SINKBUD2 (section 97)
    if (err.empty() && sinkbud::mode == 2) { std::cerr << "SINKBUD2 (section 97): n_sink_budget 2 (unpaid extraction -> vegetation uptake cut, unpaid T2 draw -> less immobilisation)" << std::endl; }
    if (err.empty() && sinkbud2::tau > 0.0) { std::cerr << "SINKBUD2 (section 97): sink_budget_tau " << sinkbud2::tau << " (n_extract_tau " << n_extract_tau << " unchanged)" << std::endl; }
    {   // S98 FRZRH: rh_deep_frozen_mode, rh_frozen_nrelease (default 0)
      bool on100 = false; const std::string e100 = frz2::parse(controldata["model_settings"], thawfrac_decomp, winn::mode, on100);   // S100: value 2
      if (!e100.empty()) { std::cerr << e100 << std::endl; exit(EXIT_FAILURE); }
      Json::Value ms98 = controldata["model_settings"]; if (on100) { ms98.removeMember("rh_frozen_nrelease"); }
      const std::string e98 = frzrh::parse(ms98, thawfrac_decomp, frzrh::deep_mode, frzrh::nrel);
      if (e98.empty() && on100) { frzrh::nrel = 2; std::cerr << "FRZRH v2 (section 100): rh_frozen_nrelease 2 (frozen-part net N held, to AVLN at thaw; held pool in <restart>.frzhold.txt)" << std::endl; }
      frz2::imm_from_hold = frz2::imm_from_avln = frz2::imm_short = 0.0;
      { const std::string e101 = b2w::parse(controldata["model_settings"]); if (!e101.empty()) { std::cerr << e101 << std::endl; exit(EXIT_FAILURE); }   // S101 B2a
        { const std::string e102 = rst2::parse(controldata["model_settings"], b2w::mode); if (!e102.empty()) { std::cerr << e102 << std::endl; exit(EXIT_FAILURE); }   // S102
          if (rst2::thermal_memory || rst2::pft_frozen || rst2::b2_top_min > 0.0) { std::cerr << "S102: restart_thermal_memory " << rst2::thermal_memory << ", restart_pft_frozen " << rst2::pft_frozen << ", b2_top_min " << rst2::b2_top_min << std::endl; } }
          { const std::string e104 = rst4::parse(controldata["model_settings"]); if (!e104.empty()) { std::cerr << e104 << std::endl; exit(EXIT_FAILURE); } }   // S104 F4 (section 116: moved from Cohort config.js read)
          { const std::string e105 = rst5::parse(controldata["model_settings"]); if (!e105.empty()) { std::cerr << e105 << std::endl; exit(EXIT_FAILURE); } }   // S105 F5 (section 116: moved from Cohort config.js read)
          { const std::string e107 = rst7::parse(controldata["model_settings"]); if (!e107.empty()) { std::cerr << e107 << std::endl; exit(EXIT_FAILURE); } }   // S107 (section 116: moved from Cohort config.js read)
          { const std::string e108 = d2mcn::parse(controldata["model_settings"]); if (!e108.empty()) { std::cerr << e108 << std::endl; exit(EXIT_FAILURE); } }   // S108 (section 117: moved from the lazy ./config.js read)
          { const std::string e109 = d2mcn::parse109(controldata["model_settings"]); if (!e109.empty()) { std::cerr << e109 << std::endl; exit(EXIT_FAILURE); } }   // S109 (section 117)
          { const std::string e110 = orgri::parse(controldata["model_settings"]); if (!e110.empty()) { std::cerr << e110 << std::endl; exit(EXIT_FAILURE); } }   // S110 (section 117)
          { const std::string od117 = controldata["IO"]["output_dir"].asString(), rf117 = controldata["IO"]["restart_from"].asString(); d2mcn::setPaths(od117, rf117); orgri::setPaths(od117, rf117); }   // S117: sidecars follow IO.output_dir
        if (b2w::mode == 1) { std::cerr << "B2 warm start (section 101): n_b2_warm 1, cn_min_target " << b2w::target << ", b2_band " << b2w::band << ", b2_maxald " << b2w::maxald << ", depth below " << b2w::depth << std::endl; } }
      if (!e98.empty()) { std::cerr << e98 << std::endl; exit(EXIT_FAILURE); }
      for (int i = 0; i < frzrh::NL; i++) { frzrh::hold[i] = 0.0; } frzrh::yin = frzrh::yout = 0.0; frzrh::yrs = 0;
      if (frzrh::deep_mode == 1) { std::cerr << "FRZRH (section 98): rh_deep_frozen_mode 1 (no frozen respiration below the permafrost table)" << std::endl; }
      if (frzrh::nrel == 1) { std::cerr << "FRZRH (section 98): rh_frozen_nrelease 1 (frozen-part N held, to AVLN at thaw; held pool not in the restart)" << std::endl; }
    }
    if (err.empty() && sinkbud::mode == 1) { std::cerr << "SINKBUD (section 94): n_sink_budget 1 (shared per-layer AVLN sink budget, tau = n_extract_tau)" << std::endl; }
    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }
    if (fnls::over != 1.0 || fnls::drain != 1.0) { std::cerr << fnls::report(fnls::over, fnls::drain) << std::endl; }   // T4: both factors reported
  }
  {  // NLSPLIT (section 91): output-only monthly overland / drainage N leaching CSV, default 0 (see include/NLeachSplit.h)
    const std::string err = nlsplit::parse(controldata["model_settings"], nlsplit::on);
    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }
  }
  {  // SBDIAG (section 96): output-only monthly n_sink_budget ORGN-fallback CSV, default 0 (see include/SinkBudgetDiag.h)
    const std::string err = sbdiag::parse(controldata["model_settings"], sinkbud::mode >= 1 ? 1 : 0, sbdiag::on);
    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }
    if (sinkbud::mode == 2 && sbdiag::on == 0) { sbdiag::on = 2; }   // SINKBUD2 (section 97): accumulate the unpaid extraction (no CSV unless sink_budget_diag 1)
  }
  // v5q-gpp-fleaf: gpp_fleaf_mode (0 = legacy, default; 1 = GPP x fleaf, all PFTs; 2 = non-woody PFTs only).
  // Refs: Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219; see ModelData.h.
  {
    Json::Value gf = controldata["model_settings"].get("gpp_fleaf_mode", 0);
    if (!bnf::valid_int(gf, 0, 2)) {
      std::cerr << "FATAL: model_settings.gpp_fleaf_mode must be 0 (legacy, no phenology factor in GPP), 1 (GPP x fleaf, all PFTs) or 2 (GPP x fleaf, non-woody PFTs)" << std::endl;
      exit(EXIT_FAILURE);
    }
    gpp_fleaf_mode = gf.asInt();
  }
  // v5q-leach-curn: n_leach_curn_fix (0 = legacy, default; 1 needs n_leach_fix = 1). Refs: see Soil_Bgc.h.
  {
    Json::Value lc = controldata["model_settings"].get("n_leach_curn_fix", 0);
    if (!bnf::valid_int(lc, 0, 1)) {
      std::cerr << "FATAL: model_settings.n_leach_curn_fix must be 0 (legacy) or 1 (N drainage leaching from the current drainage-zone AVLN)" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_leach_curn_fix = lc.asInt();
    if (n_leach_curn_fix == 1 && n_leach_fix != 1) {
      std::cerr << "FATAL: model_settings.n_leach_curn_fix = 1 requires n_leach_fix = 1 (pools lose exactly NLOST)" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // NLOSS: n_don_leach (0 = off, default; 1 = DON leaching) and n_don_sol (>= 0). Refs: see ModelData.h.
  {
    Json::Value dl = controldata["model_settings"].get("n_don_leach", 0);
    if (!bnf::valid_int(dl, 0, 1)) {
      std::cerr << "FATAL: model_settings.n_don_leach must be 0 (off) or 1 (dissolved organic N leaching from soil organic N)" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_don_leach = dl.asInt();
    Json::Value ds = controldata["model_settings"].get("n_don_sol", 0.0);
    if (!ds.isNumeric() || !std::isfinite(ds.asDouble()) || ds.asDouble() < 0.0) {
      std::cerr << "FATAL: model_settings.n_don_sol must be a finite number >= 0" << std::endl;
      exit(EXIT_FAILURE);
    }
    n_don_sol = ds.asDouble();
  }
  // v5q-humic-stefan: humic_max_thick (0 = off, default; else [0.02, 5.0] m) and
  // stefan_front_resist_fix (0 = legacy, default; 1 = fix). Refs: see ModelData.h / Organic.h / Stefan.h.
  {
    Json::Value hm = controldata["model_settings"].get("humic_max_thick", 0.0);
    if (!bnf::valid_num(hm) || !(hm.asDouble() == 0.0 || (hm.asDouble() >= 0.02 && hm.asDouble() <= 5.0))) {
      std::cerr << "FATAL: model_settings.humic_max_thick must be 0 (off) or a number in [0.02, 5.0] m (max deep humic sublayer thickness)" << std::endl;
      exit(EXIT_FAILURE);
    }
    humic_max_thick = hm.asDouble();
    Json::Value sr = controldata["model_settings"].get("stefan_front_resist_fix", 0);
    if (!bnf::valid_int(sr, 0, 1)) {
      std::cerr << "FATAL: model_settings.stefan_front_resist_fix must be 0 (legacy) or 1 (thawing-front resistance from the thawed part of the front layer only)" << std::endl;
      exit(EXIT_FAILURE);
    }
    stefan_front_resist_fix = sr.asInt();
  }
  // ET-split fixes S1-S4 (v5l), default 0 = off (legacy); see ModelData.h / Vegetation_Env.h
  et_fpc_once_fix    = controldata["model_settings"].get("et_fpc_once_fix", 0).asInt();
  nv_snow_bury_fix   = controldata["model_settings"].get("nv_snow_bury_fix", 0).asInt();
  nv_snow_bury_depth = controldata["model_settings"].get("nv_snow_bury_depth", 0.0).asDouble();
  rain_int_lai_fix   = controldata["model_settings"].get("rain_int_lai_fix", 0).asInt();
  nv_rain_surface    = controldata["model_settings"].get("nv_rain_surface", 0).asInt();
  if (!ModelData::v5l_switches_valid(et_fpc_once_fix, nv_snow_bury_fix, nv_snow_bury_depth,
                                     rain_int_lai_fix, nv_rain_surface)) {
    std::cerr << "FATAL: model_settings et_fpc_once_fix, nv_snow_bury_fix and rain_int_lai_fix"
              << " must be 0 or 1, nv_rain_surface 0, 1 or 2, nv_snow_bury_depth >= 0 (m)" << std::endl;
    exit(EXIT_FAILURE);
  }
  // Option 4 (v5j): SEB top boundary, default seb_scheme 0 = off (see ModelData.h)
  seb_scheme    = controldata["model_settings"].get("seb_scheme", 0).asInt();
  seb_z0_snow   = controldata["model_settings"].get("seb_z0_snow", 0.001).asDouble();
  seb_z0_soil   = controldata["model_settings"].get("seb_z0_soil", 0.01).asDouble();
  seb_zwind     = controldata["model_settings"].get("seb_zwind", 10.0).asDouble();
  seb_ztemp     = controldata["model_settings"].get("seb_ztemp", 2.0).asDouble();
  seb_emis_snow = controldata["model_settings"].get("seb_emis_snow", 0.99).asDouble();
  seb_emis_soil = controldata["model_settings"].get("seb_emis_soil", 0.97).asDouble();
  seb_wind      = controldata["model_settings"].get("seb_wind", -1.0).asDouble();
  seb_minwind   = controldata["model_settings"].get("seb_minwind", 0.5).asDouble();
  seb_stab_b    = controldata["model_settings"].get("seb_stab_b", 10.0).asDouble();
  seb_tran_frac = controldata["model_settings"].get("seb_tran_frac", 1.0).asDouble();
  seb_pres      = controldata["model_settings"].get("seb_pres", 100000.0).asDouble();
  seb_lw_source = controldata["model_settings"].get("seb_lw_source", 0).asInt();
  seb_diag      = controldata["model_settings"].get("seb_diag", 0).asInt();
  {
    Json::Value ev = controldata["model_settings"].get("energy_diag", 0);
    if (!bnf::valid_int(ev, 0, 1)) {
      std::cerr << "FATAL: model_settings.energy_diag must be 0 (off, default) or 1 (daily energy-closure diagnostic)" << std::endl;
      exit(EXIT_FAILURE);
    }
    energy_diag = ev.asInt();
  }
  // Option C: thermal solver switch (see ModelData.h)
  {
    Json::Value ms = controldata["model_settings"];
    Json::Value v_solver = ms.get("thermal_solver", 0), v_sfcc = ms.get("thermal_sfcc", 1),
                v_face = ms.get("thermal_face_mode", 0), v_nl = ms.get("thermal_nl_solver", 0),
                v_gm = ms.get("geothermal_flux_mode", 0),
                v_gf = ms.get("geothermal_flux", 0.0);
    // Default is 4 only with thermal_solver = 1 (Elchin, 2026-11-10). With solver 0 the
    // default stays 1, because a non-default solver-1 key with solver 0 is FATAL.
    const int sub_dflt = (v_solver.isConvertibleTo(Json::intValue) && v_solver.asInt() == 1) ? 4 : 1;
    Json::Value v_sub = ms.get("thermal_substeps", sub_dflt);
    if (!bnf::valid_int(v_solver, 0, 1) || !bnf::valid_int(v_sfcc, 0, 1) || !bnf::valid_int(v_face, 0, 1)
        || !bnf::valid_int(v_nl, 0, 1) || !bnf::valid_int(v_sub, 1, 48) || !bnf::valid_int(v_gm, 0, 2)
        || !bnf::valid_num(v_gf)) {
      std::cerr << "FATAL: model_settings thermal_solver, thermal_sfcc, thermal_face_mode, thermal_nl_solver"
                << " must be integers 0/1, thermal_substeps 1/2/4/8/12/24/48, geothermal_flux_mode 0/1/2,"
                << " geothermal_flux a number (W m-2)" << std::endl;
      exit(EXIT_FAILURE);
    }
    thermal_solver = v_solver.asInt(); thermal_sfcc = v_sfcc.asInt(); thermal_face_mode = v_face.asInt();
    thermal_nl_solver = v_nl.asInt(); thermal_substeps = v_sub.asInt();
    geothermal_flux_mode = v_gm.asInt(); geothermal_flux = v_gf.asDouble();
    geothermal_flux_file = controldata["IO"].get("geothermal_flux_file", "").asString();
    const std::string err = thermal_switches_error(thermal_solver, thermal_sfcc, thermal_face_mode,
                                                   thermal_nl_solver, thermal_substeps, geothermal_flux_mode,
                                                   geothermal_flux, geothermal_flux_file);
    if (!err.empty()) {
      std::cerr << "FATAL: " << err << std::endl;
      exit(EXIT_FAILURE);
    }
    {
      Json::Value v = ms.get("snowmelt_heat_cap", false);
      if (!(v.isBool() || bnf::valid_int(v, 0, 1))) {
        std::cerr << "FATAL: model_settings.snowmelt_heat_cap must be false/0 (legacy, default) or true/1" << std::endl;
        exit(EXIT_FAILURE);
      }
      snowmelt_heat_cap = v.asBool();
      if (snowmelt_heat_cap && thermal_solver != 1) {
        std::cerr << "FATAL: model_settings.snowmelt_heat_cap applies to thermal_solver = 1 only" << std::endl;
        exit(EXIT_FAILURE);
      }
    }
    {
      Json::Value v = ms.get("snow_thermal_closure", false);
      if (!(v.isBool() || bnf::valid_int(v, 0, 1))) {
        std::cerr << "FATAL: model_settings.snow_thermal_closure must be false/0 (legacy, default) or true/1" << std::endl;
        exit(EXIT_FAILURE);
      }
      snow_thermal_closure = v.asBool();
      if (snow_thermal_closure && thermal_solver != 1) {
        std::cerr << "FATAL: model_settings.snow_thermal_closure applies to thermal_solver = 1 only" << std::endl;
        exit(EXIT_FAILURE);
      }
      if (snow_thermal_closure && !snowmelt_heat_cap) {
        std::cerr << "FATAL: model_settings.snow_thermal_closure needs snowmelt_heat_cap = true" << std::endl;
        exit(EXIT_FAILURE);
      }
      Json::Value vt = ms.get("snow_enth_trace", 0);
      if (!bnf::valid_int(vt, 0, 2)) {
        std::cerr << "FATAL: model_settings.snow_enth_trace must be 0 (default), 1 or 2" << std::endl;
        exit(EXIT_FAILURE);
      }
      snow_enth_trace = vt.asInt();
      if (snow_enth_trace && thermal_solver != 1) {
        std::cerr << "FATAL: model_settings.snow_enth_trace applies to thermal_solver = 1 only" << std::endl;
        exit(EXIT_FAILURE);
      }
    }
    if (thermal_solver == 1 && stefan_front_resist_fix != 0) {
      std::cerr << "WARNING: model_settings.stefan_front_resist_fix is ignored with thermal_solver = 1"
                << " (no Stefan fronts are integrated)" << std::endl;
      stefan_front_resist_fix = 0;
    }
  }
  seb_snow_tc   = controldata["model_settings"].get("seb_snow_tc", 0).asInt();
  if (climate_timestep.empty()) {
    climate_timestep = "monthly";
  }
  if (climate_timestep == "monthly") {
    daily_proj_climate = false;
  } else if (climate_timestep == "daily") {
    daily_proj_climate = true;
  } else {
    BOOST_LOG_SEV(glg, fatal) << "Invalid model_settings.climate_timestep: '"
                              << climate_timestep << "' (must be 'monthly' or 'daily')";
    std::cerr << "FATAL: Invalid model_settings.climate_timestep: '"
              << climate_timestep << "' (must be 'monthly' or 'daily')" << std::endl;
    exit(EXIT_FAILURE);
  }

  if (seb_scheme > 0 && !daily_proj_climate) {
    std::cerr << "FATAL: model_settings.seb_scheme > 0 requires climate_timestep 'daily'" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (seb_scheme < 0 || seb_scheme > 2 || seb_snow_tc < 0 || seb_snow_tc > 1 || seb_lw_source < 0 || seb_lw_source > 1) {
    std::cerr << "FATAL: model_settings seb_scheme must be 0/1/2, seb_snow_tc and seb_lw_source 0/1" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (svp_ice_fix < 0 || svp_ice_fix > 1 || richards_infil_fix < 0 || richards_infil_fix > 1 ||
      stefan_fronts_fix < 0 || stefan_fronts_fix > 1 || snow_albedo_fix < 0 || snow_albedo_fix > 1) {
    std::cerr << "FATAL: model_settings svp_ice_fix, richards_infil_fix, stefan_fronts_fix and snow_albedo_fix must be 0 or 1" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (seb_scheme == 1) {
    std::cerr << "WARNING: model_settings.seb_scheme = 1 is EXPERIMENTAL (SEB on snow-free days too)" << std::endl;
  }

  // These must be directories. If user forgets to add the trailing slash, 
  // do it here. Might be better to do something with boost::filesystem for 
  // portability.
  output_dir.append("/");
  parameter_dir.append("/");

  // Unused (11/23/2015)
  //changeclimate = controldata["model_settings"]["dynamic_climate"].asInt();
  //changeco2     = controldata["model_settings"]["varied_co2"].asInt();
  //useseverity   = controldata["model_settings"]["fire_severity_as_input"].asInt();

  // FW_MOD_START (fork: master switch + .get() defaults, merge plan section 2.3 items 0-3):
  {
    Json::Value v = controldata["model_settings"].get("fire", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.fire must be 0 (default: fire off in every stage) or 1 (fire on in the stages that request it)" << std::endl;
      exit(EXIT_FAILURE);
    }
    fire = v.asInt();
  }
  // fire-balance fixes (0 = legacy, default). Refs: see ModelData.h.
  {
    Json::Value v = controldata["model_settings"].get("fire_n_redep_fix", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.fire_n_redep_fix must be 0 (legacy) or 1 (fire-emitted N re-deposition enters top-layer soil ORGN)" << std::endl;
      exit(EXIT_FAILURE);
    }
    fire_n_redep_fix = v.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("fire_c_bookkeep_fix", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.fire_c_bookkeep_fix must be 0 (legacy) or 1 (standing-dead C/N fall and burn bookkeeping fixes)" << std::endl;
      exit(EXIT_FAILURE);
    }
    fire_c_bookkeep_fix = v.asInt();
  }
  // N leak fixes (0 = legacy, default). Refs: see ModelData.h.
  {
    Json::Value v = controldata["model_settings"].get("dwd_n_leak_fix", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.dwd_n_leak_fix must be 0 (legacy) or 1 (N released by woody-debris decomposition enters top-layer soil ORGN)" << std::endl;
      exit(EXIT_FAILURE);
    }
    dwd_n_leak_fix = v.asInt();
  }
  {
    Json::Value v = controldata["model_settings"].get("deadroot_n_route_fix", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.deadroot_n_route_fix must be 0 (legacy) or 1 (fire-killed root N enters soil ORGN, not SOMCR)" << std::endl;
      exit(EXIT_FAILURE);
    }
    deadroot_n_route_fix = v.asInt();
  }
  { // RTS / thermokarst master switch (port of rts-regrow). Integers 0/1 only.
    Json::Value v = controldata["model_settings"].get("thermokarst", 0);
    if (!bnf::valid_int(v, 0, 1)) {
      std::cerr << "FATAL: model_settings.thermokarst must be 0 (legacy, off) or 1 (retrogressive thaw slumps)" << std::endl;
      exit(EXIT_FAILURE);
    }
    thermokarst = v.asInt();
    if (thermokarst == 1) {
      hist_exp_thermokarst_file = controldata["IO"]["hist_exp_thermokarst_file"].asString();
      proj_exp_thermokarst_file = controldata["IO"]["proj_exp_thermokarst_file"].asString();
      parse_thermokarst_settings(controldata["model_settings"], *this);
      apply_thermokarst_auto_switches(controldata["model_settings"], *this);
    }
  }
  {
    const Json::Value& ss = controldata["stage_settings"];
    // Stage request: "fire" if present (Reburn), else the legacy "dsb" flag (backward compatible).
    auto stage_req = [&](const char* st, bool legacy_dsb) -> bool {
      const Json::Value& x = ss[st];
      if (x.isObject() && x.isMember("fire")) {
        bool f = x["fire"].asBool();
        if (x.isMember("dsb") && x["dsb"].asBool() != f) {
          std::cerr << "WARNING: stage_settings." << st << ".fire (" << f << ") and ." << st
                    << ".dsb (" << legacy_dsb << ") disagree; using fire" << std::endl;
        }
        return f;
      }
      return legacy_dsb;
    };
    const bool rq_pr = pr_dsb, rq_eq = stage_req("eq", eq_dsb), rq_sp = stage_req("sp", sp_dsb),
               rq_tr = stage_req("tr", tr_dsb), rq_sc = stage_req("sc", sc_dsb);
    fire_on_EQ = (fire == 1) && rq_eq;
    fire_on_SP = (fire == 1) && rq_sp;
    fire_on_TR = (fire == 1) && rq_tr;
    fire_on_SC = (fire == 1) && rq_sc;
    if (fire == 0) {
      if (rq_pr || rq_eq || rq_sp || rq_tr || rq_sc) {
        std::cerr << "WARNING: model_settings.fire = 0 (default): fire is OFF in every stage although "
                  << "stage_settings requests it (pr/eq/sp/tr/sc = " << rq_pr << rq_eq << rq_sp << rq_tr << rq_sc
                  << "). Set model_settings.fire = 1 to burn." << std::endl;
      }
      pr_dsb = false; eq_dsb = false; sp_dsb = false; tr_dsb = false; sc_dsb = false;
    } else {
      eq_dsb = fire_on_EQ; sp_dsb = fire_on_SP; tr_dsb = fire_on_TR; sc_dsb = fire_on_SC;
    }
  }
  const Json::Value& fs = controldata["module_settings"]["dsb"]["fire"];
  auto fget = [&](const char* k, const Json::Value& d) -> Json::Value {
    return fs.isObject() ? fs.get(k, d) : d;
  };
  fire_ignition_tr         = fget("ignition_tr", 0).asInt();
  fire_ignition_sc         = fget("ignition_sc", 0).asInt();
  fire_process_wildfire    = fget("fire_process_wildfire", false).asBool(); // fork default: classic fire
  fire_max_snow            = fget("fire_max_snow", 1.0).asDouble();
  fire_dynamic_fuel        = fget("fire_dynamic_fuel", true).asBool();
  fire_moss_as_dead_fuel   = fget("fire_moss_as_dead_fuel", true).asBool();
  fire_calculate_delta     = fget("fire_calculate_delta", false).asBool();
  fire_heat_frac_to_soil   = fget("fire_heat_frac_to_soil", 0.25).asDouble();
  fire_gf_heat_loss_factor = fget("fire_gf_heat_loss_factor", 0.50).asDouble();
  fire_gf_surface_pd       = fget("fire_gf_surface_pd", 1.0).asDouble();
  fire_gf_smolder_pd       = fget("fire_gf_smolder_pd", 3.0).asDouble();
  fire_gf_layer_thickness  = fget("fire_gf_layer_thickness", 0.1).asDouble();
  fire_temp_fm             = fget("fire_temp_fm", -1).asInt();
  fire_windspeed           = fget("fire_windspeed", -1.0).asDouble();
  fire_tempair             = fget("fire_tempair", -300.0).asDouble();
  fire_rh_pct              = fget("fire_rh_pct", -1.0).asDouble();
  fire_dwd_combust_frac    = fget("fire_dwd_combust_frac", 1.0).asDouble();
  if (fire_ignition_tr < 0 || fire_ignition_tr > 1 || fire_ignition_sc < 0 || fire_ignition_sc > 1) {
    std::cerr << "FATAL: module_settings.dsb.fire.ignition_tr/ignition_sc must be 0 (explicit) or 1 (FRI)" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (fire == 1 && fire_process_wildfire) {
    std::cerr << "WARNING: process-based wildfire (Reburn) is ON; its parameters are provisional (see docs/WORK_NOTES_reburn.md)" << std::endl;
  }
  // FW_MOD_END.
}

/** Update all the appropriate fields in ModelData from an ArgHandler object.

    Pass const * so that access to ArgHandler is read-only.
*/
void ModelData::update(ArgHandler const * arghandler) {

  BOOST_LOG_SEV(glg, debug) << "Updating ModelData from an ArgHandler...";

  this->pr_yrs = arghandler->get_pr_yrs();
  this->eq_yrs = arghandler->get_eq_yrs();
  this->sp_yrs = arghandler->get_sp_yrs();
  this->tr_yrs = arghandler->get_tr_yrs();
  this->sc_yrs = arghandler->get_sc_yrs();
  this->pid_tag = arghandler->get_pid_tag();
  this->last_n_json_files = arghandler->get_last_n_json_files();
  this->archive_all_json = arghandler->get_archive_all_json();
  this->tar_caljson = arghandler->get_tar_caljson();

  // it it was set on the command line, then use that value, otherwise,
  // use the value
  if (arghandler->get_inter_stage_pause()) {
    this->inter_stage_pause = arghandler->get_inter_stage_pause();
  }

  // User wants to override the veg map
  if (arghandler->get_force_cmt() >= 0) {
    this->force_cmt = arghandler->get_force_cmt();
  }
}


ModelData::ModelData():force_cmt(-1) {
  richards_dt_fix = 0; // bug R1 fix (off)
  richards_mass_guard = 0; richards_mass_tol_mm = 1.0; richards_sat_deriv_fix = 0; richards_ksat_harmonic = 0; richards_lowsat_deriv_fix = 0; // bug R2 guard / fixes (off)
  eq_nunlim_years = 0; // spin-up: N-unlimited early eq (off)
  frozen_layer_liq_cap = 0; // off (legacy)
  fire_n_redep_fix = 0; fire_c_bookkeep_fix = 0; // fire-balance fixes (off)
  dwd_n_leak_fix = 0; deadroot_n_route_fix = 0;  // N leak fixes (off)
  thermokarst = 0; // RTS (off)
  fire = 0; fire_on_EQ = fire_on_SP = fire_on_TR = fire_on_SC = false; // Reburn master switch (off)
  fire_ignition_tr = 0; fire_ignition_sc = 0; fire_process_wildfire = false; fire_temp_fm = -1;
  snow_scheme = 0; snow_class_wind = -1.0; snow_diag = 0; // Schaefer 2009 snow classes (off)
  snow_empty_cleanup = 0; // emptied snow layer removal (off)
  wetland_enabled = false; wetland_ch4 = true; wetland_runon = false; wetland_groundwater = false; // phase 3 (off)
  { const int wc[] = {6, 31, 32, 55, 61, 75, 92, 93}; wetland_cmts.assign(wc, wc + 8); }
  m2d_mean_preserving = false; // m2d (off)
  snowmelt_heat_cap = false; // (off)
  snow_thermal_closure = false; // (off)
  snow_enth_trace = 0; // (off)
  interception_scheme = 0; wetland_diag = 0; eq_co2_mode = 0; runon_energy_mode = 0; ch4_conserve = 0; ch4_daily = 0; reco_ch4ox_output = 0; keep_expelled_water = 0;
  ch4_module = false; runon_enabled = false; groundwater_enabled = false;
  et_fpc_once_fix = 0; nv_snow_bury_fix = 0; rain_int_lai_fix = 0; nv_rain_surface = 0; // v5l (off)
  n_safetynet_conserve = 0; // v5m L1 (off)
  diag_layer_nstate = 0; // DIAGP0 (off)
  // BAGEQ (section 80): bageq::on is deliberately NOT reset here (process-wide flag, parsed from model_settings.bageq_diag by ModelData(Json))
  n_extract_limiter = 0; soil_giveup_retry = 0; soil_giveup_diag = 0; n_extract_tau = 0.2; n_netnmin_rescale_guard = 0; // v5n (off)
  n_uptake_shared_cap = 0; // NEXTRACT (c) (off)
  n_rootless_fix = 2; n_som_move_fix = 1; n_nonvasc_extract = 1; // v5o: N1-N3 fixes on by default (legacy = 0)
  daily_c_split = 0; // v5p (off)
  n_leach_fix = 0; // v5q-ndrain (off)
  soil_negpool_fix = 0; // v5q-negpool (off)
  d2m_transfer_gate = 0; // v5q-d2m-gate (legacy)
  deep_carbon = 0; // wetland_deep_C phase 2 (binary default 0 = legacy v5q burial; config.js sets 1 to enable deep C)
  layer_n_remap_fix = 0; // v5q-layern-fix (legacy)
  layer_bookkeep_fix = 0; // v5q-layer-bookkeep (legacy)
  thawfrac_decomp = 0; // v5q-thawfrac-decomp (legacy)
  thawfrac_moist_mode = 0; // v5q-thawfrac-lmoist (sws/f)
  nimmob_thawshare = 0; // NIMMOB_THAWSHARE (legacy)
  roottf_access = 0.0; roottf_pft_mask = 6; roottf_fthaw_min = 0.05; roottf_liq_min = 1.0;   // ROOTTF (off)
  rh_frozen_mode = 0; // v5q-rh-frozen (legacy)
  gpp_fleaf_mode = 0; // v5q-gpp-fleaf (legacy)
  n_leach_curn_fix = 0; // v5q-leach-curn (legacy)
  n_don_leach = 0; n_don_sol = 0.0; // NLOSS (off)
  humic_max_thick = 0.0; stefan_front_resist_fix = 0; // v5q-humic-stefan (off)
  nv_snow_bury_depth = 0.0;
  energy_diag = 0; // phase 2b energy-closure diagnostic (off)
  thermal_solver = 0; thermal_sfcc = 1; thermal_face_mode = 0; thermal_nl_solver = 0; // Option C (legacy)
  thermal_substeps = 1; // constructor is solver 0; config default is 4 when thermal_solver = 1
  geothermal_flux_mode = 0; geothermal_flux = 0.0; geothermal_flux_file = "";
  set_envmodule(false);
  set_bgcmodule(false);
  set_dynamic_lai_module(false);
  set_dslmodule(false);
  set_dsbmodule(false);
}


bool ModelData::get_envmodule() {
  return this->envmodule;
}
void ModelData::set_envmodule(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting envmodule to " << s;
  this->envmodule = temutil::onoffstr2bool(s);
}
void ModelData::set_envmodule(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting envmodule to " << v;
  this->envmodule = v;
}

bool ModelData::get_bgcmodule() {
  return this->bgcmodule;
}
void ModelData::set_bgcmodule(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting bgcmodule to " << s;
  this->bgcmodule = temutil::onoffstr2bool(s);
}
void ModelData::set_bgcmodule(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting bgcmodule to " << v;
  this->bgcmodule = v;
}

bool ModelData::get_dynamic_lai_module() {
  return this->dynamic_lai_module;
}
void ModelData::set_dynamic_lai_module(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting dynamic_lai_module to " << s;
  this->dynamic_lai_module = temutil::onoffstr2bool(s);
}
void ModelData::set_dynamic_lai_module(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting dynamic_lai_module to " << v;
  this->dynamic_lai_module = v;
}

bool ModelData::get_ch4_module() {
  return this->ch4_module;
}
void ModelData::set_ch4_module(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting ch4_module to " << s;
  this->ch4_module = temutil::onoffstr2bool(s);
}
void ModelData::set_ch4_module(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting ch4_module to " << v;
  this->ch4_module = v;
}

bool ModelData::get_runon_status() {
  return this->runon_enabled;
}
bool ModelData::get_groundwater_status() {
  return this->groundwater_enabled;
}

/** wetland gate (phase 3): true if the wetland bundle is enabled and cmt is listed. */
bool ModelData::is_wetland_cmt(int cmt) const {
  if (!wetland_enabled) { return false; }
  for (size_t i = 0; i < wetland_cmts.size(); i++) { if (wetland_cmts[i] == cmt) { return true; } }
  return false;
}

bool ModelData::get_dslmodule() {
  return this->dslmodule;
}
void ModelData::set_dslmodule(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting dslmodule to " << s;
  this->dslmodule = temutil::onoffstr2bool(s);
}
void ModelData::set_dslmodule(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting dslmodule to " << v;
  this->dslmodule = v;
}

bool ModelData::get_dsbmodule() {
  return this->dsbmodule;
}
void ModelData::set_dsbmodule(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting dsbmodule to " << s;
  this->dsbmodule = temutil::onoffstr2bool(s);
}
void ModelData::set_dsbmodule(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting dsbmodule to " << v;
  this->dsbmodule = v;
}

bool ModelData::get_nfeed() {
  return this->nfeed;
}
void ModelData::set_nfeed(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.nfeed to " << s;
  this->nfeed = temutil::onoffstr2bool(s);
}
void ModelData::set_nfeed(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.nfeed to " << v;
  this->nfeed = v;
}

bool ModelData::get_avlnflg() {
  return this->avlnflg;
}
void ModelData::set_avlnflg(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.avlnflg to " << s;
  this->avlnflg = temutil::onoffstr2bool(s);
}
void ModelData::set_avlnflg(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.avlnflg to " << v;
  this->avlnflg = v;
}

bool ModelData::get_baseline() {
  return this->baseline;
}
void ModelData::set_baseline(const std::string &s) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.baseline to " << s;
  this->baseline = temutil::onoffstr2bool(s);
}
void ModelData::set_baseline(const bool v) {
  BOOST_LOG_SEV(glg, info) << "Setting ModelData.baseline to " << v;
  this->baseline = v;
}

std::string ModelData::describe_module_settings() {
  std::stringstream s;
  s << table_row(22, "envmodule", this->get_envmodule());
  s << table_row(22, "bgcmodule", this->get_bgcmodule());
  s << table_row(22, "dynamic_lai_module", this->get_dynamic_lai_module());
  s << table_row(22, "dslmodule", this->get_dslmodule());
  s << table_row(22, "dsbmodule", this->get_dsbmodule());
  s << table_row(22, "baseline", this->get_baseline());
  s << table_row(22, "nfeed", this->get_nfeed());
  s << table_row(22, "avlnflg", this->get_avlnflg());
  return s.str();
}


/** Construct empty netCDF output files.
 *
 *  This function reads in output selections from a csv file specified
 *  in the config file. It creates an OutputSpec object and an empty
 *  NetCDF file for each line in the output_spec.csv file.
 *
 *  In addition, this function can copy the grid mapping from the input
 *  file(s)
*/
void ModelData::create_netCDF_output_files(int ysize, int xsize,
    const std::string& stage, int stage_year_count, bool copy_grip_mapping) {

  boost::filesystem::path output_base = output_dir;

  // Load output specification file
  BOOST_LOG_SEV(glg, debug) << "Loading output specification file "<<output_spec_file;
  std::ifstream output_csv(output_spec_file.c_str());

  std::string s;
  std::getline(output_csv, s); // Discard first line - header strings

  std::string token;    // Substrings between commas
  std::string name;     // CSV file variable name
  std::string timestep; // Yearly, monthly, or daily
  std::string invalid_option = "invalid"; // This marks an invalid selection

  // Handle for the NetCDF file
  int ncid;

  // NetCDF file dimensions, applicable to all output files
  int timeD;    // unlimited dimension
  int xD;
  int yD;

  // NetCDF file dimensions; different dims are applicable for different vars.
  int pftD;
  int pftpartD;
  int layerD;

  // NetCDF variable handle
  int Var;
  int tcVar; // time coordinate variable
  int gmVar; // the grid mapping variable

  // 1D Coordinate
  int vartype1D_dimids[1];

  // 3D Ecosystem
  int vartype3D_dimids[3];

  // 4D Soil
  int vartypeSoil4D_dimids[4];

  // 4D Veg - PFT or compartment but not both
  int vartypeVeg4D_dimids[4];

  // 5D Veg - PFT and PFT compartment
  int vartypeVeg5D_dimids[5];
 
  // Ingest output specification file, create OutputSpec for each entry.
  while(std::getline(output_csv, s)){ 

    std::istringstream ss(s);

    std::string units;
    std::string desc;

    OutputSpec new_spec;
    new_spec.pft = false;
    new_spec.compartment = false;
    new_spec.layer = false;
    new_spec.yearly = false;
    new_spec.monthly = false;
    new_spec.daily = false;
    new_spec.dim_count = 3; // All variables have time, y, x

    for(int ii=0; ii<10; ii++){
      std::getline(ss, token, ',');

      //If the token is the string that indicates an invalid option in
      //  the output_spec file, skip it.
      if(token.compare(invalid_option) == 0){
        continue;
      }
      //If the token is completely whitespace, we assume an erroneous
      //  entry in the output_spec file and skip it.
      if(temutil::all_whitespace(token)){
        continue;
      }

      if(ii==0){ // Variable name
        name = token; 
      }
      else if(ii==1){ // Short description
        desc = token;
      }
      else if(ii==2){ // Units
        units = token;
      }
      else if(ii==3){//Yearly
        if(token.length()>0){
          timestep = "yearly";
          new_spec.yearly = true;
        }
      }
      else if(ii==4){ // Monthly
        if(token.length()>0){
          timestep = "monthly";
          new_spec.monthly = true;
          new_spec.yearly = false;
        }
      }
      else if(ii==5){ // Daily
        if(token.length()>0){
          timestep = "daily";
          new_spec.daily = true;
          new_spec.monthly = false;
          new_spec.yearly = false;
        }
      }
      else if(ii==6){ // PFT
        if(token.length()>0){
          new_spec.pft = true;
          new_spec.dim_count++;
        }
      }
      else if(ii==7){ // Compartment
        if(token.length()>0){
          new_spec.compartment = true;
          new_spec.dim_count++;
        }
      }
      else if(ii==8){ // Layer
        //This will trigger if the layer option has actually been
        // specified by the user or if it is a variable only available
        // by layer with the "forced" marker in the csv file.
        if(token.length()>0){
          new_spec.layer = true;
          new_spec.dim_count++;
        }
      }
      else if(ii==9){ // Data type
        if(token.length()>0){
          if(token.find("int")!=std::string::npos){
            new_spec.data_type = NC_INT;
          }
          else if(token.find("float")!=std::string::npos){
            new_spec.data_type = NC_FLOAT;
          }
          else{
            new_spec.data_type = NC_DOUBLE;
          }
        }
      }
    } // end looping over tokens (aka columns) in a line

    // v5p: the *_DS outputs need model_settings.daily_c_split = 1 (FATAL otherwise).
    {
      std::string dcs_err = dcsplit::request_error(name,
          new_spec.yearly || new_spec.monthly || new_spec.daily, new_spec.daily, this->daily_c_split);
      if (!dcs_err.empty()) {
        std::cerr << dcs_err << std::endl;
        exit(EXIT_FAILURE);
      }
    }

    // Only create a file if a timestep is specified for the variable.
    // Otherwise, assume the user does not want that variable output.
    if(new_spec.yearly || new_spec.monthly || new_spec.daily){

      // File location information for reconstructing a complete path
      // and filename during output.
      new_spec.file_path = output_base.string();
      new_spec.filename_prefix = name + "_" + timestep;
      new_spec.var_name = name;

      // Temporary name for file creation.
      std::string creation_filename = name + "_" + timestep + "_" + stage + ".nc";

      BOOST_LOG_SEV(glg, debug)<<"Variable: "<<name<<". Timestep: "<<timestep;

      // filename with local path
      boost::filesystem::path output_filepath = output_base / creation_filename;
      // convert path to string for simplicity in the following function calls
      std::string creation_filestr = output_filepath.string();

#ifdef WITHMPI
      // Creating PARALLEL NetCDF file
      BOOST_LOG_SEV(glg, debug)<<"Creating a parallel output NetCDF file " << creation_filestr;
      temutil::nc( nc_create_par(creation_filestr.c_str(), NC_CLOBBER|NC_NETCDF4|NC_MPIIO, MPI_COMM_WORLD, MPI_INFO_NULL, &ncid), creation_filestr );
#else
      // Creating NetCDF file
      BOOST_LOG_SEV(glg, debug) << "Creating an output NetCDF file " << creation_filestr;
      temutil::nc( nc_create(creation_filestr.c_str(), NC_CLOBBER|NC_NETCDF4, &ncid), creation_filestr );
#endif

      BOOST_LOG_SEV(glg, debug) << "Adding file-level attributes";
      temutil::nc( nc_put_att_text(ncid, NC_GLOBAL, "Git_SHA", strlen(GIT_SHA), GIT_SHA ) );

      temutil::nc( nc_put_att_text(ncid, NC_GLOBAL, "run_name", this->run_name.length(), this->run_name.c_str() ) );
      temutil::nc( nc_put_att_text(ncid, NC_GLOBAL, "run_description", this->run_description.length(), this->run_description.c_str() ) );
      if (dcsplit::is_ds_name(name)) { // v5p: label the statistical daily split
        const std::string dsnote = "Statistical daily split of the model's monthly C flux "
          "(model_settings.daily_c_split = 1, output only): X_d = M*w_d/sum(w), w = the model's own "
          "environmental scalar with that day's drivers; the days of a month sum to the monthly value. "
          "Not a daily process model. See docs/daily-mode-REFERENCES.md.";
        temutil::nc( nc_put_att_text(ncid, NC_GLOBAL, "daily_c_split_note", dsnote.length(), dsnote.c_str()) );
      }

      //Calculating total timesteps
      int stage_timestep_count = 0;
      if(timestep == "yearly"){
        stage_timestep_count = stage_year_count;
      }
      else if(timestep == "monthly"){
        stage_timestep_count = stage_year_count*12;
      }
      else if(timestep == "daily"){
        stage_timestep_count = stage_year_count*365;
      }

      BOOST_LOG_SEV(glg, debug) << "Adding dimensions...";
      // All variables will have dimensions: time, y, x
      temutil::nc( nc_def_dim(ncid, "time", stage_timestep_count, &timeD) );
      temutil::nc( nc_def_dim(ncid, "y", ysize, &yD) );
      temutil::nc( nc_def_dim(ncid, "x", xsize, &xD) );

      // System-wide variables
      if(new_spec.dim_count==3){
        vartype3D_dimids[0] = timeD;
        vartype3D_dimids[1] = yD;
        vartype3D_dimids[2] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 3, vartype3D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      // PFT and layer
      else if(new_spec.pft && new_spec.layer){
        temutil::nc( nc_def_dim(ncid, "pft", NUM_PFT, &pftD) );
        temutil::nc( nc_def_dim(ncid, "layer", MAX_SOI_LAY, &layerD) );

        vartypeVeg5D_dimids[0] = timeD;
        vartypeVeg5D_dimids[1] = layerD;
        vartypeVeg5D_dimids[2] = pftD;
        vartypeVeg5D_dimids[3] = yD;
        vartypeVeg5D_dimids[4] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 5, vartypeVeg5D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      // PFT specific dimensions
      else if(new_spec.pft && !new_spec.compartment){
        temutil::nc( nc_def_dim(ncid, "pft", NUM_PFT, &pftD) );

        vartypeVeg4D_dimids[0] = timeD;
        vartypeVeg4D_dimids[1] = pftD;
        vartypeVeg4D_dimids[2] = yD;
        vartypeVeg4D_dimids[3] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 4, vartypeVeg4D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      // PFT compartment only
      else if(!new_spec.pft && new_spec.compartment){
        temutil::nc( nc_def_dim(ncid, "pftpart", NUM_PFT_PART, &pftpartD) );

        vartypeVeg4D_dimids[0] = timeD;
        vartypeVeg4D_dimids[1] = pftpartD;
        vartypeVeg4D_dimids[2] = yD;
        vartypeVeg4D_dimids[3] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 4, vartypeVeg4D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      // PFT and PFT compartments
      else if(new_spec.pft && new_spec.compartment){ 
        temutil::nc( nc_def_dim(ncid, "pft", NUM_PFT, &pftD) );
        temutil::nc( nc_def_dim(ncid, "pftpart", NUM_PFT_PART, &pftpartD) );

        vartypeVeg5D_dimids[0] = timeD;
        vartypeVeg5D_dimids[1] = pftpartD;
        vartypeVeg5D_dimids[2] = pftD;
        vartypeVeg5D_dimids[3] = yD;
        vartypeVeg5D_dimids[4] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 5, vartypeVeg5D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      // Soil specific dimensions
      else if(new_spec.layer){
        temutil::nc( nc_def_dim(ncid, "layer", MAX_SOI_LAY, &layerD) );

        vartypeSoil4D_dimids[0] = timeD;
        vartypeSoil4D_dimids[1] = layerD;
        vartypeSoil4D_dimids[2] = yD;
        vartypeSoil4D_dimids[3] = xD;

        temutil::nc( nc_def_var(ncid, name.c_str(), new_spec.data_type, 4, vartypeSoil4D_dimids, &Var) );
#ifdef WITHMPI
        //Instruct HDF5 to use independent parallel access for this variable
        temutil::nc( nc_var_par_access(ncid, Var, NC_INDEPENDENT) );
#endif
      }

      //  monthly tr :  days since 1901, copy attributes and data from hist climate
      //  yearly tr :  days since 1901, copy attributes from hist climate; generate data...
      //
      //  monthly sc : days since 2001, copy attributes and data from proj climate
      //  yearly sc : days since 2001, copy attributes from proj climate, generate data...

      if (stage == "tr" && (timestep == "yearly" || timestep == "monthly")) {
        vartype1D_dimids[0] = timeD;
        temutil::nc( nc_def_var(ncid, "time", NC_DOUBLE, 1, vartype1D_dimids, &tcVar) );

        int hist_climate_ncid;
        int hist_climate_tcV;

        BOOST_LOG_SEV(glg, debug) << "Opening historic climate file: "
                                  << this->hist_climate_file;
        temutil::nc( nc_open(this->hist_climate_file.c_str(), NC_NOWRITE, &hist_climate_ncid), this->hist_climate_file );
        temutil::nc( nc_inq_varid(hist_climate_ncid, "time", &hist_climate_tcV));

        // Copy attributes for time variable
        temutil::nc( nc_copy_att(hist_climate_ncid, hist_climate_tcV, "units", ncid, tcVar));
        temutil::nc( nc_copy_att(hist_climate_ncid, hist_climate_tcV, "calendar", ncid, tcVar));

        // perhaps write calendar attribute if it does not exist?
        //std::string s = "365_day";
        //temutil::nc( nc_put_att_text(ncid, tcVar, "calendar", s.length(), s.c_str()) );

      }

      if (stage == "sc" && (timestep == "yearly" || timestep == "monthly")) {
        vartype1D_dimids[0] = timeD;
        temutil::nc( nc_def_var(ncid, "time", NC_DOUBLE, 1, vartype1D_dimids, &tcVar) );

        int proj_climate_ncid;
        int proj_climate_tcV;

        BOOST_LOG_SEV(glg, debug) << "Opening projected climate file: "
                                  << this->proj_climate_file;
        temutil::nc( nc_open(this->proj_climate_file.c_str(), NC_NOWRITE, &proj_climate_ncid), this->proj_climate_file );
        temutil::nc( nc_inq_varid(proj_climate_ncid, "time", &proj_climate_tcV));

        temutil::nc( nc_copy_att(proj_climate_ncid, proj_climate_tcV, "units", ncid, tcVar));
        temutil::nc( nc_copy_att(proj_climate_ncid, proj_climate_tcV, "calendar", ncid, tcVar));

        // perhaps write calendar attribute if it does not exist?
        //std::string s = "365_day";
        //temutil::nc( nc_put_att_text(ncid, tcVar, "calendar", s.length(), s.c_str()) );

      }

      BOOST_LOG_SEV(glg, debug) << "Adding variable-level attributes from output spec.";

      // Swap out generic 'time' unit from output spec file with appropriate
      // timestep denomination.
      if (units.find("time") != std::string::npos) {
        BOOST_LOG_SEV(glg, debug) << "Updating units string! ";
        std::string real_timestep;
        if (timestep == "yearly") { real_timestep = "year"; }
        if (timestep == "monthly") { real_timestep = "month"; }
        if (timestep == "daily") { real_timestep = "day"; }
        units.replace(units.begin() + units.find("time"),
                      units.end(),
                      real_timestep.begin(),
                      real_timestep.end());

      }
      BOOST_LOG_SEV(glg, debug) << "Using units string: " << units.c_str();
      temutil::nc( nc_put_att_text(ncid, Var, "units", units.length(), units.c_str()) );
      temutil::nc( nc_put_att_text(ncid, Var, "long_name", desc.length(), desc.c_str()) );

      if(new_spec.data_type == NC_INT){
        temutil::nc( nc_put_att_int(ncid, Var, "_FillValue", NC_INT, 1, &MISSING_I) );
      }
      if(new_spec.data_type == NC_FLOAT){
        temutil::nc( nc_put_att_float(ncid, Var, "_FillValue", NC_FLOAT, 1, &MISSING_F) );
      }
      else if(new_spec.data_type == NC_DOUBLE){
        temutil::nc( nc_put_att_double(ncid, Var, "_FillValue", NC_DOUBLE, 1, &MISSING_D) );
      }

      if (copy_grip_mapping) {

        // open the vegetation input file
        int gmsrcid;
        BOOST_LOG_SEV(glg, debug) << "Opening vegetation file: "
                                  << this->veg_class_file;
        temutil::nc( nc_open(this->veg_class_file.c_str(), NC_NOWRITE, &gmsrcid), this->veg_class_file );

        // Figure out which id is for grid mapping variable
        int srcgmvid = -1;
        srcgmvid = temutil::get_gridmapping_vid(gmsrcid);

        if (srcgmvid >= 0) {

          temutil::copy_var(gmsrcid, srcgmvid, ncid);

        } else {
          BOOST_LOG_SEV(glg, warn) << "A grid_mapping variable is not"
                                   << " available for copying!! Your output"
                                   << " files will not be spatially referenced!";
        }

        // close the file we were reading the grid mapping from
        temutil::nc( nc_close(gmsrcid) );
      }

      /* End Define Mode (not strictly necessary for netcdf 4) */
      BOOST_LOG_SEV(glg, debug) << "Trying to leaving 'define mode'...";
      try {
        temutil::nc( nc_enddef(ncid) );
      } catch (const temutil::NetCDFDefineModeException& e) {
        BOOST_LOG_SEV(glg, info) << "Error ending define mode: " << e.what();
      }

      /* Fill out the time coordinate variable */
      if ((stage == "tr" || stage == "sc") && timestep == "yearly") {
        BOOST_LOG_SEV(glg, debug) << "Time coordinate variable, tr or sc, yearly.";

        int tcV;
        temutil::nc( nc_inq_varid(ncid, "time", &tcV));

        int runyrs;
        if (stage == "tr") { runyrs = this->tr_yrs; }
        if (stage == "sc") { runyrs = this->sc_yrs; }

        std::vector<int> time_coord_values(runyrs, 0);
        for (int i=0; i < runyrs; i++) {
          time_coord_values.at(i) = 365 * i; // assumes attribute calendar:'365_day'
        }
        size_t start[1];
        size_t count[1];

        start[0] = 0;
        count[0] = time_coord_values.size();

        temutil::nc( nc_put_vara_int(ncid, tcV, start, count, &time_coord_values[0]) );

      }

      if ((stage == "tr" || stage == "sc") && timestep == "monthly") {
        BOOST_LOG_SEV(glg, debug) << "Time coordinate variable, tr or sc, monthly.";

        int runyrs = 0;
        std::vector<int> full_time_coord;

        if (stage == "tr") {
          runyrs = this->tr_yrs;
          full_time_coord = temutil::get_timeseries2(this->hist_climate_file, "time", 0);
        }
        if (stage == "sc") {
          runyrs = this->sc_yrs;
          full_time_coord = temutil::get_timeseries2(this->proj_climate_file, "time", 0);
        }

        int tcV;
        temutil::nc( nc_inq_varid(ncid, "time", &tcV));

        size_t start[1];
        size_t count[1];

        start[0] = 0;
        count[0] = runyrs * 12;

        if (stage == "sc" && this->daily_proj_climate
            && full_time_coord.size() < size_t(runyrs) * 365) {
          std::cerr << "FATAL (daily climate mode): projected climate file has "
                    << full_time_coord.size() << " daily time values; " << runyrs
                    << " scenario years need " << runyrs * 365 << std::endl;
          exit(EXIT_FAILURE);
        }
        if (stage == "sc" && this->daily_proj_climate) {
          // Daily climate mode: the projected climate file has one time value
          // per day (365_day calendar), so label each monthly output step with
          // the file's time value for the first day of that month.
          std::vector<int> month_time_coord(runyrs * 12, 0);
          for (int iy = 0; iy < runyrs; iy++) {
            int doy = 0;
            for (int im = 0; im < 12; im++) {
              month_time_coord.at(iy * 12 + im) = full_time_coord.at(iy * 365 + doy);
              doy += DINM[im];
            }
          }
          temutil::nc( nc_put_vara_int(ncid, tcV, start, count, &month_time_coord[0]) );
        } else {
          temutil::nc( nc_put_vara_int(ncid, tcV, start, count, &full_time_coord[0]) );
        }

      }


      /* Close file. */
      BOOST_LOG_SEV(glg, debug) << "Closing new file...";
      temutil::nc( nc_close(ncid) );

      // Add OutputSpec objects to the map tracking the appropriate timestep
      if(new_spec.daily){
        daily_netcdf_outputs.insert(std::map<std::string, OutputSpec>::value_type(name, new_spec));
      }

      else if(new_spec.monthly){
        monthly_netcdf_outputs.insert(std::map<std::string, OutputSpec>::value_type(name, new_spec));
        //monthly_netcdf_outputs.insert({name, filename}); c++11
      }

      else if(new_spec.yearly){
        yearly_netcdf_outputs.insert(std::map<std::string, OutputSpec>::value_type(name, new_spec));
      }

    } // End file creation section (if timestep is specified)
  } // End looping over the output spec file.
}






// Option C: validity of the thermal-solver settings ("" = valid).
std::string ModelData::thermal_switches_error(int solver, int sfcc, int face, int nl, int sub,
                                              int gmode, double gflux, const std::string& gfile) {
  if (solver != 0 && solver != 1) { return "model_settings.thermal_solver must be 0 (legacy) or 1 (enthalpy)"; }
  if (sfcc != 0 && sfcc != 1) { return "model_settings.thermal_sfcc must be 0 (free water) or 1 (SJ2016)"; }
  if (face != 0 && face != 1) { return "model_settings.thermal_face_mode must be 0 (harmonic) or 1 (max rule)"; }
  if (nl != 0 && nl != 1) { return "model_settings.thermal_nl_solver must be 0 (nested Newton) or 1 (Katzenelson)"; }
  if (!(sub == 1 || sub == 2 || sub == 4 || sub == 8 || sub == 12 || sub == 24 || sub == 48)) { return "model_settings.thermal_substeps must be 1, 2, 4, 8, 12, 24 or 48"; }
  if (gmode < 0 || gmode > 2) { return "model_settings.geothermal_flux_mode must be 0 (zero), 1 (single value) or 2 (map file)"; }
  if (!(gflux == gflux) || fabs(gflux) > 10.0) { return "model_settings.geothermal_flux must be a finite number in [-10, 10] W m-2"; }
  if (solver == 0 && (sfcc != 1 || face != 0 || nl != 0 || sub != 1)) {
    return "thermal_sfcc / thermal_face_mode / thermal_nl_solver / thermal_substeps apply to thermal_solver = 1 only (keep the defaults with thermal_solver = 0)";
  }
  if (solver == 0 && gmode != 0) { return "geothermal_flux_mode 1/2 requires thermal_solver = 1 (the legacy solver has a zero-flux bottom)"; }
  if (nl == 1 && sfcc != 0) { return "thermal_nl_solver = 1 (Katzenelson) requires thermal_sfcc = 0 (piecewise-affine free-water curve)"; }
  if (gmode != 1 && gflux != 0.0) { return "model_settings.geothermal_flux is used with geothermal_flux_mode = 1 only (leave it 0 otherwise)"; }
  if (gmode == 2 && gfile.empty()) { return "geothermal_flux_mode = 2 requires IO.geothermal_flux_file (NetCDF, variable geothermal_flux, W m-2)"; }
  return "";
}


/** RTS / thermokarst sub-keys (only read when model_settings.thermokarst = 1). FATAL on a key of
 * the wrong type (bool keys: true/false or 0/1; number keys: a number) or an invalid excess-ice
 * profile. Unknown RTS keys are not checked (as for every other model_settings key).
 */
void ModelData::parse_thermokarst_settings(const Json::Value & ms, ModelData & md) {
  static const char * bool_keys[] = {
    "thermokarst_initiation", "thermokarst_ch4", "thermokarst_rh_cap", "thermokarst_floor_export",
    "thermokarst_floor_anox", "thermokarst_floor_rmin", "thermokarst_regrow",
    "rts_regrow_n_taper", "rts_regrow_navln_exempt", "thermokarst_safetynet_conserve" };
  for (const char * k : bool_keys) {
    if (!ms.isMember(k)) { continue; }
    const Json::Value & v = ms[k];
    if (!(v.isBool() || bnf::valid_int(v, 0, 1))) {
      std::cerr << "FATAL: model_settings." << k << " must be true/false or 0/1" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  for (const std::string & k : ms.getMemberNames()) {
    if (k == "thermokarst") { continue; }
    bool rts_key = (k.rfind("thermokarst_", 0) == 0 || k.rfind("rts_", 0) == 0);
    if (!rts_key) { continue; }
    bool is_bool_key = false;
    for (const char * b : bool_keys) { if (k == b) { is_bool_key = true; } }
    if (!is_bool_key && !(ms[k].isNumeric() && !ms[k].isBool())) {
      std::cerr << "FATAL: model_settings." << k << " must be a number" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  if (ms.isMember("thermokarst_folr"))            md.tk_folr = ms["thermokarst_folr"].asDouble();
  if (ms.isMember("thermokarst_c_resp_frac"))     md.tk_c_resp_frac = ms["thermokarst_c_resp_frac"].asDouble();
  if (ms.isMember("thermokarst_veg_remove_frac")) md.tk_veg_remove_frac = ms["thermokarst_veg_remove_frac"].asDouble();
  if (ms.isMember("thermokarst_thaw_depth"))      md.tk_thaw_depth = ms["thermokarst_thaw_depth"].asDouble();
  if (ms.isMember("thermokarst_post_drainage")) {
    if (!bnf::valid_int(ms["thermokarst_post_drainage"], -1, 1)) {
      std::cerr << "FATAL: model_settings.thermokarst_post_drainage must be -1 (keep), 0 or 1" << std::endl;
      exit(EXIT_FAILURE);
    }
    md.tk_post_drainage = ms["thermokarst_post_drainage"].asInt();
  }
  if (ms.isMember("thermokarst_excess_fraction")) md.tk_excess_fraction = ms["thermokarst_excess_fraction"].asDouble();
  if (ms.isMember("thermokarst_excess_top"))      md.tk_excess_top = ms["thermokarst_excess_top"].asDouble();
  if (ms.isMember("thermokarst_excess_bottom"))   md.tk_excess_bottom = ms["thermokarst_excess_bottom"].asDouble();
  if (ms.isMember("thermokarst_initiation")) md.tk_initiation = ms["thermokarst_initiation"].asBool();
  if (ms.isMember("thermokarst_ch4")) md.tk_ch4 = ms["thermokarst_ch4"].asBool();
  if (ms.isMember("thermokarst_ch4_scheme")) {   // 1 = (a) reduced form (default), 2 = (b) per-layer pool
    if (!bnf::valid_int(ms["thermokarst_ch4_scheme"], 1, 2)) {
      std::cerr << "FATAL: model_settings.thermokarst_ch4_scheme must be 1 (scheme a) or 2 (scheme b)" << std::endl;
      exit(EXIT_FAILURE);
    }
    md.tk_ch4_scheme = ms["thermokarst_ch4_scheme"].asInt();
  }
  if (ms.isMember("thermokarst_safetynet_conserve")) md.tk_safetynet_conserve = ms["thermokarst_safetynet_conserve"].asBool();
  md.tk_ch4par.load(ms);
  if (md.tk_ch4_scheme == 2) { md.tk_ch4par.applySchemeBDefaults(ms); }
  md.tk_floor.load(ms);
  md.tk_regrow.load(ms);
  for (const char * k : {"thermokarst_folr", "thermokarst_c_resp_frac", "thermokarst_veg_remove_frac"}) {
    if (ms.isMember(k)) {
      double x = ms[k].asDouble();
      if (!(x >= 0.0 && x <= 1.0) && !(std::string(k) == "thermokarst_folr" && x < 0.0)) {
        std::cerr << "FATAL: model_settings." << k << " must be in [0, 1]" << std::endl;
        exit(EXIT_FAILURE);
      }
    }
  }
  if (!(md.tk_excess_fraction >= 0.0 && md.tk_excess_fraction < 0.8) || !(md.tk_excess_top >= 0.0) ||
      !(md.tk_excess_bottom > md.tk_excess_top)) {
    std::cerr << "FATAL: invalid thermokarst excess-ice profile (need 0 <= thermokarst_excess_fraction < 0.8, "
              << "0 <= thermokarst_excess_top < thermokarst_excess_bottom)" << std::endl;
    exit(EXIT_FAILURE);
  }
}

/** RTS (thermokarst = 1 only): the layer / soil-N fixes that rts-regrow v0.3 has always on map to
 *  existing switches of this fork; with thermokarst = 1 they default to 1 when the key is absent:
 *    soil_negpool_fix 1   (no N created by the negative-AVLN clip, which the RTS tolerance relies on)
 *    layer_n_remap_fix 1  (layer N follows C through the RTS / dsl layer restructuring)
 *    layer_bookkeep_fix 1 (no C/N created when a new fibric layer forms on the slump floor;
 *                          only if layer_n_remap_fix ends up 1, which it requires)
 *  An explicit 0 is kept (WARNING: C and N do not close after an RTS then). */
void ModelData::apply_thermokarst_auto_switches(const Json::Value & ms, ModelData & md) {
  struct Sw { const char * key; int * v; };
  Sw sw[] = { {"soil_negpool_fix", &md.soil_negpool_fix}, {"layer_n_remap_fix", &md.layer_n_remap_fix},
              {"layer_bookkeep_fix", &md.layer_bookkeep_fix} };
  for (Sw & s : sw) {
    if (!ms.isMember(s.key)) {
      if (std::string(s.key) == "layer_bookkeep_fix" && md.layer_n_remap_fix != 1) { continue; }
      *s.v = 1;
    } else if (*s.v == 0) {
      std::cerr << "WARNING: thermokarst = 1 with " << s.key << " = 0: C/N do not close after an RTS "
                << "(rts-regrow v0.3 has this fix always on). docs/WORK_NOTES_rts.md" << std::endl;
    }
  }
}
