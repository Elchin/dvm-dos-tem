// config_science_carbon.js -- carbon science run config (feat/hg-panarctic-ready). Separate from config/config.js, which keeps the
// committed defaults (layer_n_remap_fix 0, layer_bookkeep_fix 0). Copy it, then set IO paths (parameter_dir, climate/veg/... files,
// output_dir, restart_from "", output_nc_* and output_spec_file) for the run; the IO block below is the repo template, not a run setup.
// Run fresh pr+eq straight through (no restart chain). Keep Hg off. Do not use fire_process_wildfire. See
// docs_src/panready_20261208/PRODPREP_NOTES.md and RUN_CHECKLIST.md.
{
  "general": {
    "output_global_attributes": {
        "run_name": "Demo dvmdostem run",
        "description": "A basic test run. Data is not scientifically sound."
    }
  },

  "IO": {
    "parameter_dir":      "parameters/",
    "hist_climate_file":  "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/historic-climate.nc",
    "proj_climate_file":  "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/projected-climate.nc",
    "veg_class_file":     "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/vegetation.nc",
    "drainage_file":      "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/drainage.nc",
    "soil_texture_file":  "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/soil-texture.nc",
    "co2_file":           "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/co2.nc",
    "proj_co2_file":      "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/projected-co2.nc",
    "ch4_file":           "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/ch4.nc",
    "proj_ch4_file":      "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/projected-ch4.nc",
    "runmask_file":       "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/run-mask.nc",
    "topo_file":          "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/topo.nc",
    "fri_fire_file":      "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/fri-fire.nc",
    "hist_exp_fire_file": "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/historic-explicit-fire.nc",
    "proj_exp_fire_file": "demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10/projected-explicit-fire.nc",
    "hist_exp_thermokarst_file": "", // RTS: read only when model_settings.thermokarst = 1 (e.g. demo-data/..._10x10/historic-explicit-thermokarst.nc)
    "proj_exp_thermokarst_file": "", // RTS: read only when model_settings.thermokarst = 1
    "fire_fuel_model_file": "external/Fireweed/Input_Files/Standard_Fuel_Models_Table.csv",
    "fire_fosberg_a_file": "external/Fireweed/Input_Files/NWGC_Fosberg_Table_A.txt",
    "fire_fosberg_b_file": "external/Fireweed/Input_Files/NWGC_Fosberg_Table_B.txt",
    "fire_fosberg_c_file": "external/Fireweed/Input_Files/NWGC_Fosberg_Table_C.txt",
    "fire_fosberg_d_file": "external/Fireweed/Input_Files/NWGC_Fosberg_Table_D.txt",
    "output_dir":         "output/",
    "restart_from":       "", // default
    "output_spec_file":   "config/output_spec.csv",
    "output_monthly":     1, //JSON specific
    "output_nc_eq":       0,
    "output_nc_sp":       0,
    "output_nc_tr":       1,
    "output_nc_sc":       1, 
    "output_interval":    1 
  },

  // Define storage locations for json files generated and used
  // during calibration. The calibration-viewer.py program will read
  // this config file and these settings to determine where to look for
  // the json files. dvmdostem will create a directory tree that looks
  // like this:
  //  dvmdostem/
  //  └── calibration
  //      ├── daily
  //      │   ├── year_00000_daily_drivers.text
  //      │   └── year_00001_daily_drivers.text
  //      ├── monthly
  //      │   ├── 0000000.json
  //      │   ├── ...
  //      │   └── 0000011.json
  //      └── yearly
  //          └── 00000.json
  "calibration-IO": {
    "unique_pid_tag": "",
    "caldata_tree_loc": "/tmp"

    // NOTE: It is generally reccomended that the files be kept in the /tmp
    // directory so that the operating system will clean up the files, as the
    // output can be voluminous, especially when generating monthly or daily
    // files. The main reason to have this location configurable is so that
    // we will be able to run dvmdostem on Atlas under the control of PEST and
    // can use the compute node-specific /scratch directories and keep different
    // running instances of dvmdostem from overwriting eachothers json files.
  },
  "stage_settings": {
    "inter_stage_pause": false,
    //Per-stage module settings
    "pr": {
      "env": true,
      "bgc": false,
      "nfeed": false,
      "avlnflg": false,
      "baseline": false,
      "dsb": false,
      "dsl": false,
      //FW_NOTES: Fire will never be on in the pre-run so we don't need a switch?
      "dyn_lai": false
    },
    "eq": {
      "env": true,
      "bgc": true,
      "nfeed": true,
      "avlnflg": true,
      "baseline": true,
      "dsb": false,
      "dsl": true,
      "fire": false,
      "dyn_lai": true
    },
    "sp": {
      "env": true,
      "bgc": true,
      "nfeed": true,
      "avlnflg": true,
      "baseline": true,
      "dsb": false,
      "dsl": true,
      "fire": false,
      "dyn_lai": true 
    },
    "tr": {
      "env": true,
      "bgc": true,
      "nfeed": true,
      "avlnflg": true,
      "baseline": true,
      "dsb": false,
      "dsl": true,
      "fire": false,
      "dyn_lai": true
    },
    "sc": {
      "env": true,
      "bgc": true,
      "nfeed": true,
      "avlnflg": true,
      "baseline": true,
      "dsb": false,
      "dsl": true,
      "fire": false,
      "dyn_lai": true
    }

    // maybe less confusing if these settings are only available from cmd line?
    //"tr_yrs": 109,
    //"sc_yrs": 100

    // ??
    //"restartfile_dir": "DATA/Toolik_10x10_30yrs/" // location for restart-XX.nc file

  },

  "module_settings": {
    "dsb": {
      "fire": {
        // Wildfire ignitions modes: [Note: In development.  Numbers may change!]
        // 0: Default/old: FRI for [PR/]EQ/SP, explicit for TR/SC.
        // 1: Use fire return interval for this stage if fire is on.
        // 2+: Reserved for future use.
        // Fire is alway off in the PR stage and can only be FRI for EQ/SP so no switches are
        // provided for these stages.
        "ignition_tr": 0,
        "ignition_sc": 0,

        // More future controls per stage can go here...
        //"severity_pr":
        //"severity_eq":
        // ...

        //Turn on the process based wildfire model (Reburn: Fireweed + Burnup; provisional parameters).
        //Only read when model_settings.fire = 1. Fork default false = classic severity-class fire.
        //The fire settings that follow only pertain if this switch is set to true.
        "fire_process_wildfire": false,

        //The maximum snow depth (cm) where a fire can start, i.e. the extinguishment limit.  Set to
        //a negative value to ignore snow presence:
        //FW_NOTE: This could be made CMT specific like vsmburn.
        "fire_max_snow": 1.0,
        //Calculate dynamic fuel moisture for dynamic fuel models:
        "fire_dynamic_fuel": true,
        //Should moss be treated as a dead fuel (true) or live fuel (false):
        "fire_moss_as_dead_fuel": true,
        //Calculate the fuel bed depth, AKA delta, (true) or use a fixed depth (false):
        "fire_calculate_delta": false,
        //Ground fire model paramters and settings:
        //The fraction of aboveground fire heat (HPA) that enters the soil:
        "fire_heat_frac_to_soil": 0.25,
        //The fraction of heat lost from the soil:
        "fire_gf_heat_loss_factor": 0.50,
        //The maximum heat penetration depth for the soil surface heat transfer approximation (cm):
        "fire_gf_surface_pd": 1.0,
        //The maximum heat penetration depth for the smoldering heat transfer approximation (cm):
        "fire_gf_smolder_pd": 3.0,
        //The soil layer thickness for the simulation (cm):
        "fire_gf_layer_thickness": 0.1,
        //A temporary parameter to force the fuel model choice:
        //Default value of -1 indicates to ignore the setting.
        "fire_temp_fm": -1,
        //The following parameters to provide alternate meterology at the time of the fire
        //(possibly temporary).
        //Fire wind speed (m/min), -1 to ingnore:
        "fire_windspeed": -1.0,
        //Air temperature at the time of the fire (C), -300 to ignore:
        "fire_tempair": -300.0,
        //Percent relative humidity at the time of fire (%), -1 to ingnore:
        "fire_rh_pct": -1.0,
        //The fraction of dead woody debris that is consumed with fire.  1.0 matches old model behavior.
        "fire_dwd_combust_frac": 1.0
      }
      // Future disturbances go here...
      //"insect": { ... },
      //"thermokarst":{ ... },
    }
  },

  "model_settings": {
    // ===== config_science_carbon.js: carbon science run (feat/hg-panarctic-ready) =====
    // Explicit science switches. The committed defaults stay 0 / off; this file sets them. Both must be 1 together
    // (layer_bookkeep_fix 1 requires layer_n_remap_fix 1, else the model exits FATAL).
    "layer_n_remap_fix": 1,     // layer N follows C in soil layer split/combine (default 0 = legacy remap + CMT06/55 release)
    "layer_bookkeep_fix": 1,    // dynamic soil-layer C/N bookkeeping fixes (default 0 = legacy)
    "hg_tracer": 0,             // Hg OFF for a carbon science run (default is off; stated explicitly). If Hg is ever turned on, an absent hg_t2 means T2, not T3K.
    // Remaining overrides: the Toolik template settings of the completed L runs (runs/SLF/*L, NL_P01_S template) that
    // the 2026-12-08 layer-switch check was made with. They are NOT calibrated for other CMTs/regions; review per site.
    "bnf_asym": 0.6,
    "bnf_const": 0.0,
    "bnf_scheme": 3,
    "energy_diag": 1,
    "eq_nunlim_years": 0,
    "moss_tc_scheme": 2,
    "moss_water_scheme": 1,
    "n_leach_curn_fix": 1,
    "n_leach_fix": 1,
    "org_tc_dry": 0.08571,
    "org_tc_kfrz": 0.5134,
    "org_tc_kunf": 0.27,
    "org_tc_scheme": 1,
    "org_tc_thre_f": 0.1795,
    "org_tc_thre_h": 0.5638,
    "richards_ksat_harmonic": 1,
    "richards_lowsat_deriv_fix": 1,
    "richards_mass_guard": 0,
    "richards_sat_deriv_fix": 0,
    "snowmelt_heat_cap": 1,
    "thermal_solver": 1,
    "thermokarst_c_resp_frac": 0.1,
    "thermokarst_excess_bottom": 2.0,
    "thermokarst_excess_fraction": 0.3,
    "thermokarst_excess_top": 0.3,
    "thermokarst_folr": 0.8,
    "thermokarst_post_drainage": 1,
    "thermokarst_thaw_depth": 1.0,
    "thermokarst_veg_remove_frac": 0.99,
    // ===== end science block; repo config.js model_settings continue below (unchanged except the SCIENCE override lines) =====
    "fire": 0,                          // Reburn fire master switch: 0 (default) = no stage burns, whatever stage_settings
                                        //   X.fire/X.dsb say; 1 = burn in stages with X.fire true (X.dsb if no "fire" key).
    "fire_wiemip_fixes": -1,          // rady/WIEMIP4 robustness changes that act outside fire months too (litter-seeded fibric
                                        //   layer floor 0.5 mm, litterfall C:N guards, prvltrfcn restart read, restart deadc0/mthsdist,
                                        //   moss frootfrac reset): -1 (default) = same as "fire", 0 = pre-merge, 1 = on.
                                        //   docs_src/MERGE_upstream_fire_2026-12-08.md
    "fire_n_redep_fix": 0,              // 0 (default) = legacy; 1 = fire-emitted N re-deposition (BURNAIR2SOILN/12 per month)
                                        //   really enters top-layer soil ORGN. docs/WORK_NOTES_fire_balance.md
    "fire_c_bookkeep_fix": 0,           // 0 (default) = legacy; 1 = standing-dead C/N fall/burn bookkeeping fixes (C, N close).
                                        //   See docs/WORK_NOTES_reburn.md.
    "monthly2daily_mean_preserving": false, // false (default) = legacy monthly->daily interpolation (bit-identical);
                                        //   true = mean-preserving (Killworth 1996), daily means == monthly input. docs/moss_dyn_worknotes.md s.12
    "thermokarst": 0,                   // RTS master switch: 0 (default) = off, legacy (nothing RTS read, run or written);
                                        //   1 = retrogressive thaw slumps from IO.hist/proj_exp_thermokarst_file (tr, sc).
                                        //   Sub-keys thermokarst_* / rts_* read only when 1. docs/WORK_NOTES_rts.md
    "rts_regrow_n_rate1": 2.2,          // RTS floor N supply, gN/m2/yr (Pizano et al. 2014; v0.3 default). Read only when thermokarst = 1.
    "rts_regrow_t_active": 1.0,         // RTS active phase before stabilization, yr (v0.3 default; not a Pizano value).
    "cell_timelimit": 0, //Run time limit per cell in seconds. 0 for no limit.
    "dynamic_lai": 1,                   // from model (1) or from input (0)
    "n_rootless_fix": 2,                // N1 fix (v5o default 2; 0 = legacy: rootless-layer net mineralisation N lost)
    "n_som_move_fix": 1,                // N2 fix (v5o default 1; 0 = legacy: SOM N moved shallow->deep overwritten)
    "n_safetynet_conserve": 1,  // SCIENCE override (repo config.js default: 2)
                                        //   2 = L1 + exact double-precision soil accumulation). docs/WORK_NOTES_safetynet_conserve2.md
    "deep_carbon": 1,                   // deep soil C burial (deep_carbon_v2 scheme; default 1; 0 = legacy v5q burial, bit-identical)
    "rhmoistfrozen_override": {},     // per-CMT override of cmt_bgcsoil rhmoistfrozen, e.g. {"70": 0.0}; {} (default) = parameter files. docs/WORK_NOTES_rhmoistfrozen_override.md
    "moss_dyn": 0,                    // live moss: 0 legacy static 0.01 m (default), 1 regrowth dmax*t/(t+moss_t_half) after fire/RTS, 2 from moss PFT C / (moss_bulkden*moss_cfrac); moss_dmax -1 = DOS-TEM 0.04 upland / 0.06 lowland by drainage class, moss_min_thick 0.001; moss_tc_scheme 1 = Chadburn 2015 moss conductivity, 2 = Johansen/Farouki (moss_tc_ksolid 0.25) (0 default); moss_water_scheme 1 = own moss water/ice (Chadburn 2015 Eq. 1, moss_thetasat -1 = porosity, frozen-moss refreeze; needs thermal_solver 1; forces richards_infil_fix 1 + richards_dt_fix 1). docs/moss_dyn_worknotes.md
    "n_nonvasc_extract": 1,             // N3 fix (v5o default 1; 0 = legacy: moss N uptake not extracted from soil)
    "daily_c_split": 0,                 // v5p: statistical daily split of the monthly C fluxes, output only (0 off, 1 on; the *_DS outputs need 1)
    "baseline_start": 1901,  // SCIENCE = repo config.js default 1901 (Toolik-template 1940 override dropped, Elchin 2026-12-09)
    "baseline_end": 1931,  // SCIENCE = repo config.js default 1931 (Toolik-template 1970 override dropped, Elchin 2026-12-09)
    // Wetland bundle (regional_wetland_deepc merge, phase 3). OFF by default; enabled = false is
    // bit-identical to the pre-merge fork. The old flat keys "ch4", "run-on", "groundwater"
    // are deprecated aliases (used only if this block is absent).
    "wetland": {
      "enabled": false,                       // master switch
      "ch4": true,                            // CH4 production/oxidation/transport (only if enabled)
      "run_on": false,                        // run-on hydrology (only if enabled)
      "groundwater": false,                   // calibrated groundwater recharge (only if enabled)
      "cmts": [6, 31, 32, 55, 61, 75, 92, 93],// CMTs treated as wetland
      "interception_scheme": 0,               // 0 = legacy/v5q interception (all cohorts); 1 = upstream CLM5-style formula
      "runon_energy_mode": 0,                 // 0 = legacy (recycle own runoff, puddle has no heat). 1 = no self-recycle; run-on/puddle carry energy at max(Tair, 0 C) only when runon_status is true; puddle ice is in the water budget and the restart
      "ch4_conserve": 0,                      // 0 = legacy CH4 bookkeeping. 1 = full-day dt, FV-CN diffusion, positivity limiter, fluxes scaled
      "ch4_daily": 0,                         // 0 = CH4Flux in the monthly loop (end-of-month state every day). 1 = daily env loop
      "reco_ch4ox_output": 0,                 // output only. 0 = legacy (CH4 oxidation CO2 not in RH/RECO/NEE). 1 = add oxidation CO2. 2 = also add CH4 efflux
      "keep_expelled_water": 0,               // 0 = legacy (freeze-expansion / organic-shrink water leaves as qdrain). 1 = poorly drained wetland-CMT cells keep it (soil, else puddle, else qover)
      "ch4_legacy_limiter": 0                 // 0 = legacy CH4Flux. 1 = positivity limiter on layer CH4 sinks + wtlayer resolved before the layer loop (ch4_conserve 0 only; see docs/ch4_legacy_limiter.md)
    },
    // thermal_solver defaults to 0 (legacy Stefan/CN). With thermal_solver = 1,
    // thermal_substeps defaults to 4 (Elchin, 2026-11-10); allowed 1, 2, 4, 8, 12, 24 or 48.
    // Do not set thermal_substeps with thermal_solver = 0 (FATAL unless it is 1).
    // richards_dt_fix defaults to 0 (legacy, bit-identical) in the code and in this
    // production template. For new-solver work and the Stage E baseline set it to 1
    // explicitly (Elchin, 2026-11-10); production legacy stays 0 until recalibration.
    // New-solver example (do not uncomment in this production template):
    // "thermal_solver": 1,
    // "thermal_sfcc": 1,
    // "thermal_substeps": 4,
    // "richards_dt_fix": 1
    // snowmelt_heat_cap (thermal_solver 1 only; default false = legacy, bit-identical): true = radiation/SEB
    // snow-melt energy goes to snow cold content + melt (top down), capped at what the pack can take; the rest
    // is returned to the surface (energy_daily.csv mdir,mcc,mmelt,mret). docs/WORK_NOTES_snowmelt_heat_cap.md
    // snow_thermal_closure (thermal_solver 1 only; default false = legacy, bit-identical): true = after the thermal
    // solve, snow cells whose layer enthalpy differs from the solver's are re-equilibrated at the solver's enthalpy
    // (energy_daily.csv snleak,snleak_n). snow_enth_trace (thermal_solver 1 only; default 0): 1/2 = print snow cells at
    // four phases of the daily thermal step to stderr (days with |res| > 1e3 J m-2 / every day); logging only.
    // docs/WORK_NOTES_snow_thermal_closure.md
    // frozen_layer_liq_cap (default 0 = legacy): 1 = liquid in partly frozen layers limited to the
    // pore space left by ice (validity check + Richards groundwater input)
    // RTS CH4 (thermokarst = 1 and "thermokarst_ch4": true only): "thermokarst_ch4_scheme" 1 = scheme (a)
    // reduced form (default), 2 = scheme (b) per-layer CH4 pool (rts-ch4-b). See docs_src/rts_ch4.md.
    // snow_empty_cleanup defaults to 0 (legacy, bit-identical): 1 removes emptied snow layers
    // (no ice/liquid, zero thickness) at the end of each day's snow update, both solvers.
//    //"dynamic_climate": 0,
//    //"varied_co2": 0,
//    //"fire_severity_as_input": 0,    // fire sev. as input or ??
//    //"output_starting_year": -9999
  }

//  "output_switches": {
//    "daily_output": 0,
//    "monthly_output": 0,
//    "yearly_output": 1,
//    "summarized_output": 0,
//    "soil_climate_output": 0
//  }
}
