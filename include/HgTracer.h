#ifndef HGTRACER_H_
#define HGTRACER_H_
// Mercury (Hg) tracer that follows carbon (model_settings.hg_tracer, default 0 = off, nothing runs).
// Diagnostic only: it reads the C pools and C fluxes and never writes them, so C/N/water/energy are
// bit-identical with the switch on or off. See docs_src/WORK_NOTES_hg_tracer.md.
//
// Refs:
//   Schaefer et al. 2020, Nat. Commun. 11, 4650, doi:10.1038/s41467-020-18398-5 (SiBCASA-Hg: Hg moves
//     with every C transfer; of the Hg released by decay 16% evades as Hg(0), 1.5% is exported, the rest
//     re-binds to the soil organic matter of the same layer).
//   Schuster et al. 2018, GRL 45, 1463, doi:10.1002/2017GL075571 (RHgC median 1.6 ug Hg / g C).
//   T0 inventory (docs_src/HG_T0_inventory.md, Azaroff et al. 2026 synthesis, doi:10.17043/azaroff-2026-
//     permafrost-mercury-1): organic-horizon RHgC 0.32-0.35, mineral 0.97-1.69 (synthesis median 1.47).
//   Obrist et al. 2017, Nature 547, 201, doi:10.1038/nature22997; Olson et al. 2018, GBC 32, 1058 (tundra veg.
//     THg ~20-60 ng/g dry mass -> ~0.05-0.1 ug Hg / g C at 0.45 g C / g; doi:10.1029/2017GB005840).
//   Thompson et al. 2025, ES&T 59, 19457, doi:10.1021/acs.est.5c04510 (soil %MeHg 0.1 plateau, 0.7 bog,
//     2.0 fen) for the MeHg index (hg_mehg).
//
// T1b additions (2026-11-23): Hg spin-up (hg_spinup), deposition time series (hg_dep_file), optional
// downward leaching of decay-released Hg (hg_f_leach), and a lower default evasion fraction:
//   hg_f_evade 0.16 (Schaefer 2020, from GTMM / Smith-Downey et al. 2010, temperate soils) -> 0.02. At
//   Toolik, Obrist et al. 2017 (doi:10.1038/nature22997) measured a year-round net Hg(0) sink (6.5 +- 0.7
//   ug/m2/yr) with soil pore-air Hg(0) below the atmosphere; Olson et al. 2018 note "almost no Hg
//   re-emission" there; Lim et al. 2020 (BG 17, 3083) attribute the Toolik sink vs. a net Hg(0) source at a
//   warmer boreal mire (Degero, Osterwalder et al. 2018) to a climate control on re-emission.
//   Deposition (hg_dep_file, CSV): Hg(II) wet + Hg(II) dry + non-vegetation (soil/snow) Hg(0) uptake to the
//   top soil layer, plus veg_scale, a multiplier of the vegetation uptake (atmospheric Hg(0) relative to the
//   present day). See config/hg_deposition_toolik_obrist2017.csv.
//   Spin-up (hg_spinup = 1): after hg_spinup_cycle full years from the C x RHgC initialization, the affine
//   map of those years' tracer steps (Hg_end = M Hg_start + b; exact, the step is linear in Hg) is raised
//   to the power hg_spinup_years / hg_spinup_cycle and applied: the state after hg_spinup_years years of
//   repeating that C cycle and deposition (Schaefer 2020 used a 5000-yr spin-up). Booked as cum.spin.
//   Deposition and unassigned Hg go to the top soil layer that holds SOM C (the moss layer usually has
//   none), so Hg cannot pile up in a layer without C turnover. HG_DIAG (env) prints a replay check.
//
// T1c additions (2026-11-23): downward transport of dissolved Hg (hg_transport, default 1 with the tracer),
// spin-up on by default with the tracer (hg_spinup 1), GEOS-Chem site deposition files.
//   Once a month (a C-neutral sub-step, recorded for the spin-up like every other step; any geometry) the
//   Hg of each unfrozen layer partitions between the solid phase M (kg/m2: organic matter = C / 0.5;
//   mineral (1 - porosity) dz 2650 kg/m3) and the layer water liq (L/m2) with Kd (L/kg); the dissolved
//   (DOM-bound) part leaves with the model's lateral layer drainage (export, HG_DRAIN) and moves down with the
//   percolating water (see transport_; frozen layers stop the water). Hg reaching the bottom is not lost: the
//   vertical flux is zero at the frost table / bottom of the column (it can only leave by lateral drainage,
//   HG_DRAIN). Kd: mineral 10^3.8 L/kg (Allison & Allison 2005, EPA/600/R-05/074, soil Hg(II) median,
//   range 10^2.2-10^5.8); organic 10^3.3 calibrated to the Toolik organic-horizon Hg:C (0.29-0.41).
//   hg_spinup_cycle default 10 years (was 1): a single recorded year can have almost no transport (snowmelt
//   on frozen ground, dry summer), and the 5000-yr jump would then carry that year's state.
//
// T1d (2026-11-24): spin-up closure (hg_spinup_closure, default 0). The recorded C cycle is not periodic (layer
//   C drifts, organic layers thin or thicken, layers are re-divided, the layer count may differ at the two
//   ends), so the jump closes the record with a map from its end geometry back to its start geometry:
//   Hg (and MeHg) mass moved within each horizon, organic layers by relative depth in the organic horizon and
//   mineral layers by depth below the organic-mineral interface (depth_map_). The repeated map
//   start -> cycle -> end -> closure -> start is then periodic, the jump ends with one plain cycle in the
//   current geometry, and the first hg_spinup_cycle years are always usable (no layer-count condition).
//   Validated against explicit 300- and 1000-yr spin stages (WORK_NOTES 10). Defaults recalibrated:
//   hg_f_export 0.005 (was 0.015), hg_k_meth_ch4 3250, hg_k_meth_proxy 87.
//
// Units: C in g C/m2, Hg and MeHg in ug/m2, ratios in ug Hg / g C, fluxes per model month.
//
// Pools (parallel to C): live vegetation per PFT x {leaf, stem, root}; standing dead per PFT; woody
// debris; one Hg pool per soil layer (pool-weighted: the 4 SOM pools of a layer share its Hg:C ratio).
//
// One generic step (hgtr::step) is applied around every model sub-step that moves C (environment with
// daily CH4, ground re-division, BGC, fire, RTS) from C snapshots before (a) and after (b) plus the
// sub-step's external C fluxes (Flux):
//   1. inputs: NPP > 0 of each PFT part carries r_leaf/r_stem/r_root (atmospheric Hg(0) uptake);
//      optional direct soil deposition hg_dep_soil (ug/m2/yr) to the top soil layer in the BGC step.
//   2. decomposition (RH, CH4 production, woody debris RH) of a pool releases C x (Hg:C of the pool);
//      f_evade of it evades, f_export is exported, the rest stays in the pool (re-binding);
//      DOC loss exports its Hg.
//   3. internal transfers: dC_int = C(b) - C(a) - inputs + outputs for each pool. Pools that lost C
//      (donors: litterfall, standing dead fall, burned / slumped material, ...) put Hg at their Hg:C ratio
//      into one pot; aggregate sinks (fire emission, RTS lateral export, RTS respiration) take their
//      C share of the pot; the rest goes to the pools that gained C (receivers) in proportion to dC_int.
//   4. soil geometry change (layer split/combine, burn, slump): the soil column is re-mapped bottom-up
//      on cumulative C (uniform Hg:C within an old layer); a net soil C loss is taken from the top, a net
//      gain is added on top as a receiver.
// The step is exactly conservative: total Hg change = uptake + deposition - evasion - export - fire.
// C that leaves a donor with no receiver or sink leaves its Hg behind (concentration rises), C that
// appears in a receiver with no donor brings no Hg (dilution); both are reported as unexplained C.
//
// MeHg index (hg_mehg = 1, needs hg_tracer = 1): per soil layer, no feedback on Hg or C:
//   P = k_meth x Hg x A x q10_meth^((T - t_ref)/10),   kd = k_demeth x q10_demeth^((T - t_ref)/10)
//   A = anaerobic C turnover fraction of the month: CH4 production / layer C where the CH4 module is on
//       (cd.ch4_on), else saturated fraction (water table) x RH / layer C (proxy); separate k_meth for
//       the two drivers (k_meth_ch4, k_meth_proxy).
//   MeHg(t+1) = Meq + (MeHg(t) - Meq) exp(-kd), Meq = P / kd, capped at the layer Hg.
// T2 phase 1 (hg_t2 = 1, needs hg_tracer = 1; docs_src/HG_T2_design.md). Default (2026-12-08): an absent hg_t2 means
// hg_t2 = T2_DEFAULT = 1 when hg_tracer = 1 (with the phase-5 preset, hg_t2_preset default 1), and is inert (0) when
// hg_tracer = 0, so the Hg-off default is unchanged. hg_t2 = 0 gives T1. An explicit hg_t2 = 1 without the tracer is an error:
// atmosphere-surface interface. Diagnostic like T1 (reads LAI, snow, water and radiation; writes nothing).
//   Foliar uptake (hg_t2_foliar, ORCHIDEE-Hg v1.0 stomate_Hg.f90 l.1046-1056): leaf Hg input of PFT p =
//     hg_fol_scale x f_fix(LAI_p) x vegcov_p x (1 - f_snow) x (dry Hg(0) + dry Hg(II)), f_fix = hg_fol_fmax x
//     min(1, LAI / hg_fol_lai) (0.25, 1.25), canopy total capped at 1; replaces the leaf NPP x hg_r_leaf uptake
//     (stem / root keep NPP x ratio). The intercepted dry Hg(II) leaves the ground deposition; the non-fixed dry
//     Hg(0) is re-emitted (GEOS-Chem dry Hg(0) is gross; not booked).
//   Wet deposition by precipitation (hg_t2_wetprec): month = annual x P_month / P_year.
//   Snowpack Hg (hg_t2_snow): Hg(II) on the snow-covered fraction f_snow = min(1, SWE / hg_swe_full) goes to the
//     snow pool; photoreduction of its photic part min(1, hg_snow_photic / z_snow) at hg_snow_kred x 24 <cos Z>
//     (ORCHIDEE l.845-849, 0.090 /h x cos zenith) -> evasion; release with melt (to the top C soil layer) and
//     sublimation (to the air) in proportion to melt, sublimation and SWE (ORCHIDEE l.1018-1020).
//   Photoreduction of ground Hg(II) (hg_t2_photored, default 0): hg_pr_a exp(-hg_pr_b SW) (ORCHIDEE l.852).
//   Booking: foliar -> uptake; Hg(II) to ground + snow and the soil Hg(0) sink -> dep; photoreduction and
//   snow sublimation -> evasion. The snow pool is part of the total, the restart (layout v3) and the spin-up
//   vector, so the step stays affine in Hg and exactly conservative.
// T2 phase 2 (hg_t2_diss = 1, needs hg_t2 = 1; default 0; docs_src/HG_T2_design.md section 3): explicit dissolved
// pool diss[l] (ug/m2, not part of soil[l], the sorbed Hg). Decay-released Hg that does not evade goes to diss of its
// layer (hg_f_export is not used: the export is explicit). Once a month (transport sub-step, C-neutral) the month's
// days are stepped with the model's daily water (Soil_Env qinfl, qover, Richards layer_drain) and daily layer liq / ice:
//   sorption  diss += (phi (soil + diss) - diss) (1 - exp(-1 day / hg_tau_sorb)), phi = liq / (liq + Kd M)
//             (Kd: hg_t2_log_kd_org / hg_log_kd_min, M as T1c; moss layers, which carry no soil C: M = dz x
//             hg_t2_rho_moss, the moss dry bulk density, phase-2 refit WORK_NOTES_hg_t2 section 2);
//   overland  diss of the layers starting above hg_z_runoff (ORCHIDEE 4.5 cm) x qover / (qover + their liq) -> export;
//   lateral   diss_l x layer_drain_l / liq_l -> export (drainage);
//   vertical  diss_l x hg_v_adv x q_l / liq_l to the layer below, q_l as T1c (infiltration not drained laterally,
//             removed linearly with depth; zero at the frost table); overland, lateral and vertical fractions act
//             together on the day's diss (no ordering bias), their sum capped at 0.9;
// then cryo/bioturbation of the sorbed Hg in the thawed zone (ORCHIDEE cryoturbate_Hg): D = hg_d_cryo (1 - z / hg_z_cryo)
//   + hg_d_bio (m2/yr), explicit, flux = D dt (c_l - c_l+1) / dz_mid with c = Hg / dz, coefficient capped at 0.25 dz.
// A geometry change (re-division, burn, slump) re-sorbs diss into soil first (diss re-equilibrates within days).
// All coefficients come from water, ice, C and geometry: the step stays affine in Hg (diss is in the spin-up vector).
// T2 phase 3 (docs_src/HG_T2_design.md section 3, WORK_NOTES_hg_t2 section 3), all with hg_t2 = 1, default off:
//   hg_t2_evasion = 1: the re-emitted fraction of decay-released Hg becomes per layer
//     hg_fd x (1 - f_snow) x [T_layer > 0] x exp(-z_mid / hg_ev_z) (woody debris: z = 0, air T; with a geometry change the
//     decomposition-weighted mean), replacing hg_f_evade; the soil Hg(0) sink (hg0_soil column) becomes a process
//     ground sink hg_v_ground x GEM x veg_scale x seconds, all months (Obrist 2017: winter net Hg(0) uptake under snow).
//   hg_t2_foliar = 2 (D3): leaf uptake = stomatal Hg(0) from the PFT's GPP (Medlyn g_sw = 1.6 m A / c_a, Hg(0)
//     diffusivity scaling, molar air density from air T, CO2 of the month; CLM5-Hg, Yuan et al. 2023) x GEM x veg_scale
//     x hg_gs_eff, plus the LAI interception of dry Hg(II) (phase 1); hg_t2_foliar = 1 keeps the LAI scheme.
//   hg_t2_meltroute = 1 (with hg_t2_diss): the month's snowmelt Hg (State::mpend, in the spin-up vector) is delivered by
//     the transport sub-step day by day with the day's melt; the share qover / (qover + qinfl) of the day leaves as
//     overland flow (export), the rest enters the top layer's dissolved pool.
//   Coefficients come from C, GPP, water, snow and temperature only: the step stays affine and exactly conservative.
// T2 phase 4 (docs_src/HG_T2_design.md section 3, WORK_NOTES_hg_t2 section 4), all with hg_t2 = 1, default off:
//   hg_fire_ash > 0: of the fire-emitted Hg that came from burned soil (the soil donors' share of the step's pot), the
//     fraction hg_fire_ash stays in the ash / char on the new top C layer (HG_ASH, internal); burned vegetation, standing
//     dead and woody debris Hg is all emitted (Friedli et al. 2001).
//   hg_t2_rts = 1: RTS particulate export: the slumped material's Hg leaves as particulate export (HG_PARTIC, part of
//     HG_EXPORT), including the Hg of the RTS-respired C share that is not re-emitted (T1 returned it to the column).
//   hg_wash > 0: canopy wash-off: the share hg_wash x P_rain / (P_rain + hg_wash_pref) of the month's canopy-intercepted dry
//     Hg(II) goes to the ground with the throughfall instead of the leaves (HG_WASH, part of HG_DEP).
// D7 (T2): hg_snow_sublim_loss = 0 (default): Hg of sublimated snow stays in the pack (concentrates) and leaves with
// the melt (release fraction melt / (melt + SWE)); 1 = ORCHIDEE (sublimation share lost to the air).
// T2 phase 5b (docs_src/HG_T2_design.md section 18, WORK_NOTES_hg_t2 section 6), all need hg_t2 = 1:
//   hg_t2_kdsplit = 1 (with hg_t2_diss): humic (deep organic, type 2) layers sorb with log10 Kd = hg_t2_log_kd_org +
//     hg_t2_dlog_kd_hum; moss and fibric (shallow) layers keep hg_t2_log_kd_org (decomposed humic peat binds Hg(II) to more
//     reduced-S sites per unit C than fibric moss litter: Skyllberg et al. 2003 Environ Sci Technol 37:2048, Grigal 2003).
//   hg_t2_xpath = 1 (with hg_t2_diss): explicit export path. Of the dissolved Hg leaving the organic layers above the first
//     mineral layer by overland flow (incl. the melt overland share) or lateral drainage, the fraction hg_f_conn reaches the
//     stream (export); the rest is re-sorbed along the hillslope / riparian flow path, booked into the dissolved pool of the
//     first mineral layer (HG_DOWN; a 1-D stand-in for flow-path retention, e.g. INCA-Hg / Futter et al. 2012).
//   hg_t2_snowsink = 1 (with hg_t2_evasion): the ground Hg(0) sink of the snow-covered fraction f_snow uses its own
//     deposition velocity hg_v_snow (net Hg(0) uptake through the snowpack into the soil, Obrist et al. 2017: 37 % of
//     the annual net uptake in Oct-May): sink = GEM x veg_scale x s x ((1 - f_snow) hg_v_ground + f_snow hg_v_snow).
//   hg_t2_preset (default 1, acts only with hg_t2 = 1): the absent hg_t2 settings take the phase-5 calibrated values
//     (Params::t2_preset_); hg_t2_preset = 0 keeps the component defaults (all T2 options off). The T1 / Hg-off paths
//     (hg_t2 = 0) never read these. T2-only copies hg_t2_r_stem, hg_t2_r_root, hg_t2_k_meth_proxy replace hg_r_stem,
//     hg_r_root, hg_k_meth_proxy when hg_t2 = 1 (giving the T1 names with hg_t2 = 1 is an error); phase 5d adds
//     hg_t2_k_meth_ch4 (replaces hg_k_meth_ch4, default the same 3250).
//   hg_t2_mehg_preset = 2 (D5, 2026-12-16): T3K preset = 1 plus the absent T3K keys (t3k_fill_ below).
//     DEFAULT (2026-12-16): absent with hg_tracer = 1, hg_t2 on and hg_mehg = 1 -> 2 (MEHG_PRESET_DEFAULT); give 0 for the old default.
//   hg_t2_mehg_preset (phase M5, default 0 = off; needs hg_mehg = 1 and hg_t2 = 1): 1 = the absent MeHg settings take the
//     phase-M4 calibrated MeHg-on values (Params::t2_mehg_preset_, run M4V1; WORK_NOTES_hg_t2 sections 16-17), applied after
//     the hg_t2 preset; explicit settings still win, and preset options whose prerequisite was switched off follow it.
//   hg_t2_doc (DOC step 1, default 0 = off; needs hg_t2 = 1, hg_t2_diss = 1, hg_transport = 1): 1 = diagnostic DOC pools in
//     the organic layers (DocState, doc_geom / doc_days; outputs HG_DOC*), never removed from soil C, no Hg effect alone.
//     Parameters hg_doc_fp, hg_doc_tau, hg_doc_q10, hg_doc_frz, hg_doc_vadv, hg_doc_fconn, hg_doc_minsink, hg_doc_cmin,
//     hg_doc_cmax; hg_doc_dump = 1 writes the daily DOC drivers to output_dir/hg_doc_dump.txt (tr / sc stages; output only).
//   hg_t2_doc_hg (DOC step 1, default 0; needs hg_t2_doc = 1): 1 = the organic-layer Kd of the dissolved-Hg sorption is
//     scaled by (hg_doc_cref / c_DOC)^hg_doc_beta with the day's DOC concentration (beta 0 = identical to off).
//     hg_doc_cref = -1: site-normalised reference = running mean (e-folding hg_doc_crefyr years, previous months) of the
//     flow-weighted DOC concentration of the water leaving the organic layers (timing-only coupling; D1b).
//     docs_src/DOC_EXPORT_step1_design.md, WORK_NOTES_hg_t2 section 19.
//   DOC step 2 (docs_src/DOC_EXPORT_step2_design.md, WORK_NOTES_hg_t2 section 20; all default 0 = off, bit-identical):
//   hg_doc_c_loss (needs hg_t2_doc = 1, hg_doc_fp <= 1): 1 = the DOC is a real C flux (design E1, partition): its production is
//     hg_doc_fp x the layer CO2 decomposition (CH4 production excluded) and is not CO2; its mineralised and sunk parts are
//     (hg_doc_c_sink 0). RHSOM (monthly and yearly) and NEP change by -(production - mineralised - sunk) = -(export +
//     retained + pool change); the SOM pools are not touched. Outputs DOCLOST (= soi2l.doclost: export + retained),
//     DOCPOOLC (pool, a C-closure term), DOCRHADJ. hg_doc_c_sink and hg_doc_n_loss: only 0 (C only, DON implicitly mineralised).
//   hg_t2_doc_hglim (needs hg_t2_doc = 1): 1 = the daily Hg(II) leaving a DOC layer with each water flux (overland, lateral,
//     vertical) is at most hg_doc_eps x the layer Hg(II):C x the DOC carried by that flux (Akerblom et al. 2008 epsilon;
//     MeHg keeps its Kd path); withheld Hg stays dissolved in the layer (HG_DOCCAP). hg_doc_capmoss = 1: also on moss layers
//     (no DOC there: their Hg(II) leaves only with the MeHg). The cap is a min, so the step is no longer linear in Hg.
//   hg_doc_kdoc (L/kg OM, needs hg_t2_doc = 1): DOC sorption to organic matter; only the dissolved share liq / (liq + kdoc M)
//     (M = soil C x 2e-3 kg OM) moves and sets the concentration; mineralisation acts on the whole pool.
// Re-emission fix R (docs: ~/tem-dev/hg_t2/doc_export/HG_REEMISSION_fix_design.md, WORK_NOTES_hg_t2 section 21), all need
// hg_t2_evasion = 1, default off (bit-identical): the re-emitted fraction of decay-released Hg (fev_layer) is multiplied by
//   G = g_light x g_air(layer) x g_T(layer), clamped to 1 - hg_f_export:
//   hg_t2_ev_light = 1: g_light = (1 - hg_ev_wl) + hg_ev_wl x tau / hg_ev_tauref, tau = exp(-sum_p klai_p LAI_p vegcov_p) over
//     the vascular PFTs (nonvascular = 0) of the month (canopy shading of the ground: Choi & Holsen 2009 Environ Pollut 157:592;
//     photo-reduction drives soil Hg(0) emission: Moore & Carpi 2005 JGR 110 D24302). Woody debris: g_light only.
//   hg_t2_ev_air = 1: g_air = (D / hg_ev_dref)^hg_ev_air_b, D = eps^(10/3) / phi^2 (Millington & Quirk 1961), eps = phi -
//     theta_liq - theta_ice of the layer (monthly liq / ice, porosity): wet and frozen layers re-emit less (soil-air diffusion).
//   hg_ev_q10 != 1: g_T = hg_ev_q10^((T_layer - hg_ev_tref) / 10) (optional; not used in the calibrated set).
//   HG_SOILEV0 = re-emission with G = 1 (G_eff = HG_SOILEV / HG_SOILEV0); HG_GTRANS = tau (sum of the monthly values).
//   Coefficients come from vegetation, water and temperature only: the step stays affine and exactly conservative.
// Depth-dependent evasion B (docs: ~/tem-dev/hg_t2/evasion_depth/EVASION_DEPTH_design.md, WORK_NOTES_hg_t2 section 23),
// default off (bit-identical); hg_t2_ev_diff = 1 needs hg_t2_evasion = 1 and excludes hg_t2_ev_air:
//   Hg(0) made in layer l diffuses to the surface or is lost to a first-order soil sink k (oxidation / sorption; soil air
//   is depleted in Hg(0): Obrist et al. 2014 ES&T 48:2242, 2017 Nature 547:201). Monthly steady state, layered (WKB):
//   escape P_l = exp(-(sum_{j<l} dz_j / L_j + dz_l / (2 L_l))), L = sqrt(Deff / k), measured from the surface;
//   Deff = hg_ev_d0 (T/296.15 K)^1.81 tau(eps) + hg_ev_dwh tau(theta) (gas + dissolved path; D0 Koster van Groos et al.
//   2014, Dw / H Kuss et al. 2009 / Andersson et al. 2008), tau(x) = 0.66 x (x / phi)^3 (the CH4 module's form, hg_ev_tort
//   1; 0 = Millington-Quirk x^(10/3) / phi^2), eps = phi - theta_liq - theta_ice (ice blocks). k = Deff_ref / hg_ev_lref^2
//   at a reference fibric layer (phi 0.95, theta 0.35, eps 0.6, 5 C). The ordinary re-emitted fraction becomes
//   hg_fd (1 - f_snow) [T > 0] P_l x g_light (replaces exp(-z / hg_ev_z); woody debris P = 1). hg_t2_ev_diff_thaw = 1
//   (needs hg_t2_ev_diff and hg_t2_thawrel; excludes hg_t2_thaw_evz): thaw layers re-emit hg_f_thaw_evade x P_l.
//   Outputs: HG_SOILEV0 (today's law), HG_EVPESC (decay-weighted P), HG_EVPESCL (P by layer = soil-air Hg(0) / GEM of a
//   source-free column, by reciprocity). Coefficients from water, ice, T and geometry only: the step stays affine.
//   All new coefficients come from water, snow, geometry and type only: the step stays affine and exactly conservative.
// FCONN F2 (docs_src/FCONN_design.md, WORK_NOTES_hg_t2 section 28), default off (bit-identical); needs hg_t2 = 1, hg_t2_xpath = 1:
//   hg_t2_fconn_trait = 1: the flow-path share of the month is f = clamp(hg_f_conn x x^hg_fconn_b, hg_fconn_min, hg_fconn_max)
//   instead of the constant hg_f_conn (hg_fconn_b 0, the default, gives f = hg_f_conn exactly, i.e. the T3K model bitwise).
//   hg_fconn_mode 1 (flow-path depth): x = phi / hg_fconn_phiref, phi = z_org / max(z_org, z_thaw): z_org = top of the first
//     mineral layer, z_thaw = thaw_depth() (monthly maximum of the daily thaw depth); phi = 1 while the thaw stays in the
//     organic layers (organic-rich flow paths: MacLean et al. 1999, Petrone et al. 2006, Quinton & Marsh 1999, Koch et al. 2013).
//   mode 2 (sensitivity): phi = month mean of clamp((z_org - z_wt) / z_org, 0, 1), the saturated share of the organic layers
//     (daily water table, Flux::d_wt); x = phi / hg_fconn_phiref.
//   mode 3 (sensitivity): x = sin(cell slope) / sin(hg_fconn_slope_ref) (static; slope already drives Richards lateral drainage).
//   Outputs (switch on only): HG_FCONN (export-weighted f of the month / year; plain mean when nothing left the organic
//   layers), HG_FCPHI (mean phi or x), HG_RETAIN (Hg retained on the flow path, part of HG_DOWN). Geometry / water only: affine.
// T2 phase 5c (docs_src/HG_T2_design.md section 20, WORK_NOTES_hg_t2 section 8), needs hg_t2_xpath = 1:
//   hg_t2_deeproute = 1: the share hg_f_deep of the Hg retained on the flow path (1 - hg_f_conn of the organic-layer
//     overland / lateral / melt-overland export) goes to the dissolved pool of the layer containing depth hg_z_deep (m)
//     instead of the first mineral layer (never above the first mineral layer; the deepest layer if the column is
//     shallower). With hg_z_deep below the active layer the retained Hg sorbs in frozen mineral soil, outside the monthly
//     cryo/bioturbation of the thawed zone, so it is not mixed back into the organic layers (phase 5b, P5H): a 1-D stand-in
//     for retention at the base of the active layer / transient layer and its incorporation into permafrost (Schuster et
//     al. 2018; Olson et al. 2018). Booked in HG_DOWN like the phase-5b retention. Geometry only: affine, conservative.
#include <cmath>
#include <string>
#include <algorithm>
#include <vector>
#include <fstream>
#include <sstream>
#include <json/json.h>
#include "cohortconst.h"
#include "layerconst.h"

namespace hgtr {

struct Params {
  int    tracer     = 0;      // hg_tracer: 0 off (default), 1 on
  double r_org      = 0.35;   // hg_r_org: initial RHgC of moss/fibric/humic layers (T0 Toolik-region organic median)
  double r_min      = 1.47;   // hg_r_min: initial RHgC of mineral layers (T0 synthesis mineral median)
  double r_leaf     = 0.07;   // hg_r_leaf: RHgC of new leaf tissue (NPP), ~30 ng/g dry mass
  double r_stem     = 0.02;   // hg_r_stem: RHgC of new stem tissue (wood ~5-10 ng/g)
  double r_root     = 0.07;   // hg_r_root: RHgC of new root tissue
  double f_evade    = 0.02;   // hg_f_evade: fraction of decay-released Hg that evades (0.16 Schaefer 2020; 0.02: Obrist 2017 Toolik net Hg(0) sink, see top)
  double f_export   = 0.005;  // hg_f_export: fraction of decay-released Hg exported (Schaefer 2020: 0.015). T1d: 0.005, since
                              // dissolved export now leaves explicitly with the drainage (hg_transport); keeps TVC export
                              // within the pan-Arctic river yields 0.8-4.0 ug m-2 yr-1 (Zolkos 2020), see WORK_NOTES 10
  double f_leach    = 0.0;    // hg_f_leach: fraction of decay-released Hg moved to the next soil layer down (DOC-bound), bottom -> export
  // T1c downward transport of dissolved (DOM-bound) Hg with the percolating soil water, once a month, any
  // geometry: Hg leaving layer l = q_l * Hg_l / (liq_l + Kd * M_l) (Kd partitioning between the solid phase
  // M_l (kg/m2) and the layer water liq_l (L/m2)); q = infiltration at the top -> drainage at the bottom of the
  // thawed zone (linear in depth); Hg leaving the deepest thawed layer leaves with the drainage (export).
  int    transport  = 1;      // hg_transport: 1 on (with hg_tracer), 0 off
  double log_kd_org = 3.3;    // hg_log_kd_org (log10 L/kg): organic layers; calibrated (T1c) to the Toolik organic-horizon Hg:C 0.29-0.41
  double log_kd_min = 3.8;    // hg_log_kd_min (log10 L/kg): mineral layers; Allison & Allison 2005 soil Hg(II) median 3.8 (2.2-5.8)
  double dep_soil   = 0.0;    // hg_dep_soil: constant deposition to the top soil layer (ug/m2/yr); fallback without hg_dep_file
  std::string dep_file;       // hg_dep_file: optional CSV deposition series (see dep_at); "" = constant hg_dep_soil
  int    tr_year0   = 1901;   // hg_tr_year0: calendar year of tr-run year 0 (deposition lookup)
  int    sc_year0   = 2016;   // hg_sc_year0: calendar year of sc-run year 0
  int    spin_year  = 1850;   // hg_dep_spin_year: deposition year used in pre-run / eq-run / sp-run (pre-industrial)
  int    spinup     = 1;      // hg_spinup: 1 (default; acts only with hg_tracer = 1), 0 off; 1 = analytical spin-up after the first hg_spinup_cycle years
  double spinup_years = 5000; // hg_spinup_years: equivalent spin-up length (yr; Schaefer 2020: 5000)
  int    spinup_closure = 0;  // hg_spinup_closure: T1d, how the recorded cycle is closed (end -> start geometry): 0 Hg mass
                              // by depth overlap (default), 1 C-neutral model step (bottom-up C re-map), 2 none (raw repetition)
  int    spinup_cycle = 10;   // hg_spinup_cycle: model years whose C + water cycle is recorded and repeated (1-50); T1c: 10 (was 1)
                              // so that the interannual variability of infiltration / thaw (transport) is averaged;
                              // T1d: the first full years after the initialization, closed by a C-neutral closure step
  // deposition table (from hg_dep_file): rows with month 0 = annual (interpolated in year), 1-12 = monthly
  std::vector<int> dep_y, dep_m; std::vector<double> dep_v, dep_vs;
  int    mehg       = 0;      // hg_mehg: 0 off (default), 1 MeHg index
  int    mehg_driver = 0;     // hg_mehg_driver: 0 auto (CH4 production if the CH4 module is on), 1 proxy always
  // k_meth: calibrated (T1, 2026-11-23) to Thompson et al. 2025 growing-season (Jun-Sep) active-layer %MeHg in
  // steady state: CH4 driver -> 2.0 % (fen) at Toolik CMT06 wet sedge with the CH4 module on (k 30 gave 0.0189 %);
  // proxy driver -> 0.1 % (permafrost plateau) at HPC S21H (k 0.6 gave 0.00078 %). %MeHg is linear in k_meth.
  // T1d recalibration with spin-up (10-yr cycle, closure 0), transport and deposition series (GEOS-Chem TVC/HPC, Obrist
  // Toolik): Toolik CH4 driver 1.97 % at 3200 -> 3250 (fen 2 %); HPC proxy 0.089 % at 77 -> 87 (plateau 0.1 %).
  double k_meth_ch4   = 3250.0; // hg_k_meth_ch4 (-): MeHg production per unit Hg x CH4-C turnover fraction
  double k_meth_proxy = 87.0;   // hg_k_meth_proxy (-): same, per saturated-fraction RH C turnover fraction
  double k_demeth   = 3.0;    // hg_k_demeth (1/month at t_ref): ~0.1 /day, peat incubations
  double q10_meth   = 1.0;    // hg_q10_meth: extra T response of methylation (the C turnover already has one)
  double q10_demeth = 2.0;    // hg_q10_demeth
  double t_ref      = 10.0;   // hg_t_ref (C)
  // T2 phase 1 (see top). Deposition components from hg_dep_file (ug/m2/yr): wet, dry Hg(II), gross dry Hg(0)
  // (column hg0_dry; if absent hg0_soil / 0.37, the factor of the T1 GEOS-Chem files), soil Hg(0) sink.
  int    t2          = 0;     // hg_t2 (effective): 0 T1 / inert, 1 T2 phase-1 surface interface (needs hg_tracer = 1, hg_dep_file
                              // components). parse(): absent key -> T2_DEFAULT with hg_tracer = 1, 0 with the tracer off
  int    t2_foliar   = 1;     // hg_t2_foliar: LAI-based foliar uptake (with hg_t2)
  int    t2_snow     = 1;     // hg_t2_snow: snowpack Hg pool (with hg_t2)
  int    t2_wetprec  = 1;     // hg_t2_wetprec: wet deposition in proportion to the month's precipitation (with hg_t2)
  int    t2_photored = 0;     // hg_t2_photored: ORCHIDEE photoreduction of ground-deposited Hg(II) (decision D2; default off)
  double fol_fmax    = 0.25;  // hg_fol_fmax: maximum fraction of dry deposition fixed by leaves (ORCHIDEE l.1051)
  double fol_lai     = 1.25;  // hg_fol_lai: LAI at which the fixed fraction saturates (ORCHIDEE l.1049)
  double fol_scale   = 1.0;   // hg_fol_scale: calibration factor of the foliar uptake (decision D3)
  double snow_kred   = 0.090; // hg_snow_kred (1/h at cos Z = 1): snow Hg(II) photoreduction (ORCHIDEE l.845)
  double snow_photic = 0.10;  // hg_snow_photic (m): photic depth of snow (King & Simpson 2001, UV e-folding 5-20 cm)
  double snow_rho    = 250.0; // hg_snow_rho (kg/m3): snow density for the photic fraction
  double swe_full    = 10.0;  // hg_swe_full (mm): SWE of full snow cover
  double pr_a        = 0.67;  // hg_pr_a: photoreduced fraction of deposited Hg(II) at SW = 0 (ORCHIDEE l.852)
  double pr_b        = 0.016; // hg_pr_b (m2/W): its decrease with shortwave (ORCHIDEE l.852)
  int    snow_sublim_loss = 0; // hg_snow_sublim_loss: 0 Hg stays in the pack when snow sublimates (D7, default), 1 ORCHIDEE (lost)
  // T2 phase 2 (see top)
  int    t2_diss     = 0;     // hg_t2_diss: explicit dissolved pool + daily export + cryo/bioturbation (needs hg_t2 = 1)
  double t2_log_kd_org = 3.5; // hg_t2_log_kd_org (log10 L/kg): organic Kd with hg_t2_diss; phase-2 refit (WORK_NOTES_hg_t2
                              // section 2) to Toolik organic Hg:C 0.29-0.41 (Obrist 2017) and HPC 0.32-0.35 (T0): 3.5
                              // (Toolik 0.35, HPC 0.33, TVC 0.43); provisional until the phase-5 joint refit
  double tau_sorb    = 0.25;  // hg_tau_sorb (days): sorption relaxation time (Hg(II)-soil sorption near equilibrium within
                              // hours, Yin et al. 1996 J Environ Qual 25:837; phase-2 scan: tau <= 0.5 d all alike)
  double rho_moss    = 30.0;  // hg_t2_rho_moss (kg/m3): moss-layer dry bulk density as its sorbent mass (live + dead
                              // feather moss / Sphagnum 10-50 kg/m3, O'Donnell et al. 2009 Soil Sci 174:646)
  double v_adv       = 0.2;   // hg_v_adv: dissolved Hg advection as a fraction of the water flux (ORCHIDEE)
  double z_runoff    = 0.045; // hg_z_runoff (m): depth of the overland-flow mixing zone (ORCHIDEE runoff, top 4.5 cm)
  double d_cryo      = 1.0e-3; // hg_d_cryo (m2/yr): cryoturbation diffusivity at the surface (ORCHIDEE cryoturbate_Hg)
  double z_cryo      = 3.0;   // hg_z_cryo (m): cryoturbation decreases linearly to 0 at this depth (ORCHIDEE)
  double d_bio       = 1.0e-4; // hg_d_bio (m2/yr): bioturbation diffusivity (ORCHIDEE)
  // T2 phase 3 (see top)
  int    t2_evasion  = 0;     // hg_t2_evasion: process soil Hg(0) re-emission + ground Hg(0) sink (needs hg_t2 = 1)
  int    t2_meltroute = 0;    // hg_t2_meltroute: snowmelt Hg delivered daily with the meltwater (needs hg_t2_diss = 1)
  double fd          = 0.053; // hg_fd: Hg(0) re-emitted fraction of decay-released Hg at the surface, thawed, snow-free
                              // (ORCHIDEE-Hg fd_Hg, after Smith-Downey et al. 2010 JGR 115 G03008)
  double ev_z        = 0.05;  // hg_ev_z (m): e-folding depth of the re-emission (soil-air Hg(0) is depleted below the
                              // top few cm at Toolik: Obrist et al. 2017 Nature 547:201, soil-gas profiles)
  double v_ground    = 8.5e-5; // hg_v_ground (m/s): Hg(0) deposition velocity to the ground (litter / moss / soil), all
                              // year; 0.4 ng/m2/h under snow at GEM 1.3 (Obrist 2017: 37 % of 6.5 ug/m2/yr, Oct-May)
  double gem         = 1.3;   // hg_gem (ng/m3): atmospheric Hg(0) (Arctic background 1.2-1.5, AMAP 2021), x veg_scale
  double gs_m        = 4.0;   // hg_gs_m: Medlyn 1 + g1 / sqrt(D) (g1 2.2-4.5 kPa^0.5 CLM5 arctic grass / boreal shrub,
                              // D 0.5-1 kPa): stomatal conductance g_sw = 1.6 m A / c_a (Yuan et al. 2023 Environ Int 174:107904)
  double gs_eff      = 0.75;  // hg_gs_eff: calibration factor of the stomatal Hg(0) uptake (hg_t2_foliar = 2; decision D3):
                              // phase-3 fit to the Toolik vegetation Hg(0) uptake ~4.1 ug/m2/yr (Obrist 2017; 1.0 gave 5.3)
  int    gs_ingpp    = 1;     // hg_gs_ingpp: 1 the stomatal uptake follows the PFT's N-unlimited GPP (INGPP; dvmdostem's canopy
                              // conductance is not N-limited, its N limitation scales GPP afterwards), 0 the N-limited GPP
  // T2 phase 4 (see top)
  double fire_ash    = 0.0;   // hg_fire_ash: fraction of the burned soil Hg retained in ash / char (0 = T1: all emitted).
                              // Ku et al. 2018 ES&T 52:13366 (white ash: >= 90 % lost; black ash 34-83 % lost); Biswas et al. 2007
                              // GBC 21 GB1005 (>95 % released above 300 C); Harden et al. 2004 GBC 18 GB3014 (FROSTFIRE, ~70 % of
                              // the burned forest-floor Hg lost); phase-4 test value 0.1, range 0.03-0.3
  int    t2_rts      = 0;     // hg_t2_rts: RTS particulate export (St Pierre et al. 2018 ES&T 52:14099) (needs hg_t2 = 1)
  double wash        = 0.0;   // hg_wash: maximum wash-off fraction of the month's canopy-intercepted dry Hg(II) (0 = off;
                              // Rea et al. 2000 ES&T 34:2418, Wright et al. 2016 Environ Rev 24:205: throughfall carries the
                              // washed dry Hg(II)); phase-4 test value 0.5
  double wash_pref   = 10.0;  // hg_wash_pref (mm/month): half-saturation rainfall of the wash-off
  // T2 phase 5b (see top)
  int    t2_preset   = 1;     // hg_t2_preset: 1 absent hg_t2 settings take the calibrated values (t2_preset_), 0 component defaults
  int    t2_kdsplit  = 0;     // hg_t2_kdsplit: humic-layer Kd offset (needs hg_t2_diss = 1)
  double t2_dlog_kd_hum = 0.0; // hg_t2_dlog_kd_hum (log10 L/kg): humic minus moss/fibric organic log10 Kd
  int    t2_xpath    = 0;     // hg_t2_xpath: explicit export path / flow-path retention (needs hg_t2_diss = 1)
  double f_conn      = 1.0;   // hg_f_conn: share of the organic-layer dissolved export that reaches the stream
  int    t2_snowsink = 0;     // hg_t2_snowsink: separate ground Hg(0) sink velocity under snow (needs hg_t2_evasion = 1)
  double v_snow      = 8.5e-5; // hg_v_snow (m/s): Hg(0) deposition velocity to the ground through the snowpack
  // T2 phase 5c (see top)
  int    t2_deeproute = 0;    // hg_t2_deeproute: route the flow-path retention below the mixing zone (needs hg_t2_xpath = 1)
  double f_deep      = 1.0;   // hg_f_deep: share of the retained Hg routed to hg_z_deep (the rest: first mineral layer)
  double z_deep      = 1.0;   // hg_z_deep (m): depth of the receiving layer
  double t2_r_stem   = 0.02;  // hg_t2_r_stem: T2 copy of hg_r_stem (used when hg_t2 = 1)
  double t2_r_root   = 0.07;  // hg_t2_r_root: T2 copy of hg_r_root (used when hg_t2 = 1)
  double t2_k_meth_proxy = 87.0; // hg_t2_k_meth_proxy: T2 copy of hg_k_meth_proxy (used when hg_t2 = 1)
  double t2_k_meth_ch4 = 3250.0; // hg_t2_k_meth_ch4: T2 copy of hg_k_meth_ch4 (used when hg_t2 = 1; phase 5d)
  // T2 phase 6b (see above)
  int    t2_deepspread = 0;   // hg_t2_deepspread: routed retention spread over frozen layers below the max thaw depth by C
  int    t2_thawrel  = 0;     // hg_t2_thawrel: release of decay-freed Hg in newly thawed permafrost layers
  double f_thaw_evade = 0.16;  // hg_f_thaw_evade: re-emitted fraction (Schaefer et al. 2020)
  double f_thaw_export = 0.015; // hg_f_thaw_export: exported fraction (Schaefer et al. 2020)
  int    thaw_ref_year = 2024; // hg_t2_thaw_ref_year: last calendar year that updates the permafrost reference depth
  int    t2_mehg_subst = 0;   // hg_t2_mehg_subst (phase M1): MeHg-index substrate 0 layer Hg (sorbed + dissolved), 1 dissolved
                              //   Hg (State::diss), 2 Kd-equilibrium dissolved share of the month (monthly liq) x layer Hg
  // phase M2 item 1 (WORK_NOTES_hg_t2 section 14): methylation freeze factor on the layer's monthly T (demethylation unchanged)
  int    t2_mehg_frz = 0;     // hg_t2_mehg_frz: 0 off; 1 cutoff (no methylation at T <= t0); 2 linear, clamp((T - t0) / dt, 0, 1)
  double t2_mehg_frz_t0 = 0.0; // hg_t2_mehg_frz_t0 (C)
  double t2_mehg_frz_dt = 1.0; // hg_t2_mehg_frz_dt (C; mode 2)
  // phase M2 item 2: the MeHg index moves with the dissolved transfers of the T2 transport (share min(1, mobfac x diss / Hg) of
  // the layer MeHg is mobile); exports leave the index (HG_MEHGEXP = removal), flow-path retention goes with the Hg
  int    t2_mehg_transport = 0; // hg_t2_mehg_transport: 0 off (index local; HG_MEHGEXP diagnostic), 1 on
  double t2_mehg_mobfac = 1.0;  // hg_t2_mehg_mobfac: MeHg mobile-share factor (1 = same partitioning as Hg(II))
  // phase M2 item h: thaw-release evasion fraction f_thaw_evade x exp(-(z_mid - zpf) / hg_t2_thaw_evz) (0 = off, constant)
  double t2_thaw_evz = 0.0;     // hg_t2_thaw_evz (m)
  // phase M2 item 2 (timing): 1 = the month's MeHg update runs after the month's dissolved transport (start-of-month stock moved)
  int    t2_mehg_lag = 0;       // hg_t2_mehg_lag
  // phase M3: 1 = freeze factor from the month's daily layer T (mean of the daily factors) instead of the monthly T
  int    t2_mehg_frzd = 0;      // hg_t2_mehg_frzd
  // phase M4 (hydrological controls on the snowmelt flush)
  int    t2_mehg_satd = 0;      // hg_t2_mehg_satd: A, proxy saturation from the daily water table x daily thaw state
  double t2_mehg_zrun = 0.0;    // hg_t2_mehg_zrun (m): B, MeHg overland zone depth (0 = off, MeHg uses hg_z_runoff)
  double t2_mehg_frzmob = 1.0;  // hg_t2_mehg_frzmob: C, MeHg mobile-share factor in the thawed layer on a frozen layer (1 = off)
  // phase M5: MeHg-on preset (M4V1 values, t2_mehg_preset_); 0 off (default)
  int    t2_mehg_preset = 0;    // hg_t2_mehg_preset
  // DOC step 1 (default off): diagnostic DOC and the DOC-scaled organic Kd (see DocState)
  int    t2_doc = 0;            // hg_t2_doc
  int    t2_doc_hg = 0;         // hg_t2_doc_hg
  double doc_fp = 0.3;          // hg_doc_fp: DOC production share of the layer decomposition C (-)
  double doc_tau = 10.0;        // hg_doc_tau: DOC mineralisation time at 10 C (d)
  double doc_q10 = 2.0;         // hg_doc_q10
  double doc_frz = 1.0;         // hg_doc_frz: mineralisation factor on ice-dominated days
  double doc_vadv = 1.0;        // hg_doc_vadv: DOC vertical advection factor
  double doc_fconn = 1.0;       // hg_doc_fconn: organic DOC export share reaching the stream (-1 = the Hg flow-path share)
  int    doc_minsink = 1;       // hg_doc_minsink: 1 = DOC entering a mineral layer is sorbed (sink)
  double doc_cmin = 1.0, doc_cmax = 1000.0;   // hg_doc_cmin / hg_doc_cmax: DOC concentration clamp (mg C/L)
  double doc_beta = 0.0;        // hg_doc_beta: Kd scaling exponent (0 = no effect)
  double doc_cref = 220.0;      // hg_doc_cref: reference DOC concentration (mg C/L); -1 = site running mean (D1b)
  double doc_crefyr = 5.0;      // hg_doc_crefyr: e-folding time of the site running mean (yr; hg_doc_cref = -1)
  int    doc_dump = 0;          // hg_doc_dump: 1 = daily DOC driver dump (output only)
  // DOC step 2 (default off; see the header comment)
  int    doc_c_loss = 0;        // hg_doc_c_loss
  int    doc_c_sink = 0;        // hg_doc_c_sink (only 0: sunk DOC mineralised)
  int    doc_n_loss = 0;        // hg_doc_n_loss (only 0: C only)
  int    t2_doc_hglim = 0;      // hg_t2_doc_hglim
  double doc_eps = 1.0;         // hg_doc_eps: Hg(II):DOC of the leaving water / layer Hg(II):C (-)
  int    doc_capmoss = 0;       // hg_doc_capmoss
  double doc_kdoc = 0.0;        // hg_doc_kdoc: DOC sorption coefficient (L/kg OM)
  // re-emission fix R (default off; see the header comment)
  int    t2_ev_light = 0;       // hg_t2_ev_light
  double ev_wl = 0.8;           // hg_ev_wl: light-driven share of the re-emission at tau = hg_ev_tauref
  double ev_tauref = 1.0;       // hg_ev_tauref: reference ground transmission (open ground)
  int    t2_ev_air = 0;         // hg_t2_ev_air
  double ev_air_b = 1.0;        // hg_ev_air_b: exponent of the relative soil-air diffusivity
  double ev_dref = 0.14;        // hg_ev_dref: reference relative diffusivity (HPC S5F organic layers)
  double ev_q10 = 1.0;          // hg_ev_q10 (1 = off)
  double ev_tref = 2.5;         // hg_ev_tref (C)
  // depth-dependent evasion B (default off; see the header comment)
  int    t2_ev_diff = 0;        // hg_t2_ev_diff
  double ev_lref = 0.3;         // hg_ev_lref (m): diffusion-reaction length at the reference layer (soil-gas profiles)
  double ev_d0 = 1.31e-5;       // hg_ev_d0 (m2/s at 296.15 K): Hg(0) in air (Koster van Groos et al. 2014)
  double ev_dwh = 4.0e-9;       // hg_ev_dwh (m2/s): Dw / H, dissolved path (Kuss et al. 2009; H ~0.3)
  int    ev_tort = 1;           // hg_ev_tort: 1 = 0.66 x (x / phi)^3 (CH4 module), 0 = Millington-Quirk
  int    t2_ev_diff_thaw = 0;   // hg_t2_ev_diff_thaw
  // ---- T3 (docs_src/T3_design.md; WORK_NOTES_hg_t2 sections 24+): process-based MeHg. Every switch is default-off and
  // hg_t3 = 1 with every other hg_t3_* key at its default is bitwise the T2 model (identity bar T11).
  int    t3 = 0;                // hg_t3: master (needs hg_mehg, hg_t2, hg_t2_diss, hg_transport, hg_t2_mehg_transport = 1)
  int    t3_closure = 0;        // hg_t3_closure (T1/T2): MeHg is a mass-conserving sub-pool of the layer Hg (carried in the
                                //   sorbed pool); the Hg(II) processes (decay release, evasion, thaw release, sorption, Hg(II)
                                //   transfers, substrate) see THg - MeHg; MeHg transfers / exports move THg
  double t3_dlogkd_mehg = 0.0;  // hg_t3_dlogkd_mehg (T7): log10 Kd(MeHg) - log10 Kd(Hg(II)); MeHg mobile share x phi_M / phi_H
  double t3_fred = 0.0;         // hg_t3_fred (T5): share of the gross demethylation reduced to Hg(0); the escape-probability
                                //   share evades (needs hg_t3_closure = 1 and hg_t2_ev_diff = 1; sensitivity only)
  double t3_wavail = 0.0;       // hg_t3_wavail (T3): methylation x ((1 - w) + w phi_eq / column mean phi_eq) (sensitivity only)
  int    t3_so4 = 0;            // hg_t3_so4 (T6): sulfate factor (S / (Ks + S)) (Ki / (Ki + S)) normalised at S_ref (not fitted)
  double t3_so4_ks = 0.1, t3_so4_ki = 1.6, t3_so4_sref = 0.1;   // hg_t3_so4_ks / _ki / _sref (mM; optimum sqrt(Ks Ki) 0.4 mM)
  std::vector<int> t3_cls_cmt; std::vector<double> t3_cls_g;      // hg_t3_class {"<cmt>": g} (T8): methylation factor by CMT
  std::vector<int> t3_so4_cmt; std::vector<double> t3_so4_s;      // hg_t3_so4_class {"<cmt>": S (mM)} (default S_ref)
  // ---- FCONN F2 (docs_src/FCONN_design.md): flow-path share from site / state traits; default off (see the header comment)
  int    t2_fconn_trait = 0;    // hg_t2_fconn_trait (needs hg_t2 = 1, hg_t2_xpath = 1)
  int    fconn_mode = 1;        // hg_fconn_mode: 1 thaw-path phi, 2 water-table phi, 3 static slope ratio
  double fconn_b = 0.0;         // hg_fconn_b: exponent (0 = constant hg_f_conn, bitwise)
  double fconn_phiref = 0.704;  // hg_fconn_phiref: reference phi (pooled T3K Hg-export-weighted phi, FCONN_design.md section 2)
  double fconn_min = 0.0, fconn_max = 1.0;   // hg_fconn_min / hg_fconn_max: clamp of f
  double fconn_slope_ref = 1.7; // hg_fconn_slope_ref (deg, mode 3; TVC / HPC slopes 1.72 / 1.64)
  bool   dep_comp    = false; // the deposition file has components (hg2_wet / hg2_dry / hg0_soil columns)
  std::vector<double> dep_w, dep_d2, dep_d0, dep_s0;   // components per row (ug/m2/yr)
};

// T2 phase 6b (docs_src/WORK_NOTES_hg_t2.md section 11, HG_T2_design.md section 22); both default off (bit-identical):
//   hg_t2_deepspread = 1 (needs hg_t2_deeproute = 1): the routed share f_deep of the flow-path retention goes to the
//     frozen layers below the maximum thaw depth so far (State::zmax), in proportion to their soil C (from the first
//     mineral layer down), instead of the single layer containing hg_z_deep (used only while no such layer has C).
//   hg_t2_thawrel = 1 (needs hg_t2 = 1, hg_t2_diss = 1, hg_transport = 1): Hg released by the decay of C in layers
//     below the permafrost reference depth (State::zpf: maximum thaw depth in years <= hg_t2_thaw_ref_year, frozen
//     afterwards) and thawed in that month (layer T > 0 C), i.e. newly thawed, previously perennially frozen layers, is re-emitted at hg_f_thaw_evade (0.16) and
//     exported at hg_f_thaw_export (0.015) (Schaefer et al. 2020 Nat Commun 11:4650) instead of the depth-attenuated
//     fd / ev_z share; the rest goes to the layer's dissolved pool as before. HG_THAWEV / HG_THAWEX (parts of evasion
//     and export). Thaw depth: bottom of the deepest layer of the contiguous thawed (not ice-dominated) zone from the
//     top, daily maximum of the month (hgtr::thaw_track, monthly transport step). zmax / zpf are restart variable
//     hg_thaw (written only with a switch on); unset (-1, e.g. an older restart): deepspread uses hg_z_deep until the
//     first month, thawrel releases nothing until zpf is set (it is set only in years <= hg_t2_thaw_ref_year).
// T2 phase 5: calibrated values of the hg_t2 settings (applied with hg_t2 = 1 and hg_t2_preset = 1 before the explicit
// model_settings; WORK_NOTES_hg_t2 sections 5-6, config/hg_t2_calibrated.json). Never used with hg_t2 = 0.
inline void t2_preset_(Params& p) {
  // phase 5d (WORK_NOTES_hg_t2 section 9): ev_z 0.3, humic Kd offset 0 (switch kept on, no effect), deep route as phase 5c
  // (f_deep 1: lowering it mixes retained Hg back into the organic layers); kd_org / f_conn / fd / v_ground / v_snow from the
  // phase-5c Gauss-Newton / Broyden model (expansion at the ev_z 0.3 run V8b); snow_kred, D8, k_meth as phase 5a
  p.t2_diss = 1; p.t2_evasion = 1; p.t2_foliar = 2; p.t2_meltroute = 1; p.fire_ash = 0.1; p.t2_rts = 1; p.wash = 0.5;
  p.t2_log_kd_org = 3.356; p.t2_kdsplit = 1; p.t2_dlog_kd_hum = 0.0; p.t2_xpath = 1; p.f_conn = 0.53419;
  p.t2_deeproute = 1; p.f_deep = 1.0; p.z_deep = 1.5;
  p.t2_snowsink = 1; p.v_ground = 4.1389e-5; p.v_snow = 1.3046e-4; p.fd = 0.071857; p.ev_z = 0.30; p.snow_kred = 0.090;
  p.t2_r_stem = 0.0044; p.t2_r_root = 0.0067; p.t2_k_meth_proxy = 71.0;
  // phase 6c (WORK_NOTES_hg_t2 section 12): SOC-weighted deep spread of the routed Hg and the thaw release (Schaefer 2020
  // fractions) on; present-climate targets unchanged (< 0.1 %), deep Hg:C hotspot removed, warming release of deep Hg
  p.t2_deepspread = 1; p.t2_thawrel = 1;
}

// Phase M5: MeHg-on preset = run M4V1 (WORK_NOTES_hg_t2 sections 16-17; passes every primary MeHg criterion): MeHg update
// after the month's transport, MeHg transport, daily freeze cutoff (T <= 0 C), proxy saturation from the daily water
// table, k recalibrated. Applied with hg_t2_mehg_preset = 1 (and hg_mehg = hg_t2 = 1) after t2_preset_, before the
// explicit model_settings. Never used with hg_t2_mehg_preset absent or 0.
inline void t2_mehg_preset_(Params& p) {
  p.t2_mehg_lag = 1; p.t2_mehg_transport = 1; p.t2_mehg_frz = 1; p.t2_mehg_frzd = 1; p.t2_mehg_satd = 1;
  p.t2_k_meth_proxy = 99.9; p.t2_k_meth_ch4 = 6079.0;
}

// Deposition CSV: '#' comments; header with columns year, [month], and either dep or any of hg2_wet,
// hg2_dry, hg0_soil (summed), optional veg_scale (default 1). Rates in ug/m2/yr (monthly rows too).
inline std::string load_dep(const std::string& fn, Params& p) {
  std::ifstream f(fn.c_str());
  if (!f) { return "hg_dep_file: cannot open " + fn; }
  std::string line; std::vector<std::string> hdr; int ln = 0;
  p.dep_y.clear(); p.dep_m.clear(); p.dep_v.clear(); p.dep_vs.clear();
  p.dep_w.clear(); p.dep_d2.clear(); p.dep_d0.clear(); p.dep_s0.clear(); p.dep_comp = false;
  int iw = -1, id2 = -1, is0 = -1, id0 = -1;   // T2 components (hg0_dry: gross dry Hg(0), not added to the T1 rate)
  auto split = [](const std::string& s) { std::vector<std::string> o; std::stringstream ss(s); std::string x;
    while (std::getline(ss, x, ',')) { size_t a = x.find_first_not_of(" \t\r"), b = x.find_last_not_of(" \t\r");
      o.push_back(a == std::string::npos ? "" : x.substr(a, b - a + 1)); } return o; };
  int iy = -1, im = -1, ivs = -1; std::vector<int> iv;
  while (std::getline(f, line)) {
    ln++;
    if (line.find_first_not_of(" \t\r") == std::string::npos || line[line.find_first_not_of(" \t\r")] == '#') { continue; }
    std::vector<std::string> c = split(line);
    if (hdr.empty()) {
      hdr = c;
      for (size_t i = 0; i < c.size(); i++) {
        if (c[i] == "year") iy = (int)i; else if (c[i] == "month") im = (int)i; else if (c[i] == "veg_scale") ivs = (int)i;
        else if (c[i] == "dep" || c[i] == "hg2_wet" || c[i] == "hg2_dry" || c[i] == "hg0_soil") iv.push_back((int)i);
        if (c[i] == "hg2_wet") iw = (int)i; else if (c[i] == "hg2_dry") id2 = (int)i; else if (c[i] == "hg0_soil") is0 = (int)i;
        else if (c[i] == "hg0_dry") id0 = (int)i;
      }
      p.dep_comp = (iw >= 0 || id2 >= 0 || is0 >= 0);
      if (iy < 0 || iv.empty()) { return "hg_dep_file " + fn + ": header needs 'year' and 'dep' or hg2_wet/hg2_dry/hg0_soil"; }
      continue;
    }
    if (c.size() < hdr.size()) { return "hg_dep_file " + fn + ": short row at line " + std::to_string(ln); }
    try {
      const int y = std::stoi(c[iy]); const int m = (im >= 0) ? std::stoi(c[im]) : 0;
      double v = 0.0; for (int k : iv) { v += std::stod(c[k]); }
      const double vs = (ivs >= 0) ? std::stod(c[ivs]) : 1.0;
      if (m < 0 || m > 12 || !(v >= 0.0) || !(vs >= 0.0) || !std::isfinite(v) || !std::isfinite(vs)) { throw std::invalid_argument("range"); }
      if (!p.dep_y.empty() && m == 0 && p.dep_m.back() == 0 && y <= p.dep_y.back()) { throw std::invalid_argument("annual years must increase"); }
      p.dep_y.push_back(y); p.dep_m.push_back(m); p.dep_v.push_back(v); p.dep_vs.push_back(vs);
      auto col = [&](int k) { const double x = (k >= 0) ? std::stod(c[k]) : 0.0; if (!(x >= 0.0) || !std::isfinite(x)) { throw std::invalid_argument("range"); } return x; };
      const double w = col(iw), d2 = col(id2), s0 = col(is0);
      p.dep_w.push_back(w); p.dep_d2.push_back(d2); p.dep_s0.push_back(s0); p.dep_d0.push_back((id0 >= 0) ? col(id0) : s0 / 0.37);
    } catch (const std::exception& e) {
      return "hg_dep_file " + fn + ": bad value at line " + std::to_string(ln) + " (" + e.what() + ")";
    }
  }
  if (p.dep_y.empty()) { return "hg_dep_file " + fn + ": no data rows"; }
  return "";
}

struct DepVal { double rate = 0.0; double veg_scale = 1.0; double wet = 0.0, dry2 = 0.0, dry0 = 0.0, soil0 = 0.0; };
// Deposition rate (ug/m2/yr) and vegetation-uptake scale for a calendar year and month (1-12): an exact
// monthly row if present, else linear interpolation of the annual rows (constant beyond the ends), else the
// constant hg_dep_soil with scale 1.
inline DepVal dep_at(const Params& p, int year, int month) {
  DepVal d; d.rate = p.dep_soil;
  if (p.dep_y.empty()) { return d; }
  for (size_t i = 0; i < p.dep_y.size(); i++) {
    if (p.dep_m[i] == month && p.dep_y[i] == year) {
      d.rate = p.dep_v[i]; d.veg_scale = p.dep_vs[i];
      if (i < p.dep_w.size()) { d.wet = p.dep_w[i]; d.dry2 = p.dep_d2[i]; d.dry0 = p.dep_d0[i]; d.soil0 = p.dep_s0[i]; }
      return d;
    }
  }
  int lo = -1, hi = -1;
  for (size_t i = 0; i < p.dep_y.size(); i++) {
    if (p.dep_m[i] != 0) { continue; }
    if (p.dep_y[i] <= year) { lo = (int)i; }
    if (p.dep_y[i] >= year && hi < 0) { hi = (int)i; }
  }
  if (lo < 0 && hi < 0) { return d; }
  if (lo < 0) { lo = hi; } if (hi < 0) { hi = lo; }
  const double w = (p.dep_y[hi] > p.dep_y[lo]) ? double(year - p.dep_y[lo]) / double(p.dep_y[hi] - p.dep_y[lo]) : 0.0;
  d.rate = p.dep_v[lo] + w * (p.dep_v[hi] - p.dep_v[lo]);
  d.veg_scale = p.dep_vs[lo] + w * (p.dep_vs[hi] - p.dep_vs[lo]);
  if ((size_t)hi < p.dep_w.size()) {
    d.wet = p.dep_w[lo] + w * (p.dep_w[hi] - p.dep_w[lo]); d.dry2 = p.dep_d2[lo] + w * (p.dep_d2[hi] - p.dep_d2[lo]);
    d.dry0 = p.dep_d0[lo] + w * (p.dep_d0[hi] - p.dep_d0[lo]); d.soil0 = p.dep_s0[lo] + w * (p.dep_s0[hi] - p.dep_s0[lo]);
  }
  return d;
}

// D5 (2026-12-16, docs_src/HG_ON_PROD_2026-12-16.md section 6): hg_t2_mehg_preset = 2 = the T3K configuration of record
// (WORK_NOTES_hg_t2 section 25; docs_src/hg_on_prod/config/hg_t3k_overlay.json minus the deposition file): the MeHg-on
// preset (= 1) plus every T3K key below that model_settings does not give. Explicit settings still win. By construction
// equal to hg_t2_mehg_preset = 1 with the T3K overlay given in full (same keys, same JSON value types). Absent / 0 / 1 are
// unchanged (bit-identical); 2 is new (it was a parse error before).
inline void t3k_fill_(Json::Value& m) {
  static const std::pair<const char*, int> ik[] = {{"hg_t2_doc", 1}, {"hg_doc_tau", 160}, {"hg_t2_doc_hg", 1}, {"hg_doc_cref", -1},
      {"hg_doc_c_loss", 1}, {"hg_t2_doc_hglim", 1}, {"hg_doc_kdoc", 4}, {"hg_t2_ev_light", 1}, {"hg_t2_ev_diff", 1},
      {"hg_t2_ev_diff_thaw", 1}, {"hg_t3", 1}, {"hg_t3_closure", 1}, {"hg_t2_k_meth_ch4", 6324}};
  static const std::pair<const char*, double> dk[] = {{"hg_doc_fp", 0.1}, {"hg_doc_frz", 0.1}, {"hg_doc_beta", 0.6},
      {"hg_t2_log_kd_org", 3.296}, {"hg_f_conn", 0.582}, {"hg_ev_wl", 1.0}, {"hg_fd", 0.215}, {"hg_t2_k_meth_proxy", 99.97}};
  for (const auto& kv : ik) { if (!m.isMember(kv.first)) { m[kv.first] = kv.second; } }
  for (const auto& kv : dk) { if (!m.isMember(kv.first)) { m[kv.first] = kv.second; } }
}

constexpr int T2_DEFAULT = 1;   // hg_t2 when absent and hg_tracer = 1 (2026-12-08; was 0)
constexpr int MEHG_PRESET_DEFAULT = 2;   // hg_t2_mehg_preset when absent with hg_tracer, hg_t2 and hg_mehg on (2026-12-16; was 0)

inline bool num_(const Json::Value& v) { return !v.isBool() && v.isNumeric() && std::isfinite(v.asDouble()); }

// Parse model_settings; returns "" or the FATAL message. Absent keys = defaults; unknown hg_* keys are errors.
inline std::string parse(const Json::Value& ms, Params& p) {
  p = Params();
  if (!ms.isObject()) { return ""; }
  // D5 default (2026-12-16, Elchin): an ABSENT hg_t2_mehg_preset with the tracer on, hg_t2 on (given, or absent = T2_DEFAULT)
  // and hg_mehg = 1 is read as MEHG_PRESET_DEFAULT (2 = T3K preset). Explicit hg_t2_mehg_preset (0, 1, 2) still wins; Hg-off and
  // MeHg-off runs never reach this (bit-identical).
  if (!ms.isMember("hg_t2_mehg_preset") && MEHG_PRESET_DEFAULT != 0) {
    const auto on1 = [&](const char* k) { return ms.isMember(k) && num_(ms[k]) && ms[k].asDouble() == 1.0; };
    const bool t2_on = ms.isMember("hg_t2") ? on1("hg_t2") : (T2_DEFAULT == 1);
    if (on1("hg_tracer") && t2_on && on1("hg_mehg")) { Json::Value m2 = ms; m2["hg_t2_mehg_preset"] = MEHG_PRESET_DEFAULT; return parse(m2, p); }
  }
  // D5: hg_t2_mehg_preset = 2 (T3K preset) -> preset 1 + the absent T3K keys (t3k_fill_), parsed as such
  if (ms.isMember("hg_t2_mehg_preset") && num_(ms["hg_t2_mehg_preset"]) && ms["hg_t2_mehg_preset"].asDouble() == 2.0) {
    Json::Value m2 = ms; t3k_fill_(m2); m2["hg_t2_mehg_preset"] = 1; return parse(m2, p);
  }
  // T2 phase 5: with hg_t2 = 1 (and hg_t2_preset absent or 1) the calibrated values replace the component defaults
  // (validated below with the other keys); explicit settings still win
  const auto num1 = [&](const char* k) { return ms.isMember(k) && num_(ms[k]) && ms[k].asDouble() == 1.0; };
  // hg_t2 default: an absent hg_t2 follows the tracer (T2_DEFAULT with hg_tracer = 1, inert with the tracer off)
  const bool t2_req = ms.isMember("hg_t2") ? num1("hg_t2") : (num1("hg_tracer") && T2_DEFAULT == 1);
  const bool pre = t2_req && (!ms.isMember("hg_t2_preset") || num1("hg_t2_preset"));
  if (pre) { t2_preset_(p); }
  const bool mpre = num1("hg_t2_mehg_preset");   // phase M5: MeHg-on preset (default off), after the hg_t2 preset
  if (mpre) { t2_mehg_preset_(p); }
  struct D { const char* k; double* v; double lo, hi; };
  D ds[] = {{"hg_r_org", &p.r_org, 0, 1e3}, {"hg_r_min", &p.r_min, 0, 1e3}, {"hg_r_leaf", &p.r_leaf, 0, 1e3},
            {"hg_r_stem", &p.r_stem, 0, 1e3}, {"hg_r_root", &p.r_root, 0, 1e3}, {"hg_f_evade", &p.f_evade, 0, 1},
            {"hg_f_export", &p.f_export, 0, 1}, {"hg_f_leach", &p.f_leach, 0, 1}, {"hg_dep_soil", &p.dep_soil, 0, 1e4},
            {"hg_spinup_years", &p.spinup_years, 1, 1e6}, {"hg_log_kd_org", &p.log_kd_org, 0, 9}, {"hg_log_kd_min", &p.log_kd_min, 0, 9},
            {"hg_k_meth_ch4", &p.k_meth_ch4, 0, 1e9}, {"hg_k_meth_proxy", &p.k_meth_proxy, 0, 1e9},
            {"hg_k_demeth", &p.k_demeth, 1e-9, 1e6}, {"hg_q10_meth", &p.q10_meth, 1e-3, 100},
            {"hg_q10_demeth", &p.q10_demeth, 1e-3, 100}, {"hg_t_ref", &p.t_ref, -50, 50},
            {"hg_fol_fmax", &p.fol_fmax, 0, 1}, {"hg_fol_lai", &p.fol_lai, 1e-3, 100}, {"hg_fol_scale", &p.fol_scale, 0, 100},
            {"hg_snow_kred", &p.snow_kred, 0, 100}, {"hg_snow_photic", &p.snow_photic, 0, 100}, {"hg_snow_rho", &p.snow_rho, 10, 1000},
            {"hg_swe_full", &p.swe_full, 1e-3, 1e4}, {"hg_pr_a", &p.pr_a, 0, 1}, {"hg_pr_b", &p.pr_b, 0, 10},
            {"hg_t2_log_kd_org", &p.t2_log_kd_org, 0, 9}, {"hg_tau_sorb", &p.tau_sorb, 1e-3, 1e5}, {"hg_t2_rho_moss", &p.rho_moss, 0, 1000}, {"hg_v_adv", &p.v_adv, 0, 1},
            {"hg_z_runoff", &p.z_runoff, 0, 1}, {"hg_d_cryo", &p.d_cryo, 0, 1}, {"hg_z_cryo", &p.z_cryo, 1e-3, 100}, {"hg_d_bio", &p.d_bio, 0, 1},
            {"hg_fd", &p.fd, 0, 1}, {"hg_ev_z", &p.ev_z, 1e-4, 100}, {"hg_v_ground", &p.v_ground, 0, 1}, {"hg_gem", &p.gem, 0, 100},
            {"hg_gs_m", &p.gs_m, 1, 100}, {"hg_gs_eff", &p.gs_eff, 0, 100},
            {"hg_fire_ash", &p.fire_ash, 0, 1}, {"hg_wash", &p.wash, 0, 1}, {"hg_wash_pref", &p.wash_pref, 1e-3, 1e4},
            {"hg_t2_dlog_kd_hum", &p.t2_dlog_kd_hum, -3, 3}, {"hg_f_conn", &p.f_conn, 0, 1}, {"hg_v_snow", &p.v_snow, 0, 1},
            {"hg_f_deep", &p.f_deep, 0, 1}, {"hg_z_deep", &p.z_deep, 0, 100},
            {"hg_t2_r_stem", &p.t2_r_stem, 0, 1e3}, {"hg_t2_r_root", &p.t2_r_root, 0, 1e3}, {"hg_t2_k_meth_proxy", &p.t2_k_meth_proxy, 0, 1e9},
            {"hg_t2_k_meth_ch4", &p.t2_k_meth_ch4, 0, 1e9}, {"hg_f_thaw_evade", &p.f_thaw_evade, 0, 1}, {"hg_f_thaw_export", &p.f_thaw_export, 0, 1},
            {"hg_t2_mehg_frz_t0", &p.t2_mehg_frz_t0, -20, 20}, {"hg_t2_mehg_frz_dt", &p.t2_mehg_frz_dt, 1e-3, 20},
            {"hg_t2_mehg_mobfac", &p.t2_mehg_mobfac, 0, 100}, {"hg_t2_mehg_zrun", &p.t2_mehg_zrun, 0, 1}, {"hg_t2_mehg_frzmob", &p.t2_mehg_frzmob, 0, 1}, {"hg_t2_thaw_evz", &p.t2_thaw_evz, 0, 100},
            {"hg_doc_fp", &p.doc_fp, 0, 10}, {"hg_doc_tau", &p.doc_tau, 1e-3, 1e5}, {"hg_doc_q10", &p.doc_q10, 1, 10}, {"hg_doc_frz", &p.doc_frz, 0, 1},
            {"hg_doc_vadv", &p.doc_vadv, 0, 1}, {"hg_doc_fconn", &p.doc_fconn, -1, 1}, {"hg_doc_cmin", &p.doc_cmin, 1e-6, 1e4}, {"hg_doc_cmax", &p.doc_cmax, 1e-3, 1e6},
            {"hg_doc_beta", &p.doc_beta, 0, 3}, {"hg_doc_cref", &p.doc_cref, -1, 1e6}, {"hg_doc_crefyr", &p.doc_crefyr, 0.1, 100},
            {"hg_doc_eps", &p.doc_eps, 0, 1e30}, {"hg_doc_kdoc", &p.doc_kdoc, 0, 1e6},
            {"hg_ev_wl", &p.ev_wl, 0, 1}, {"hg_ev_tauref", &p.ev_tauref, 1e-6, 1}, {"hg_ev_air_b", &p.ev_air_b, 0, 3},
            {"hg_ev_dref", &p.ev_dref, 1e-6, 1}, {"hg_ev_q10", &p.ev_q10, 1, 20}, {"hg_ev_tref", &p.ev_tref, -50, 50},
            {"hg_ev_lref", &p.ev_lref, 1e-3, 10}, {"hg_ev_d0", &p.ev_d0, 1e-7, 1e-3}, {"hg_ev_dwh", &p.ev_dwh, 0, 1e-6},
            {"hg_t3_dlogkd_mehg", &p.t3_dlogkd_mehg, -3, 1}, {"hg_t3_fred", &p.t3_fred, 0, 1}, {"hg_t3_wavail", &p.t3_wavail, 0, 1},
            {"hg_t3_so4_ks", &p.t3_so4_ks, 1e-4, 100}, {"hg_t3_so4_ki", &p.t3_so4_ki, 1e-4, 100}, {"hg_t3_so4_sref", &p.t3_so4_sref, 1e-4, 100},
            {"hg_fconn_b", &p.fconn_b, 0, 4}, {"hg_fconn_phiref", &p.fconn_phiref, 1e-6, 1}, {"hg_fconn_min", &p.fconn_min, 0, 1},
            {"hg_fconn_max", &p.fconn_max, 0, 1}, {"hg_fconn_slope_ref", &p.fconn_slope_ref, 1e-3, 89}};
  struct I { const char* k; int* v; int lo, hi; };
  I is[] = {{"hg_tracer", &p.tracer, 0, 1}, {"hg_mehg", &p.mehg, 0, 1}, {"hg_mehg_driver", &p.mehg_driver, 0, 1},
            {"hg_spinup", &p.spinup, 0, 1}, {"hg_transport", &p.transport, 0, 1}, {"hg_spinup_cycle", &p.spinup_cycle, 1, 50}, {"hg_spinup_closure", &p.spinup_closure, 0, 2}, {"hg_tr_year0", &p.tr_year0, -100000, 100000},
            {"hg_sc_year0", &p.sc_year0, -100000, 100000}, {"hg_dep_spin_year", &p.spin_year, -100000, 100000},
            {"hg_t2", &p.t2, 0, 1}, {"hg_t2_foliar", &p.t2_foliar, 0, 2}, {"hg_t2_snow", &p.t2_snow, 0, 1},
            {"hg_t2_wetprec", &p.t2_wetprec, 0, 1}, {"hg_t2_photored", &p.t2_photored, 0, 1},
            {"hg_t2_diss", &p.t2_diss, 0, 1}, {"hg_snow_sublim_loss", &p.snow_sublim_loss, 0, 1},
            {"hg_t2_evasion", &p.t2_evasion, 0, 1}, {"hg_t2_meltroute", &p.t2_meltroute, 0, 1}, {"hg_gs_ingpp", &p.gs_ingpp, 0, 1},
            {"hg_t2_rts", &p.t2_rts, 0, 1}, {"hg_t2_preset", &p.t2_preset, 0, 1}, {"hg_t2_kdsplit", &p.t2_kdsplit, 0, 1},
            {"hg_t2_xpath", &p.t2_xpath, 0, 1}, {"hg_t2_snowsink", &p.t2_snowsink, 0, 1}, {"hg_t2_deeproute", &p.t2_deeproute, 0, 1},
            {"hg_t2_deepspread", &p.t2_deepspread, 0, 1}, {"hg_t2_thawrel", &p.t2_thawrel, 0, 1}, {"hg_t2_thaw_ref_year", &p.thaw_ref_year, -100000, 100000},
            {"hg_t2_mehg_subst", &p.t2_mehg_subst, 0, 2}, {"hg_t2_mehg_frz", &p.t2_mehg_frz, 0, 2},
            {"hg_t2_mehg_transport", &p.t2_mehg_transport, 0, 1}, {"hg_t2_mehg_lag", &p.t2_mehg_lag, 0, 1},
            {"hg_t2_mehg_frzd", &p.t2_mehg_frzd, 0, 1}, {"hg_t2_mehg_satd", &p.t2_mehg_satd, 0, 1},
            {"hg_t2_mehg_preset", &p.t2_mehg_preset, 0, 1},
            {"hg_t2_doc", &p.t2_doc, 0, 1}, {"hg_t2_doc_hg", &p.t2_doc_hg, 0, 1}, {"hg_doc_minsink", &p.doc_minsink, 0, 1}, {"hg_doc_dump", &p.doc_dump, 0, 1},
            {"hg_doc_c_loss", &p.doc_c_loss, 0, 1}, {"hg_doc_c_sink", &p.doc_c_sink, 0, 0}, {"hg_doc_n_loss", &p.doc_n_loss, 0, 0},
            {"hg_t2_doc_hglim", &p.t2_doc_hglim, 0, 1}, {"hg_doc_capmoss", &p.doc_capmoss, 0, 1},
            {"hg_t2_ev_light", &p.t2_ev_light, 0, 1}, {"hg_t2_ev_air", &p.t2_ev_air, 0, 1},
            {"hg_t2_ev_diff", &p.t2_ev_diff, 0, 1}, {"hg_ev_tort", &p.ev_tort, 0, 1}, {"hg_t2_ev_diff_thaw", &p.t2_ev_diff_thaw, 0, 1},
            {"hg_t3", &p.t3, 0, 1}, {"hg_t3_closure", &p.t3_closure, 0, 1}, {"hg_t3_so4", &p.t3_so4, 0, 1},
            {"hg_t2_fconn_trait", &p.t2_fconn_trait, 0, 1}, {"hg_fconn_mode", &p.fconn_mode, 1, 3}};
  for (const std::string& key : ms.getMemberNames()) {
    if (key.rfind("hg_", 0) != 0) { continue; }
    bool known = false;
    for (D& d : ds) {
      if (key == d.k) {
        known = true; const Json::Value& v = ms[key];
        if (!num_(v) || v.asDouble() < d.lo || v.asDouble() > d.hi) {
          return "model_settings." + key + " must be a number in [" + std::to_string(d.lo) + ", " + std::to_string(d.hi) + "]";
        }
        *d.v = v.asDouble();
      }
    }
    for (I& d : is) {
      if (key == d.k) {
        known = true; const Json::Value& v = ms[key];
        if (!num_(v) || v.asDouble() != std::floor(v.asDouble()) || v.asInt() < d.lo || v.asInt() > d.hi) {
          return "model_settings." + key + " must be an integer in [" + std::to_string(d.lo) + ", " + std::to_string(d.hi) + "]";
        }
        *d.v = v.asInt();
      }
    }
    if (key == "hg_t3_class" || key == "hg_t3_so4_class") {   // T3: {"<cmt number>": value, ...}
      known = true; const Json::Value& o = ms[key];
      const bool cls = (key == "hg_t3_class");
      if (!o.isObject()) { return "model_settings." + key + " must be an object {\"<cmt>\": number}"; }
      for (const std::string& c : o.getMemberNames()) {
        int cm = -1;
        try { size_t pos = 0; cm = std::stoi(c, &pos); if (pos != c.size()) { cm = -1; } } catch (const std::exception&) { cm = -1; }
        if (cm < 0 || cm > 99 || !num_(o[c]) || o[c].asDouble() < 0.0 || o[c].asDouble() > 100.0) {
          return "model_settings." + key + ": keys must be CMT numbers 0-99 and values numbers in [0, 100]";
        }
        if (cls) { p.t3_cls_cmt.push_back(cm); p.t3_cls_g.push_back(o[c].asDouble()); }
        else { p.t3_so4_cmt.push_back(cm); p.t3_so4_s.push_back(o[c].asDouble()); }
      }
    }
    if (key == "hg_dep_file") {
      known = true;
      if (!ms[key].isString()) { return "model_settings.hg_dep_file must be a string (path of a CSV file)"; }
      p.dep_file = ms[key].asString();
    }
    if (!known) { return "model_settings." + key + ": unknown hg_* setting"; }
  }
  if (!ms.isMember("hg_t2")) { p.t2 = (p.tracer == 1) ? T2_DEFAULT : 0; }   // hg_t2 default (see T2_DEFAULT)
  if (pre) {   // preset options whose prerequisite was switched off explicitly follow it (unless given explicitly too)
    const auto set = [&](const char* k) { return ms.isMember(k); };
    if (p.t2_diss != 1 && !set("hg_t2_meltroute")) { p.t2_meltroute = 0; }
    if (p.t2_diss != 1 && !set("hg_t2_kdsplit")) { p.t2_kdsplit = 0; }
    if (p.t2_diss != 1 && !set("hg_t2_xpath")) { p.t2_xpath = 0; }
    if (p.t2_xpath != 1 && !set("hg_t2_deeproute")) { p.t2_deeproute = 0; }
    if (p.t2_deeproute != 1 && !set("hg_t2_deepspread")) { p.t2_deepspread = 0; }
    if (p.t2_diss != 1 && !set("hg_t2_thawrel")) { p.t2_thawrel = 0; }
    if (p.t2_evasion != 1 && !set("hg_t2_snowsink")) { p.t2_snowsink = 0; }
    if (p.t2_foliar < 1 && !set("hg_wash")) { p.wash = 0.0; }
  }
  if (mpre) {   // phase M5: MeHg preset options whose prerequisite was switched off explicitly follow it (unless given too)
    const auto set = [&](const char* k) { return ms.isMember(k); };
    if (!(p.t2_diss == 1 && p.transport == 1) && !set("hg_t2_mehg_transport")) { p.t2_mehg_transport = 0; }
    if (p.transport != 1 && !set("hg_t2_mehg_lag")) { p.t2_mehg_lag = 0; }
    if (!(p.t2_mehg_frz > 0 && p.t2_diss == 1) && !set("hg_t2_mehg_frzd")) { p.t2_mehg_frzd = 0; }
    if (p.t2_diss != 1 && !set("hg_t2_mehg_satd")) { p.t2_mehg_satd = 0; }
  }
  if (p.t2 == 1) {   // T2-only copies of the parameters shared with T1 (the T1 path, hg_t2 = 0, keeps the T1 values)
    for (const char* k : {"hg_r_stem", "hg_r_root", "hg_k_meth_proxy", "hg_k_meth_ch4"}) {
      if (ms.isMember(k)) { return std::string("model_settings.") + k + " is a T1 setting; with hg_t2 = 1 (the default with hg_tracer = 1) use hg_t2_" + (k + 3) + ", or set hg_t2 = 0 for T1"; }
    }
    p.r_stem = p.t2_r_stem; p.r_root = p.t2_r_root; p.k_meth_proxy = p.t2_k_meth_proxy; p.k_meth_ch4 = p.t2_k_meth_ch4;
  }
  if (p.f_evade + p.f_export + p.f_leach > 1.0) { return "model_settings.hg_f_evade + hg_f_export + hg_f_leach must be <= 1"; }
  // hg_spinup (default 1) and hg_transport (default 1) act only with hg_tracer = 1 (ignored otherwise)
  if (!p.dep_file.empty()) { std::string e = load_dep(p.dep_file, p); if (!e.empty()) { return e; } }
  if (p.mehg == 1 && p.tracer != 1) { return "model_settings.hg_mehg = 1 needs hg_tracer = 1"; }
  if (p.t2 == 1 && p.tracer != 1) { return "model_settings.hg_t2 = 1 needs hg_tracer = 1"; }
  if (p.t2_diss == 1 && p.t2 != 1) { return "model_settings.hg_t2_diss = 1 needs hg_t2 = 1"; }
  if (p.t2_evasion == 1 && p.t2 != 1) { return "model_settings.hg_t2_evasion = 1 needs hg_t2 = 1"; }
  if (p.t2_foliar == 2 && p.t2 != 1) { return "model_settings.hg_t2_foliar = 2 needs hg_t2 = 1"; }
  if (p.t2_meltroute == 1 && !(p.t2_diss == 1 && p.transport == 1)) { return "model_settings.hg_t2_meltroute = 1 needs hg_t2_diss = 1 and hg_transport = 1"; }
  if (p.fire_ash > 0.0 && p.t2 != 1) { return "model_settings.hg_fire_ash > 0 needs hg_t2 = 1"; }
  if (p.t2_rts == 1 && p.t2 != 1) { return "model_settings.hg_t2_rts = 1 needs hg_t2 = 1"; }
  if (p.wash > 0.0 && !(p.t2 == 1 && p.t2_foliar >= 1)) { return "model_settings.hg_wash > 0 needs hg_t2 = 1 and hg_t2_foliar >= 1"; }
  if (p.t2_kdsplit == 1 && !(p.t2 == 1 && p.t2_diss == 1)) { return "model_settings.hg_t2_kdsplit = 1 needs hg_t2 = 1 and hg_t2_diss = 1"; }
  if (p.t2_xpath == 1 && !(p.t2 == 1 && p.t2_diss == 1)) { return "model_settings.hg_t2_xpath = 1 needs hg_t2 = 1 and hg_t2_diss = 1"; }
  if (p.t2_deeproute == 1 && !(p.t2 == 1 && p.t2_xpath == 1)) { return "model_settings.hg_t2_deeproute = 1 needs hg_t2 = 1 and hg_t2_xpath = 1"; }
  if (p.t2_deepspread == 1 && !(p.t2 == 1 && p.t2_deeproute == 1)) { return "model_settings.hg_t2_deepspread = 1 needs hg_t2 = 1 and hg_t2_deeproute = 1"; }
  if (p.t2_thawrel == 1 && !(p.t2 == 1 && p.t2_diss == 1 && p.transport == 1)) { return "model_settings.hg_t2_thawrel = 1 needs hg_t2 = 1, hg_t2_diss = 1 and hg_transport = 1"; }
  if (p.t2_mehg_preset == 1 && !(p.mehg == 1 && p.t2 == 1)) { return "model_settings.hg_t2_mehg_preset = 1 needs hg_mehg = 1 and hg_t2 = 1"; }
  if (p.t2_mehg_subst > 0 && !(p.mehg == 1 && p.t2 == 1 && p.t2_diss == 1)) { return "model_settings.hg_t2_mehg_subst > 0 needs hg_mehg = 1, hg_t2 = 1 and hg_t2_diss = 1"; }
  if (p.t2_mehg_transport == 1 && !(p.mehg == 1 && p.t2 == 1 && p.t2_diss == 1 && p.transport == 1)) { return "model_settings.hg_t2_mehg_transport = 1 needs hg_mehg = 1, hg_t2 = 1, hg_t2_diss = 1 and hg_transport = 1"; }
  if (p.t2_mehg_satd == 1 && !(p.mehg == 1 && p.t2 == 1 && p.t2_diss == 1)) { return "model_settings.hg_t2_mehg_satd = 1 needs hg_mehg = 1, hg_t2 = 1 and hg_t2_diss = 1"; }
  if ((p.t2_mehg_zrun > 0.0 || p.t2_mehg_frzmob < 1.0) && p.t2_mehg_transport != 1) { return "model_settings.hg_t2_mehg_zrun > 0 / hg_t2_mehg_frzmob < 1 need hg_t2_mehg_transport = 1"; }
  if (p.t2_mehg_frzd == 1 && !(p.t2_mehg_frz > 0 && p.t2_diss == 1)) { return "model_settings.hg_t2_mehg_frzd = 1 needs hg_t2_mehg_frz > 0 and hg_t2_diss = 1"; }
  if (p.t2_mehg_lag == 1 && !(p.mehg == 1 && p.t2 == 1 && p.transport == 1)) { return "model_settings.hg_t2_mehg_lag = 1 needs hg_mehg = 1, hg_t2 = 1 and hg_transport = 1"; }
  if (p.t2_thaw_evz > 0.0 && p.t2_thawrel != 1) { return "model_settings.hg_t2_thaw_evz > 0 needs hg_t2_thawrel = 1"; }
  if (p.t2_mehg_frz > 0 && !(p.mehg == 1 && p.t2 == 1)) { return "model_settings.hg_t2_mehg_frz > 0 needs hg_mehg = 1 and hg_t2 = 1"; }
  if (p.f_thaw_evade + p.f_thaw_export > 1.0) { return "model_settings.hg_f_thaw_evade + hg_f_thaw_export must be <= 1"; }
  if (p.t2_snowsink == 1 && !(p.t2 == 1 && p.t2_evasion == 1)) { return "model_settings.hg_t2_snowsink = 1 needs hg_t2 = 1 and hg_t2_evasion = 1"; }
  if (p.t2 == 1 && !p.dep_comp) { return "model_settings.hg_t2 = 1 needs an hg_dep_file with hg2_wet / hg2_dry / hg0_soil columns"; }
  if (p.t2_doc == 1 && !(p.t2 == 1 && p.t2_diss == 1 && p.transport == 1)) { return "model_settings.hg_t2_doc = 1 needs hg_t2 = 1, hg_t2_diss = 1 and hg_transport = 1"; }
  if (p.t2_doc_hg == 1 && p.t2_doc != 1) { return "model_settings.hg_t2_doc_hg = 1 needs hg_t2_doc = 1"; }
  if (p.doc_dump == 1 && p.t2_doc != 1) { return "model_settings.hg_doc_dump = 1 needs hg_t2_doc = 1"; }
  if (p.doc_fconn < 0.0 && p.doc_fconn != -1.0) { return "model_settings.hg_doc_fconn must be -1 or in [0, 1]"; }
  if (p.doc_cmax < p.doc_cmin) { return "model_settings.hg_doc_cmax must be >= hg_doc_cmin"; }
  if (!(p.doc_cref > 0.0 || p.doc_cref == -1.0)) { return "model_settings.hg_doc_cref must be -1 or > 0"; }
  if (p.doc_c_loss == 1 && p.t2_doc != 1) { return "model_settings.hg_doc_c_loss = 1 needs hg_t2_doc = 1"; }
  if (p.doc_c_loss == 1 && p.doc_fp > 1.0) { return "model_settings.hg_doc_c_loss = 1 needs hg_doc_fp <= 1"; }
  if (p.t2_doc_hglim == 1 && p.t2_doc != 1) { return "model_settings.hg_t2_doc_hglim = 1 needs hg_t2_doc = 1"; }
  if (p.doc_capmoss == 1 && p.t2_doc_hglim != 1) { return "model_settings.hg_doc_capmoss = 1 needs hg_t2_doc_hglim = 1"; }
  if (p.doc_kdoc > 0.0 && p.t2_doc != 1) { return "model_settings.hg_doc_kdoc > 0 needs hg_t2_doc = 1"; }
  if ((p.t2_ev_light == 1 || p.t2_ev_air == 1 || p.ev_q10 != 1.0) && !(p.t2 == 1 && p.t2_evasion == 1)) {
    return "model_settings.hg_t2_ev_light / hg_t2_ev_air / hg_ev_q10 != 1 need hg_t2 = 1 and hg_t2_evasion = 1";
  }
  if (p.t2_ev_diff == 1 && !(p.t2 == 1 && p.t2_evasion == 1)) { return "model_settings.hg_t2_ev_diff = 1 needs hg_t2 = 1 and hg_t2_evasion = 1"; }
  if (p.t2_ev_diff == 1 && p.t2_ev_air == 1) { return "model_settings.hg_t2_ev_diff and hg_t2_ev_air exclude each other"; }
  if (p.t2_ev_diff_thaw == 1 && !(p.t2_ev_diff == 1 && p.t2_thawrel == 1)) { return "model_settings.hg_t2_ev_diff_thaw = 1 needs hg_t2_ev_diff = 1 and hg_t2_thawrel = 1"; }
  if (p.t2_ev_diff_thaw == 1 && p.t2_thaw_evz > 0.0) { return "model_settings.hg_t2_ev_diff_thaw and hg_t2_thaw_evz > 0 exclude each other"; }
  {   // FCONN F2
    const bool any = (ms.isMember("hg_fconn_mode") || ms.isMember("hg_fconn_b") || ms.isMember("hg_fconn_phiref") || ms.isMember("hg_fconn_min")
                      || ms.isMember("hg_fconn_max") || ms.isMember("hg_fconn_slope_ref"));
    if (any && p.t2_fconn_trait != 1) { return "model_settings.hg_fconn_* settings need hg_t2_fconn_trait = 1"; }
    if (p.t2_fconn_trait == 1 && !(p.t2 == 1 && p.t2_xpath == 1)) { return "model_settings.hg_t2_fconn_trait = 1 needs hg_t2 = 1 and hg_t2_xpath = 1"; }
    if (p.fconn_min > p.fconn_max) { return "model_settings.hg_fconn_min must be <= hg_fconn_max"; }
  }
  {   // T3
    const bool any = (p.t3_closure != 0 || p.t3_dlogkd_mehg != 0.0 || p.t3_fred != 0.0 || p.t3_wavail != 0.0 || p.t3_so4 != 0
                      || !p.t3_cls_cmt.empty() || !p.t3_so4_cmt.empty() || ms.isMember("hg_t3_so4_ks") || ms.isMember("hg_t3_so4_ki")
                      || ms.isMember("hg_t3_so4_sref"));
    if (any && p.t3 != 1) { return "model_settings.hg_t3_* settings need hg_t3 = 1"; }
    if (p.t3 == 1 && !(p.mehg == 1 && p.t2 == 1 && p.t2_diss == 1 && p.transport == 1 && p.t2_mehg_transport == 1)) {
      return "model_settings.hg_t3 = 1 needs hg_mehg = 1, hg_t2 = 1, hg_t2_diss = 1, hg_transport = 1 and hg_t2_mehg_transport = 1";
    }
    if (p.t3_fred > 0.0 && !(p.t3_closure == 1 && p.t2_evasion == 1 && p.t2_ev_diff == 1)) {
      return "model_settings.hg_t3_fred > 0 needs hg_t3_closure = 1 and hg_t2_ev_diff = 1";
    }
    if ((!p.t3_so4_cmt.empty() || ms.isMember("hg_t3_so4_ks") || ms.isMember("hg_t3_so4_ki") || ms.isMember("hg_t3_so4_sref")) && p.t3_so4 != 1) {
      return "model_settings.hg_t3_so4_class / _ks / _ki / _sref need hg_t3_so4 = 1";
    }
  }
  return "";
}

const int NPOOL = NUM_PFT * NUM_PFT_PART + NUM_PFT + 1;   // veg parts, standing dead, woody debris

// C snapshot of the column (g C/m2).
struct Snap {
  double veg[NUM_PFT][NUM_PFT_PART] = {};
  double dead[NUM_PFT] = {};
  double wd = 0.0;
  int nsl = 0;
  double soil[MAX_SOI_LAY] = {};
  double dz[MAX_SOI_LAY] = {};
  int type[MAX_SOI_LAY] = {};
};

// DOC step 2: the day's DOC leaving each layer (g C/m2/day) with the overland, lateral and vertical water (doc_days)
struct DocFlow { double ov[31][MAX_SOI_LAY] = {}, lat[31][MAX_SOI_LAY] = {}, out[31][MAX_SOI_LAY] = {}; };
// External C fluxes of one sub-step (g C/m2 over the sub-step).
struct Flux {
  double npp[NUM_PFT][NUM_PFT_PART] = {};   // net uptake (may be < 0: C loss without Hg)
  double decomp[MAX_SOI_LAY] = {};          // soil decomposition C (RH + CH4 production), by layer
  double doc[MAX_SOI_LAY] = {};             // DOC C exported, by layer
  double decomp_wd = 0.0;                   // woody debris RH
  double dep_soil = 0.0;                    // direct Hg deposition to the top soil layer (ug/m2), not C
  double veg_scale = 1.0;                   // multiplier of the vegetation uptake ratios (deposition series)
  double burn = 0.0;                        // fire C emission (aggregate, from the donor pot)
  double lateral = 0.0;                     // RTS lateral C export (aggregate, from the donor pot)
  double pot_decomp = 0.0;                  // RTS respiration (aggregate decomposition from the pot)
  // T1c transport sub-step (tr = 1; C unchanged): month's water (mm = L/m2) and layer state
  int    tr = 0;
  double q_in = 0.0, q_out = 0.0;           // infiltration, total drainage (mm/month; q_out: record only)
  double drain_l[MAX_SOI_LAY] = {};         // lateral drainage by soil layer (mm/month; Richards layer_drain)
  double liq[MAX_SOI_LAY] = {}, ice[MAX_SOI_LAY] = {}, por[MAX_SOI_LAY] = {};   // monthly mean liq / ice (mm), porosity (-)
  // T2 phase 1 surface sub-step (t2 = 1; BGC step only): month's deposition components (ug/m2), canopy, snow, radiation
  int    t2 = 0;
  double dep_wet = 0.0, dep_dry2 = 0.0, dep_dry0 = 0.0, dep_soil0 = 0.0;   // wet Hg(II), dry Hg(II), gross dry Hg(0), soil Hg(0) sink
  double lai[NUM_PFT] = {}, vegcov[NUM_PFT] = {};
  double swe = 0.0, melt = 0.0, sublim = 0.0;   // monthly-mean SWE (mm), melt and sublimation (mm/month)
  double sw = 0.0, cosz = 0.0, ndays = 30.0;    // mean shortwave (W/m2), 24-h mean cos zenith, days
  // T2 phase 2 (hg_t2_diss, transport sub-step): the month's days (mm/day; liq / ice mm at the end of the day)
  int    nd = 0;
  double dq_in[31] = {}, dq_over[31] = {};
  double d_drain[31][MAX_SOI_LAY] = {}, d_liq[31][MAX_SOI_LAY] = {}, d_ice[31][MAX_SOI_LAY] = {};
  // T2 phase 3: BGC step: GPP by PFT (g C/m2/month; INGPP with hg_gs_ingpp = 1), air T (C), CO2 (ppm), layer T (C); transport step: daily melt (mm/day)
  double gpp[NUM_PFT] = {}; double ta = 0.0, co2 = 0.0; double ts[MAX_SOI_LAY] = {};
  double d_melt[31] = {};
  double rain = 0.0;                        // T2 phase 4 (hg_wash, BGC step): the month's rainfall (mm)
  int    year = 0;                          // T2 phase 6b (transport step): calendar year (permafrost reference, thaw_track)
  int    cdoc_on = 0;                       // DOC step 1 (hg_t2_doc_hg = 1, transport step): d_cdoc set
  double d_cdoc[31][MAX_SOI_LAY] = {};      // the day's DOC concentration by layer (mg C/L; 0 = not a DOC layer)
  double cref_eff = 0.0;                    // D1b (hg_doc_cref = -1): the month's site reference concentration (0 = none yet)
  int    dhg_on = 0;                        // DOC step 2 (hg_t2_doc_hglim = 1, transport step): dfl set
  double gtrans = 1.0;                      // R (hg_t2_ev_light, BGC step): vascular-canopy ground transmission (-)
  DocFlow dfl;                              // DOC step 2: the day's DOC fluxes by layer
  int    wt_on = 0;                         // FCONN mode 2 (transport step): d_wt set
  double d_wt[31] = {};                     // FCONN mode 2: the day's water table depth (m)
  double slope = 0.0;                       // FCONN mode 3: cell slope (deg)
};

struct Acc {
  double uptake = 0, dep = 0, evasion = 0, export_ = 0, fire = 0, unexpl_closs = 0, unexpl_cgain = 0, spin = 0;
  double drain = 0, down = 0;   // T1c diagnostics: drainage export (part of export_), organic -> mineral transfer
  double foliar = 0, snowdep = 0, snowred = 0, snowmelt = 0, photored = 0;   // T2 diagnostics (parts of uptake / dep / evasion; melt internal)
  double runoff = 0, mixdown = 0;   // T2 phase 2: overland-flow export (part of export_), net organic -> mineral mixing
  double thawev = 0, thawex = 0;   // T2 phase 6b: thaw release re-emitted (part of evasion) / exported (part of export_)
  double ash = 0, partic = 0, wash = 0;   // T2 phase 4: fire Hg kept in ash (internal), RTS particulate export (part of export_),
                                         // canopy wash-off (part of dep)
  double soilev = 0, sink0 = 0, stomatal = 0, meltrun = 0;   // T2 phase 3: soil re-emission (part of evasion), ground Hg(0) sink (part of dep),
                                                             // stomatal uptake (part of foliar), melt Hg exported with the melt overland flow (part of runoff)
  double orgexp = 0;   // DOC step 1: export from the organic layers (part of export_, after the flow-path retention; diagnostic)
  double doccap = 0;   // DOC step 2: Hg(II) withheld by the Hg:DOC cap (stays dissolved in the layer; diagnostic)
  double soilev0 = 0, gtrans = 0;   // R: re-emission with G = 1 (diagnostic), ground transmission (sum of monthly values)
  double pw = 0, pn = 0;   // B: decay-weighted escape probability sum(decomp x P) / sum(decomp) of thawed layers (diagnostic)
  double t3red = 0;   // T3 (hg_t3_fred): Hg(0) from the reductive demethylation share that evades (part of evasion and soilev)
  double fcretain = 0, fcw = 0, fcn = 0, fcsum = 0, fcphi = 0, fcmon = 0;   // FCONN (switch on only): retained Hg, sum f x organic export
                                                                            // before retention, that export, sum of the months' f / phi, months
  void clear() { *this = Acc(); }
  void add(const Acc& o) {
    uptake += o.uptake; dep += o.dep; evasion += o.evasion; export_ += o.export_; fire += o.fire;
    unexpl_closs += o.unexpl_closs; unexpl_cgain += o.unexpl_cgain; spin += o.spin; drain += o.drain; down += o.down;
    foliar += o.foliar; snowdep += o.snowdep; snowred += o.snowred; snowmelt += o.snowmelt; photored += o.photored;
    runoff += o.runoff; mixdown += o.mixdown;
    soilev += o.soilev; sink0 += o.sink0; stomatal += o.stomatal; meltrun += o.meltrun;
    ash += o.ash; partic += o.partic; wash += o.wash;
    thawev += o.thawev; thawex += o.thawex;
    orgexp += o.orgexp; doccap += o.doccap; soilev0 += o.soilev0; gtrans += o.gtrans; pw += o.pw; pn += o.pn;
    t3red += o.t3red;
    fcretain += o.fcretain; fcw += o.fcw; fcn += o.fcn; fcsum += o.fcsum; fcphi += o.fcphi; fcmon += o.fcmon;
  }
  double net() const { return uptake + dep - evasion - export_ - fire + spin; }   // spin: spin-up jump
};

struct State {
  bool init = false;
  double veg[NUM_PFT][NUM_PFT_PART] = {};
  double dead[NUM_PFT] = {};
  double wd = 0.0;
  int nsl = 0;
  double soil[MAX_SOI_LAY] = {};
  double mehg[MAX_SOI_LAY] = {};
  double snow = 0.0;      // T2: snowpack Hg (ug/m2)
  double diss[MAX_SOI_LAY] = {};   // T2 phase 2: dissolved Hg by layer (ug/m2; not part of soil)
  double mpend = 0.0;     // T2 phase 3 (hg_t2_meltroute): snowmelt Hg released this month, delivered by the transport sub-step
  Acc m, y;               // this month / this year (outputs)
  Acc cum;                // since initialization (conservation diagnostic)
  double h_init = 0.0;    // total Hg at initialization
  double mehg_prod_m = 0.0, mehg_prod_y = 0.0;   // MeHg gross production (ug/m2) month / year
  // phase M1 diagnostics (not in the restart; no effect on any pool): substrate Hg of the producing layers, sum of
  // production x k_demeth (both per month), MeHg export diagnostic (ug/m2), Kd-equilibrium dissolved share (hg_t2_mehg_subst 2)
  double mehg_hsub_m = 0.0, mehg_hsub_y = 0.0, mehg_kdp_m = 0.0, mehg_kdp_y = 0.0, mehg_exp_m = 0.0, mehg_exp_y = 0.0;
  double phieq[MAX_SOI_LAY] = {};
  double mehg_prodl[MAX_SOI_LAY] = {};
  double pesc_l[MAX_SOI_LAY] = {};   // B (hg_t2_ev_diff): escape probability by layer of the month (diagnostic, not in the restart)
  double mehg_tbal_m = 0.0, mehg_tbal_y = 0.0;   // phase M2 item 2: transport-step MeHg balance error (ug/m2; 0 when off)   // phase M2: MeHg production of the month by layer (ug/m2; diagnostic, not in the restart)
  double mehg_dem_m = 0.0, mehg_dem_y = 0.0;   // T3 diagnostic: gross demethylation of the MeHg pool (P - dM; ug/m2)
  int cmt = -1;           // T3: the cohort's CMT (set by Cohort; not in the restart)
  int spun = 0;           // spin-up: 0 not done, 1 done, 2 gave up (geometry never repeated)
  int spin_tries = 0;
  double zmax = -1.0;     // T2 phase 6b: maximum thaw depth so far (m; -1 unset)
  double zpf = -1.0;      // T2 phase 6b: permafrost reference depth (max thaw depth in years <= hg_t2_thaw_ref_year; -1 unset)
  double vegtot() const { double s = 0; for (int i = 0; i < NUM_PFT; i++) for (int j = 0; j < NUM_PFT_PART; j++) s += veg[i][j]; return s; }
  double deadtot() const { double s = wd; for (int i = 0; i < NUM_PFT; i++) s += dead[i]; return s; }
  double soiltot() const { double s = 0; for (int i = 0; i < MAX_SOI_LAY; i++) s += soil[i]; return s; }
  double mehgtot() const { double s = 0; for (int i = 0; i < MAX_SOI_LAY; i++) s += mehg[i]; return s; }
  double disstot() const { double s = 0; for (int i = 0; i < MAX_SOI_LAY; i++) s += diss[i]; return s; }
  double total() const { return vegtot() + deadtot() + soiltot() + snow + disstot() + mpend; }
  // conservation residual since initialization (ug/m2); roundoff only
  double balance_error() const { return total() - h_init - cum.net(); }
};

inline bool is_mineral(int type) { return type >= 3; }   // CohortData m_soil.type: 0 moss, 1 shallow, 2 deep, 3 mineral
inline bool is_moss(int type) { return type == 0; }

// ---- DOC step 1 (hg_t2_doc; docs_src/DOC_EXPORT_step1_design.md, WORK_NOTES_hg_t2 section 19) -------------------------
// Diagnostic DOC pools (g C/m2) in the organic (shallow / deep) layers: production = hg_doc_fp x the month's layer
// decomposition C (RH + CH4 production; spread over the layer's thawed days), first-order mineralisation
// (hg_doc_tau at 10 C, hg_doc_q10, x hg_doc_frz on ice-dominated days), transport with the T2 daily water fractions of
// the dissolved Hg (overland, lateral drainage, vertical advection x hg_doc_vadv; capped at 0.9 per day; thawed zone
// only). The DOC C is never removed from soil C (diagnostic only). Organic-layer export reaches the stream with share
// fconn (hg_doc_fconn; -1 = the Hg flow-path share), the rest is "retained" (booked, leaves the pools); with
// hg_doc_minsink = 1 DOC entering a mineral layer is sorbed (sink). The day's concentration c = 1000 D / max(liq, 1)
// (mg C/L, clamped to [hg_doc_cmin, hg_doc_cmax]) drives the coupling hg_t2_doc_hg (organic Kd x (cref / c)^beta).
const int DOC_NSTATE = 4 + 2 * MAX_SOI_LAY;   // restart hg_doc (layout 2): init flag (2), nsl, cn, cd, dz[], d[]
struct DocState {
  bool init = false;
  int nsl = 0;
  double dz[MAX_SOI_LAY] = {}, d[MAX_SOI_LAY] = {};   // pool geometry (m), DOC pool by layer (g C/m2)
  // diagnostics of the month (_m) / year (_y), g C/m2 (wat: mm); not in the restart
  double prod_m = 0, min_m = 0, exp_m = 0, ret_m = 0, sink_m = 0, wat_m = 0, bal_m = 0;
  double prod_y = 0, min_y = 0, exp_y = 0, ret_y = 0, sink_y = 0, wat_y = 0, bal_y = 0;
  double conc_m[MAX_SOI_LAY] = {};   // month-mean concentration by DOC layer (mg C/L)
  // D1b: running sums (e-folding hg_doc_crefyr) of c x w and w, w = water leaving the organic DOC layers to the stream
  // (overland share + lateral drainage, mm), c = the day's layer concentration; cref_cur = cn / cd before this month
  double cn = 0, cd = 0, cref_cur = 0, cxn_m = 0, cxd_m = 0;
  double adj_m = 0, adj_y = 0;   // DOC step 2 (hg_doc_c_loss): RHSOM change of the month / year (g C/m2)
  double tot() const { double s = 0; for (int i = 0; i < MAX_SOI_LAY; i++) s += d[i]; return s; }
};
inline bool doc_layer(const Snap& b, int l) { return (b.type[l] == 1 || b.type[l] == 2) && b.soil[l] > 1.0e-9; }
inline bool doc_frozen(const Flux& f, int d, int l) { return f.d_ice[d][l] > 0.5 && f.d_ice[d][l] > f.d_liq[d][l]; }   // as the thawed zone
inline double doc_fconn(const Params& p, const Snap& b) {
  const int nb = std::min(b.nsl, MAX_SOI_LAY);
  int lm = -1; for (int l = 0; l < nb; l++) { if (is_mineral(b.type[l])) { lm = l; break; } }
  if (p.doc_fconn >= 0.0) { return p.doc_fconn; }
  return (p.t2_xpath == 1 && lm > 0) ? p.f_conn : 1.0;
}
// Start of the month: clear the month (and at currmind 0 the year) diagnostics; first call initialises empty pools; a
// changed layer geometry redistributes the whole pool over the DOC layers by soil C (none left: booked as sink).
inline void doc_geom(DocState& s, const Snap& b, int currmind) {
  s.prod_m = s.min_m = s.exp_m = s.ret_m = s.sink_m = s.wat_m = s.bal_m = 0.0; s.adj_m = 0.0;
  if (currmind == 0) { s.prod_y = s.min_y = s.exp_y = s.ret_y = s.sink_y = s.wat_y = s.bal_y = 0.0; s.adj_y = 0.0; }
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.conc_m[l] = 0.0; }
  const int nb = std::min(std::max(b.nsl, 0), MAX_SOI_LAY);
  if (!s.init) {
    for (int l = 0; l < MAX_SOI_LAY; l++) { s.d[l] = 0.0; }
    s.init = true;
  } else {
    bool same = (s.nsl == b.nsl);
    for (int l = 0; same && l < nb; l++) { if (s.dz[l] != b.dz[l]) { same = false; } }
    if (!same) {
      const double T = s.tot(); double W = 0.0;
      for (int l = 0; l < nb; l++) { if (doc_layer(b, l)) { W += b.soil[l]; } }
      for (int l = 0; l < MAX_SOI_LAY; l++) { s.d[l] = 0.0; }
      if (W > 0.0) {
        double left = T; int last = -1;
        for (int l = 0; l < nb; l++) { if (doc_layer(b, l)) { const double h = T * b.soil[l] / W; s.d[l] = h; left -= h; last = l; } }
        s.d[last] += left;
      } else { s.sink_m += T; s.sink_y += T; }   // no DOC layer left: the pool is lost (booked as sink)
    }
  }
  s.nsl = b.nsl;
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.dz[l] = (l < nb) ? b.dz[l] : 0.0; if (l >= nb) { s.d[l] = 0.0; } }
}
// DOC step 2 (hg_doc_kdoc): dissolved share of a DOC layer's pool, liq / (liq + kdoc M), M = soil C x 2e-3 kg OM
inline double doc_phi(const Params& p, const Snap& b, int l, double liq) {
  if (!doc_layer(b, l)) { return 1.0; }
  const double den = liq + p.doc_kdoc * std::fmax(0.0, b.soil[l]) * 2.0e-3;
  return (den > 0.0) ? liq / den : 0.0;
}
// The month's days: rh = the month's layer decomposition C (g C/m2), ts = daily layer T (C); cday (optional) receives
// the day's concentration by layer (0 for non-DOC layers). bal_m = change of the pools - (prod - min - exp - ret - sink).
inline void doc_days(const Params& p, DocState& s, const Snap& b, const Flux& f, const double* rh,
                     const double (*ts)[MAX_SOI_LAY], double (*cday)[MAX_SOI_LAY], DocFlow* dfo = nullptr) {
  const int nb = std::min(std::max(b.nsl, 0), MAX_SOI_LAY);
  if (dfo) { *dfo = DocFlow(); }   // DOC step 2: the day's DOC fluxes (hg_t2_doc_hglim)
  const int nd = std::min(31, std::max(0, f.nd));
  const double t0 = s.tot();
  s.cref_cur = (s.cd > 0.0) ? s.cn / s.cd : 0.0; s.cxn_m = 0.0; s.cxd_m = 0.0;   // D1b: reference from the previous months
  double cdl[MAX_SOI_LAY] = {};
  double prod = 0, mn = 0, ex = 0, rt = 0, sk = 0, wat = 0;
  int lm = -1; for (int l = 0; l < nb; l++) { if (is_mineral(b.type[l])) { lm = l; break; } }
  const double fc = doc_fconn(p, b);
  double ztop[MAX_SOI_LAY] = {}, pm[MAX_SOI_LAY] = {}; int nth[MAX_SOI_LAY] = {};
  { double z = 0.0; for (int l = 0; l < nb; l++) { ztop[l] = z; z += std::fmax(0.0, b.dz[l]); } }
  for (int l = 0; l < nb; l++) {
    if (doc_layer(b, l)) { pm[l] = p.doc_fp * std::fmax(0.0, rh[l]); }
    for (int d = 0; d < nd; d++) { if (!doc_frozen(f, d, l)) { nth[l]++; } }
  }
  if (cday) { for (int d = 0; d < 31; d++) for (int l = 0; l < MAX_SOI_LAY; l++) { cday[d][l] = 0.0; } }
  if (nd == 0) { for (int l = 0; l < nb; l++) { s.d[l] += pm[l]; prod += pm[l]; } }
  for (int d = 0; d < nd; d++) {
    for (int l = 0; l < nb; l++) {
      if (pm[l] > 0.0) {   // production: spread over the thawed days (evenly over the month if none)
        const double x = (nth[l] > 0) ? (doc_frozen(f, d, l) ? 0.0 : pm[l] / nth[l]) : pm[l] / nd;
        s.d[l] += x; prod += x;
      }
      if (s.d[l] > 0.0) {   // mineralisation
        const double T = (ts != nullptr && std::isfinite(ts[d][l])) ? ts[d][l] : 10.0;
        double k = std::pow(p.doc_q10, (T - 10.0) / 10.0) / p.doc_tau;
        if (doc_frozen(f, d, l)) { k *= p.doc_frz; }
        const double x = s.d[l] * (1.0 - std::exp(-k));
        s.d[l] -= x; mn += x;
      }
      if (doc_layer(b, l)) {
        double dw = s.d[l];
        if (p.doc_kdoc > 0.0) { dw *= doc_phi(p, b, l, std::fmax(0.0, f.d_liq[d][l])); }   // DOC step 2: dissolved part only
        const double c = std::fmin(p.doc_cmax, std::fmax(p.doc_cmin, 1000.0 * dw / std::fmax(1.0, f.d_liq[d][l])));
        if (cday) { cday[d][l] = c; }
        cdl[l] = c; s.conc_m[l] += c / nd;
      }
    }
    // transport: the thawed zone and the water fractions of diss_transport_
    int tb = -1; double Z = 0.0, D = 0.0;
    for (int l = 0; l < nb; l++) {
      if (doc_frozen(f, d, l)) { break; }
      tb = l; Z += std::fmax(0.0, b.dz[l]); D += std::fmax(0.0, f.d_drain[d][l]);
    }
    if (tb < 0 || !(Z > 0.0)) { continue; }
    const double qo = std::fmax(0.0, f.dq_over[d]);
    double fo = 0.0; int nz = 0;
    if (qo > 0.0) {
      double lz = 0.0;
      for (int l = 0; l <= tb; l++) { if (l == 0 || ztop[l] < p.z_runoff) { lz += std::fmax(0.0, f.d_liq[d][l]); nz = l + 1; } }
      fo = qo / (qo + lz); wat += qo;
    }
    const double qi = std::fmax(0.0, f.dq_in[d]);
    double ov[MAX_SOI_LAY] = {}, out[MAX_SOI_LAY] = {}, lat[MAX_SOI_LAY] = {}, z = 0.0, Dc = 0.0;
    for (int l = 0; l <= tb; l++) {
      z += std::fmax(0.0, b.dz[l]); const double dl = std::fmax(0.0, f.d_drain[d][l]); Dc += dl;
      if (!is_mineral(b.type[l])) { wat += dl; }
      const double qv = (l < tb) ? std::fmax(0.0, (qi - D) * (1.0 - z / Z) + (D - Dc)) : 0.0;
      const double liq = std::fmax(0.0, f.d_liq[d][l]);
      double fv = 0.0, fl = 0.0, fr = (l < nz) ? fo : 0.0;
      if (liq > 1.0e-9) { fv = p.doc_vadv * qv / liq; fl = dl / liq; }
      const double ft = fv + fl + fr;
      if (ft > 0.9) { fv *= 0.9 / ft; fl *= 0.9 / ft; fr *= 0.9 / ft; }
      double dm = s.d[l];
      if (p.doc_kdoc > 0.0 && doc_layer(b, l)) { dm *= doc_phi(p, b, l, liq); }   // DOC step 2: only the dissolved DOC moves
      ov[l] = fr * dm; out[l] = fv * dm; lat[l] = fl * dm;
      if (doc_layer(b, l)) { const double w = (fr + fl) * liq; s.cxn_m += cdl[l] * w; s.cxd_m += w; }   // D1b
    }
    for (int l = 0; l <= tb; l++) {
      s.d[l] -= ov[l] + out[l] + lat[l];
      if (dfo) { dfo->ov[d][l] = ov[l]; dfo->lat[d][l] = lat[l]; dfo->out[d][l] = out[l]; }   // DOC step 2
      const double e = ov[l] + lat[l];
      if (lm < 0 || l < lm) { const double r = e * (1.0 - fc); rt += r; ex += e - r; } else { ex += e; }
      if (l < tb) {
        if (is_mineral(b.type[l + 1]) && p.doc_minsink == 1) { sk += out[l]; } else { s.d[l + 1] += out[l]; }
      }
    }
  }
  s.prod_m += prod; s.min_m += mn; s.exp_m += ex; s.ret_m += rt; s.sink_m += sk; s.wat_m += wat;
  s.prod_y += prod; s.min_y += mn; s.exp_y += ex; s.ret_y += rt; s.sink_y += sk; s.wat_y += wat;
  const double bal = (s.tot() - t0) - (prod - mn - ex - rt - sk);
  s.bal_m += bal; s.bal_y += bal;
  const double a = std::exp(-1.0 / (12.0 * p.doc_crefyr));   // D1b: running sums after the month
  s.cn = s.cn * a + s.cxn_m; s.cd = s.cd * a + s.cxd_m;
}
inline void doc_pack(const DocState& s, double* v) {
  v[0] = s.init ? 2.0 : 0.0; v[1] = s.nsl; v[2] = s.cn; v[3] = s.cd;
  for (int l = 0; l < MAX_SOI_LAY; l++) { v[4 + l] = s.dz[l]; v[4 + MAX_SOI_LAY + l] = s.d[l]; }
}
inline void doc_unpack(DocState& s, const double* v) {
  s = DocState(); s.init = (v[0] == 2.0); s.nsl = (int)v[1]; s.cn = v[2]; s.cd = v[3];
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.dz[l] = v[4 + l]; s.d[l] = v[4 + MAX_SOI_LAY + l]; }
}

// Initialize Hg from C x RHgC (soil by layer type; vegetation, standing dead and woody debris at the
// tissue ratios: leaf ratio for standing dead and woody debris).
inline void initialize(const Params& p, State& s, const Snap& c) {
  const double rv[NUM_PFT_PART] = {p.r_leaf, p.r_stem, p.r_root};
  for (int i = 0; i < NUM_PFT; i++) {
    for (int j = 0; j < NUM_PFT_PART; j++) { s.veg[i][j] = std::fmax(0.0, c.veg[i][j]) * rv[j]; }
    s.dead[i] = std::fmax(0.0, c.dead[i]) * p.r_leaf;
  }
  s.wd = std::fmax(0.0, c.wd) * p.r_leaf;
  s.nsl = c.nsl;
  for (int l = 0; l < MAX_SOI_LAY; l++) {
    s.soil[l] = (l < c.nsl) ? std::fmax(0.0, c.soil[l]) * (is_mineral(c.type[l]) ? p.r_min : p.r_org) : 0.0;
    s.mehg[l] = 0.0;
  }
  s.snow = 0.0;
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.diss[l] = 0.0; }
  s.init = true;
  s.cum.clear();
  s.h_init = s.total();
}

inline double ratio_(double h, double c) { return (c > 1.0e-12 && h > 0.0) ? h / c : 0.0; }

inline bool same_geometry(const Snap& a, const Snap& b) {
  if (a.nsl != b.nsl) { return false; }
  for (int l = 0; l < a.nsl; l++) { if (a.dz[l] != b.dz[l]) { return false; } }
  return true;
}

// T1c: transport of dissolved Hg (see Params). Contiguous unfrozen layers from the top (not ice-dominated:
// ice <= 0.5 mm or ice <= liq; a dry moss layer passes the water). Water of the month (mm = L/m2):
//   lateral drainage d_l = the model's own layer drainage (Richards layer_drain, saturated layers above the
//   drainage depth) -> its dissolved Hg is exported (HG_DRAIN);
//   vertical flux at the bottom of layer l: (q_in - D) (1 - z_l / Z) + (D - sum_{k<=l} d_k) >= 0, i.e. the
//   infiltration not drained laterally (ET, storage) is removed linearly with depth, the drained water where
//   the model drains it; zero at the bottom of the unfrozen zone (no flow into frozen ground).
// Dissolved concentration c_l = Hg_l / (liq_l + Kd M_l); M: organic layers C / 0.5 (organic matter),
// mineral (1 - por) dz 2650 kg/m3. MeHg moves with its layer's Hg (same fraction). Explicit upwind, outflow
// fraction capped at 0.9. Linear in Hg.
inline void transport_(const Params& p, State& s, const Snap& b, const Flux& f, Acc& acc) {
  const int nb = std::min(b.nsl, MAX_SOI_LAY);
  const double qi = std::fmax(0.0, f.q_in);
  int tb = -1; double Z = 0.0, D = 0.0;
  for (int l = 0; l < nb; l++) {
    if (f.ice[l] > 0.5 && f.ice[l] > f.liq[l]) { break; }   // frozen (ice-dominated) layer: the water stops
    tb = l; Z += std::fmax(0.0, b.dz[l]); D += std::fmax(0.0, f.drain_l[l]);
  }
  if (tb < 0 || !(Z > 0.0) || !(qi > 0.0 || D > 0.0)) { return; }
  const double kdo = std::pow(10.0, p.log_kd_org), kdm = std::pow(10.0, p.log_kd_min);
  double out[MAX_SOI_LAY] = {}, lat[MAX_SOI_LAY] = {}, mout[MAX_SOI_LAY] = {}, z = 0.0, Dc = 0.0;
  for (int l = 0; l <= tb; l++) {
    z += std::fmax(0.0, b.dz[l]); const double dl = std::fmax(0.0, f.drain_l[l]); Dc += dl;
    const double qv = (l < tb) ? std::fmax(0.0, (qi - D) * (1.0 - z / Z) + (D - Dc)) : 0.0;
    const bool mn = is_mineral(b.type[l]);
    const double M = mn ? (1.0 - std::fmin(1.0, std::fmax(0.0, f.por[l]))) * std::fmax(0.0, b.dz[l]) * 2650.0
                        : std::fmax(0.0, b.soil[l]) * 2.0e-3;
    const double den = f.liq[l] + (mn ? kdm : kdo) * M;
    if (!(den > 0.0)) { continue; }
    double fv = qv / den, fl = dl / den; const double ft = fv + fl;
    if (ft > 0.9) { fv *= 0.9 / ft; fl *= 0.9 / ft; }
    const double h = std::fmax(0.0, s.soil[l]), m = std::fmax(0.0, s.mehg[l]);
    out[l] = fv * h; lat[l] = fl * h; mout[l] = (fv + fl) * m;
  }
  for (int l = 0; l <= tb; l++) {
    s.soil[l] -= out[l] + lat[l];
    const double mfrac = (out[l] + lat[l] > 0.0) ? out[l] / (out[l] + lat[l]) : 0.0;
    s.mehg[l] -= mout[l];
    acc.export_ += lat[l]; acc.drain += lat[l];
    if (l < tb) {
      s.soil[l + 1] += out[l]; s.mehg[l + 1] += mout[l] * mfrac;
      if (!is_mineral(b.type[l]) && is_mineral(b.type[l + 1])) { acc.down += out[l]; }
    }
    if (s.mehg[l] > s.soil[l]) { s.mehg[l] = std::fmax(0.0, s.soil[l]); }
    if (s.mehg[l] < 0.0) { s.mehg[l] = 0.0; }
  }
}

// T2 phase 6b: thaw depth of the month (daily maximum of the bottom of the contiguous thawed zone from the top; monthly
// mean ice / liq without days) -> running maximum zmax, and zpf while f.year <= hg_t2_thaw_ref_year. No Hg change.
inline double thaw_depth(const Snap& b, const Flux& f) {
  const int nb = std::min(b.nsl, MAX_SOI_LAY);
  const int nd = std::min(31, std::max(0, f.nd));
  double zt = 0.0;
  for (int d = 0; d < std::max(1, nd); d++) {
    double z = 0.0;
    for (int l = 0; l < nb; l++) {
      const double ice = (nd > 0) ? f.d_ice[d][l] : f.ice[l], liq = (nd > 0) ? f.d_liq[d][l] : f.liq[l];
      if (ice > 0.5 && ice > liq) { break; }
      z += std::fmax(0.0, b.dz[l]);
    }
    zt = std::fmax(zt, z);
  }
  return zt;
}
inline void thaw_track(const Params& p, State& s, const Snap& b, const Flux& f) {
  if (!(p.t2 == 1 && (p.t2_deepspread == 1 || p.t2_thawrel == 1)) || !s.init) { return; }
  const double z = thaw_depth(b, f);
  s.zmax = std::fmax(s.zmax, z);
  if (f.year <= p.thaw_ref_year) { s.zpf = std::fmax(s.zpf, z); }
}

// FCONN F2: phi of the month (mode 1 thaw path, 2 water table) or the slope ratio (mode 3); lm = first mineral layer (> 0)
inline double fconn_phi(const Params& p, const Snap& b, const Flux& f, int lm) {
  if (p.fconn_mode == 3) {
    const double r = std::sin(p.fconn_slope_ref * 3.14159265358979323846 / 180.0);
    return (r > 0.0) ? std::sin(std::fmax(0.0, std::fmin(89.0, f.slope)) * 3.14159265358979323846 / 180.0) / r : 1.0;
  }
  double zo = 0.0; for (int l = 0; l < std::min(lm, MAX_SOI_LAY); l++) { zo += std::fmax(0.0, b.dz[l]); }
  if (!(zo > 0.0)) { return 1.0; }
  if (p.fconn_mode == 2) {
    const int nd = std::min(31, std::max(0, f.nd)); double a = 0.0; int n = 0;
    if (f.wt_on == 1) { for (int d = 0; d < nd; d++) { if (std::isfinite(f.d_wt[d])) { a += std::fmax(0.0, std::fmin(1.0, (zo - f.d_wt[d]) / zo)); n++; } } }
    return (n > 0) ? a / n : 1.0;
  }
  const double zt = thaw_depth(b, f);
  return (zt <= zo) ? 1.0 : zo / zt;
}
// FCONN F2: the month's flow-path share (b = 0: exactly p.f_conn)
inline double fconn_eff(const Params& p, double phi) {
  const double x = (p.fconn_mode == 3) ? phi : phi / p.fconn_phiref;
  return std::fmin(p.fconn_max, std::fmax(p.fconn_min, p.f_conn * std::pow(std::fmax(0.0, x), p.fconn_b)));
}

// T2 phase 2: daily sorption, overland / lateral / vertical transport of the dissolved Hg, then monthly mixing (see top).
// T3 methylation rate factor of a CMT: g_class (hg_t3_class) x f_SO4 (hg_t3_so4); exactly 1 at the defaults
inline double t3_so4_raw(const Params& p, double S) { return (S / (p.t3_so4_ks + S)) * (p.t3_so4_ki / (p.t3_so4_ki + S)); }
inline double t3_rate(const Params& p, int cmt) {
  if (p.t3 != 1) { return 1.0; }
  double g = 1.0;
  for (size_t i = 0; i < p.t3_cls_cmt.size(); i++) { if (p.t3_cls_cmt[i] == cmt) { g = p.t3_cls_g[i]; } }
  if (p.t3_so4 == 1) {
    double S = p.t3_so4_sref;
    for (size_t i = 0; i < p.t3_so4_cmt.size(); i++) { if (p.t3_so4_cmt[i] == cmt) { S = p.t3_so4_s[i]; } }
    if (S != p.t3_so4_sref) { g *= t3_so4_raw(p, S) / t3_so4_raw(p, p.t3_so4_sref); }
  }
  return g;
}
// T3 (T7): MeHg / Hg(II) equilibrium dissolved-share ratio phi_M / phi_H for Kd_M = Kd_H 10^dlogkd (liq mm, kd x M)
inline double t3_phir(double liq, double kdM, double dl) {
  const double a = liq + kdM, b = liq + kdM * std::pow(10.0, dl);
  return (b > 0.0) ? a / b : 1.0;
}
inline void diss_transport_(const Params& p, State& s, const Snap& b, const Flux& f, Acc& acc) {
  const int nb = std::min(b.nsl, MAX_SOI_LAY);
  if (nb <= 0) { return; }
  const double kdo = std::pow(10.0, p.t2_log_kd_org), kdm = std::pow(10.0, p.log_kd_min);
  const double kdh = (p.t2_kdsplit == 1) ? std::pow(10.0, p.t2_log_kd_org + p.t2_dlog_kd_hum) : kdo;   // phase 5b: humic Kd
  const double ks = 1.0 - std::exp(-1.0 / p.tau_sorb);
  // phase 5b (hg_t2_xpath): first mineral layer (receives the flow-path retention), share reaching the stream
  int lm = -1; for (int l = 0; l < nb; l++) { if (is_mineral(b.type[l])) { lm = l; break; } }
  double fcx = (p.t2_xpath == 1 && lm > 0) ? p.f_conn : 1.0;
  const bool fct = (p.t2_fconn_trait == 1 && p.t2_xpath == 1 && lm > 0);   // FCONN F2
  if (fct) { const double ph = fconn_phi(p, b, f, lm); fcx = fconn_eff(p, ph); acc.fcsum += fcx; acc.fcphi += ph; acc.fcmon += 1.0; }
  double M[MAX_SOI_LAY] = {}, ztop[MAX_SOI_LAY] = {};
  { double z = 0.0;
    for (int l = 0; l < nb; l++) {
      const bool mn = is_mineral(b.type[l]);
      M[l] = mn ? (1.0 - std::fmin(1.0, std::fmax(0.0, f.por[l]))) * std::fmax(0.0, b.dz[l]) * 2650.0
                : (is_moss(b.type[l]) ? std::fmax(0.0, b.dz[l]) * p.rho_moss : std::fmax(0.0, b.soil[l]) * 2.0e-3);
      ztop[l] = z; z += std::fmax(0.0, b.dz[l]);
    } }
  if (p.t2_mehg_subst == 2 || (p.t3 == 1 && p.t3_wavail > 0.0)) {   // phase M1: Kd-equilibrium dissolved share of the month (monthly mean liquid water)
    for (int l = 0; l < MAX_SOI_LAY; l++) { s.phieq[l] = 0.0; }
    for (int l = 0; l < nb; l++) {
      const double liq = std::fmax(0.0, f.liq[l]);
      const double den = liq + (is_mineral(b.type[l]) ? kdm : ((b.type[l] == 2) ? kdh : kdo)) * M[l];
      s.phieq[l] = (den > 0.0) ? liq / den : 0.0;
    } }
  // phase 5c (hg_t2_deeproute): receiving layer ld of the share fdp of the flow-path retention (layer containing hg_z_deep,
  // at least lm, at most the deepest layer); the rest of the retention stays with lm as in phase 5b
  int ld = lm; double fdp = 0.0;
  if (p.t2_deeproute == 1 && fcx < 1.0 && lm > 0) {
    fdp = p.f_deep;
    for (int l = lm; l < nb; l++) { if (ztop[l] <= p.z_deep) { ld = l; } }
  }
  // phase 6b (hg_t2_deepspread): the routed share to the layers from lm down with top >= zmax (frozen), by soil C
  double wsp[MAX_SOI_LAY] = {}; int lsp = -1;
  if (p.t2_deepspread == 1 && fdp > 0.0 && s.zmax >= 0.0) {
    double W = 0.0;
    for (int l = lm; l < nb; l++) { if (ztop[l] >= s.zmax && b.soil[l] > 0.0) { W += b.soil[l]; } }
    if (W > 0.0) { for (int l = lm; l < nb; l++) { if (ztop[l] >= s.zmax && b.soil[l] > 0.0) { wsp[l] = b.soil[l] / W; lsp = l; } } }
  }
  const auto retain = [&](double x) {   // x >= 0: retained dissolved Hg -> lm / ld (booked organic -> mineral)
    const double xd = x * fdp; s.diss[lm] += x - xd; acc.down += x;
    if (lsp < 0) { s.diss[ld] += xd; return; }
    double left = xd;
    for (int l = lm; l < lsp; l++) { if (wsp[l] > 0.0) { const double h = xd * wsp[l]; s.diss[l] += h; left -= h; } }
    s.diss[lsp] += left;   // exact conservation
  };
  // phase M2 item 2 (hg_t2_mehg_transport): MeHg retained on the flow path goes where the Hg goes (lm / ld / spread)
  const bool mt = (p.t2_mehg_transport == 1 && p.mehg == 1);
  double mb0 = 0.0, mexp = 0.0, mclamp = 0.0;
  if (mt) { for (int l = 0; l < MAX_SOI_LAY; l++) { mb0 += s.mehg[l]; } }
  const bool cl = (p.t3 == 1 && p.t3_closure == 1 && mt);   // T3: MeHg moves are THg moves (MeHg carried in the sorbed pool)
  const bool rk = (p.t3 == 1 && p.t3_dlogkd_mehg != 0.0);  // T3 (T7): MeHg Kd offset
  const auto retain_m = [&](double x) {
    const double xd = x * fdp; s.mehg[lm] += x - xd; if (cl) { s.soil[lm] += x - xd; }
    if (lsp < 0) { s.mehg[ld] += xd; if (cl) { s.soil[ld] += xd; } return; }
    double left = xd;
    for (int l = lm; l < lsp; l++) { if (wsp[l] > 0.0) { const double h = xd * wsp[l]; s.mehg[l] += h; if (cl) { s.soil[l] += h; } left -= h; } }
    s.mehg[lsp] += left; if (cl) { s.soil[lsp] += left; }
  };
  double kml[MAX_SOI_LAY] = {}, lql[MAX_SOI_LAY] = {};   // T3: the day's Kd x M and liquid water by layer
  const int nd = std::min(31, std::max(0, f.nd));
  // T2 phase 3 (hg_t2_meltroute): the month's snowmelt Hg arrives with the day's melt; the overland share of the
  // day's surface water (qover / (qover + qinfl)) is exported, the rest enters the top layer's dissolved pool
  const double mp0 = s.mpend; double msum = 0.0;
  for (int d = 0; d < nd; d++) { msum += std::fmax(0.0, f.d_melt[d]); }
  for (int d = 0; d < nd; d++) {
    if (mp0 > 0.0) {
      double x = (msum > 0.0) ? mp0 * std::fmax(0.0, f.d_melt[d]) / msum : ((d == 0) ? mp0 : 0.0);
      if (d == nd - 1 || x > s.mpend) { x = s.mpend; }
      s.mpend -= x;
      const double qo = std::fmax(0.0, f.dq_over[d]), qi = std::fmax(0.0, f.dq_in[d]);
      const double xo = (qo + qi > 0.0) ? x * qo / (qo + qi) : 0.0;
      const double xr = xo * (1.0 - fcx), xe = xo - xr;   // phase 5b: flow-path retention of the melt overland share
      s.diss[0] += x - xo; acc.export_ += xe; acc.runoff += xe; acc.meltrun += xe;
      if (xr > 0.0) { retain(xr); }
    }
    // sorption in every layer toward the Kd equilibrium of the day's liquid water
    for (int l = 0; l < nb; l++) {
      const double liq = std::fmax(0.0, f.d_liq[d][l]);
      double kd = is_mineral(b.type[l]) ? kdm : ((b.type[l] == 2) ? kdh : kdo);
      const double crf = (p.doc_cref > 0.0) ? p.doc_cref : f.cref_eff;   // D1b: -1 = the site running mean
      if (f.cdoc_on == 1 && p.t2_doc_hg == 1 && !is_mineral(b.type[l]) && f.d_cdoc[d][l] > 0.0 && crf > 0.0) {   // DOC step 1: DOC-scaled organic Kd
        kd *= std::pow(crf / f.d_cdoc[d][l], p.doc_beta);
      }
      const double den = liq + kd * M[l];
      const double phi = (den > 0.0) ? liq / den : 0.0;
      if (rk) { kml[l] = kd * M[l]; lql[l] = liq; }
      if (cl) {   // T3: the dissolved pool is Hg(II) only; target phi x (THg - MeHg)
        const double mh = std::fmin(std::fmax(0.0, s.mehg[l]), std::fmax(0.0, s.soil[l] + s.diss[l]));
        const double dx = (phi * std::fmax(0.0, s.soil[l] + s.diss[l] - mh) - s.diss[l]) * ks;
        s.diss[l] += dx; s.soil[l] -= dx;
        if (s.soil[l] < mh) { const double y = std::fmin(mh - s.soil[l], std::fmax(0.0, s.diss[l])); s.soil[l] += y; s.diss[l] -= y; }
        if (s.diss[l] < 0.0) { s.soil[l] += s.diss[l]; s.diss[l] = 0.0; }
        continue;
      }
      const double dx = (phi * (s.soil[l] + s.diss[l]) - s.diss[l]) * ks;
      s.diss[l] += dx; s.soil[l] -= dx;
      if (s.soil[l] < 0.0) { s.diss[l] += s.soil[l]; s.soil[l] = 0.0; }
      if (s.diss[l] < 0.0) { s.soil[l] += s.diss[l]; s.diss[l] = 0.0; }
    }
    // thawed zone from the top
    int tb = -1; double Z = 0.0, D = 0.0;
    for (int l = 0; l < nb; l++) {
      if (f.d_ice[d][l] > 0.5 && f.d_ice[d][l] > f.d_liq[d][l]) { break; }
      tb = l; Z += std::fmax(0.0, b.dz[l]); D += std::fmax(0.0, f.d_drain[d][l]);
    }
    if (tb < 0 || !(Z > 0.0)) { continue; }
    // overland flow: mixing zone = thawed layers starting above z_runoff (at least the top layer)
    const double qo = std::fmax(0.0, f.dq_over[d]);
    double fo = 0.0; int nz = 0;
    if (qo > 0.0) {
      double lz = 0.0;
      for (int l = 0; l <= tb; l++) { if (l == 0 || ztop[l] < p.z_runoff) { lz += std::fmax(0.0, f.d_liq[d][l]); nz = l + 1; } }
      fo = qo / (qo + lz);
    }
    // lateral drainage and vertical advection (T1c water profile); all fractions act on the same diss
    const double qi = std::fmax(0.0, f.dq_in[d]);
    double ov[MAX_SOI_LAY] = {}, out[MAX_SOI_LAY] = {}, lat[MAX_SOI_LAY] = {}, z = 0.0, Dc = 0.0;
    for (int l = 0; l <= tb; l++) {
      z += std::fmax(0.0, b.dz[l]); const double dl = std::fmax(0.0, f.d_drain[d][l]); Dc += dl;
      const double qv = (l < tb) ? std::fmax(0.0, (qi - D) * (1.0 - z / Z) + (D - Dc)) : 0.0;
      const double liq = std::fmax(0.0, f.d_liq[d][l]);
      double fv = 0.0, fl = 0.0, fr = (l < nz) ? fo : 0.0;
      if (liq > 1.0e-9) { fv = p.v_adv * qv / liq; fl = dl / liq; }
      const double ft = fv + fl + fr;
      if (ft > 0.9) { fv *= 0.9 / ft; fl *= 0.9 / ft; fr *= 0.9 / ft; }
      ov[l] = fr * s.diss[l]; out[l] = fv * s.diss[l]; lat[l] = fl * s.diss[l];
    }
    double mov[MAX_SOI_LAY] = {}, mot[MAX_SOI_LAY] = {}, mla[MAX_SOI_LAY] = {};   // phase M2: MeHg with the same transfers
    if (mt) {
      // phase M4 C: the thawed layer lying directly on a frozen layer today (perched snowmelt state)
      const bool perch = (p.t2_mehg_frzmob < 1.0) && (tb + 1 < nb) && (f.d_ice[d][tb + 1] > 0.5 && f.d_ice[d][tb + 1] > f.d_liq[d][tb + 1]);
      for (int l = 0; l <= tb; l++) {
        const double d0 = s.diss[l], h0 = s.soil[l] + s.diss[l], m0 = std::fmax(0.0, s.mehg[l]);
        if (d0 > 0.0 && h0 > 0.0 && m0 > 0.0) {
          const double mf = (perch && l == tb) ? p.t2_mehg_mobfac * p.t2_mehg_frzmob : p.t2_mehg_mobfac;
          double fm;
          if (!(cl || rk)) { fm = m0 * std::fmin(1.0, mf * d0 / h0) / d0; }   // mobile MeHg per unit dissolved Hg
          else {   // T3: Hg(II) dissolved share (closure) x phi_M / phi_H (Kd offset)
            const double h2 = cl ? h0 - std::fmin(m0, h0) : h0;
            double sh = (h2 > 0.0) ? d0 / h2 : 0.0;
            if (rk) { sh *= t3_phir(lql[l], kml[l], p.t3_dlogkd_mehg); }
            fm = m0 * std::fmin(1.0, mf * sh) / d0;
          }
          mov[l] = fm * ov[l]; mot[l] = fm * out[l]; mla[l] = fm * lat[l];
          if (p.t2_mehg_zrun > 0.0 && l > 0 && !(ztop[l] < p.t2_mehg_zrun)) { mov[l] = 0.0; }   // phase M4 B: MeHg overland zone
        }
      }
    }
    if (p.t2_doc_hglim == 1 && f.dhg_on == 1) {   // DOC step 2 (E5): Hg(II) leaving a DOC layer <= eps x layer Hg(II):C x DOC flux
      for (int l = 0; l <= tb; l++) {
        const bool isd = doc_layer(b, l), ism = (p.doc_capmoss == 1 && is_moss(b.type[l]));
        if (!(isd || ism)) { continue; }
        double r = 0.0;
        if (isd) { const double h2 = s.soil[l] + s.diss[l] - ((p.mehg == 1) ? std::fmax(0.0, s.mehg[l]) : 0.0); r = p.doc_eps * std::fmax(0.0, h2) / b.soil[l]; }
        const double c3[3] = {r * f.dfl.ov[d][l], r * f.dfl.lat[d][l], r * f.dfl.out[d][l]};
        const double m3[3] = {(mt && !cl) ? mov[l] : 0.0, (mt && !cl) ? mla[l] : 0.0, (mt && !cl) ? mot[l] : 0.0};   // T3 closure: Hg(II) transfers only
        double* x3[3] = {&ov[l], &lat[l], &out[l]};
        for (int k = 0; k < 3; k++) {
          if (*x3[k] - m3[k] > c3[k]) { const double nx = m3[k] + c3[k]; acc.doccap += *x3[k] - nx; *x3[k] = nx; }
        }
      }
    }
    for (int l = 0; l <= tb; l++) {
      const double h0 = s.soil[l] + s.diss[l];   // phase M1: MeHg share of the layer Hg before the day's removal
      const double rme = (p.mehg == 1 && h0 > 0.0) ? std::fmin(1.0, std::fmax(0.0, s.mehg[l]) / h0) : 0.0;
      s.diss[l] -= ov[l] + out[l] + lat[l];
      if (cl) {   // T3: the MeHg transfers leave the layer's THg (sorbed pool first)
        const double xm = std::fmin(mov[l] + mot[l] + mla[l], std::fmax(0.0, s.mehg[l]));
        const double k3 = (mov[l] + mot[l] + mla[l] > 0.0) ? xm / (mov[l] + mot[l] + mla[l]) : 0.0;
        mov[l] *= k3; mot[l] *= k3; mla[l] *= k3;
        const double xs = std::fmin(xm, std::fmax(0.0, s.soil[l])); s.soil[l] -= xs; s.diss[l] -= xm - xs;
      }
      if (mt) { s.mehg[l] -= mov[l] + mot[l] + mla[l]; if (s.mehg[l] < 0.0) { s.mehg[l] = 0.0; } }
      if (fcx < 1.0 && l < lm) {   // phase 5b: organic-layer export, the share 1 - f_conn retained on the flow path
        const double ro = ov[l] * (1.0 - fcx), rl = lat[l] * (1.0 - fcx);
        if (fct) { const double x0 = ov[l] + lat[l] + (cl ? mov[l] + mla[l] : 0.0); acc.fcn += x0; acc.fcw += fcx * x0; acc.fcretain += ro + rl; }   // FCONN
        ov[l] -= ro; lat[l] -= rl; retain(ro + rl);
        if (mt) { const double mr = (mov[l] + mla[l]) * (1.0 - fcx); mov[l] *= fcx; mla[l] *= fcx; retain_m(mr); if (fct && cl) { acc.fcretain += mr; } }
      }
      acc.export_ += ov[l] + lat[l]; acc.runoff += ov[l]; acc.drain += lat[l];
      if (lm < 0 || l < lm) { acc.orgexp += ov[l] + lat[l]; }   // DOC step 1 diagnostic
      if (cl) { acc.export_ += mov[l] + mla[l]; acc.runoff += mov[l]; acc.drain += mla[l]; if (lm < 0 || l < lm) { acc.orgexp += mov[l] + mla[l]; } }   // T3
      if (mt) { const double xm = mov[l] + mla[l]; mexp += xm; s.mehg_exp_m += xm; s.mehg_exp_y += xm; }   // phase M2: removal
      else { const double xm = rme * (ov[l] + lat[l]); s.mehg_exp_m += xm; s.mehg_exp_y += xm; }   // diagnostic only (index unchanged)
      if (mt && l < tb) { s.mehg[l + 1] += mot[l]; if (cl) { s.soil[l + 1] += mot[l]; if (!is_mineral(b.type[l]) && is_mineral(b.type[l + 1])) { acc.down += mot[l]; } } }
      if (l < tb) { s.diss[l + 1] += out[l]; if (!is_mineral(b.type[l]) && is_mineral(b.type[l + 1])) { acc.down += out[l]; } }
    }
  }
  // cryo / bioturbation of the sorbed Hg in the thawed zone of the month (monthly mean liq / ice, as T1c)
  if (p.d_cryo > 0.0 || p.d_bio > 0.0) {
    int tb = -1;
    for (int l = 0; l < nb; l++) { if (f.ice[l] > 0.5 && f.ice[l] > f.liq[l]) { break; } tb = l; }
    double fl[MAX_SOI_LAY] = {};
    for (int l = 0; l < tb; l++) {
      const double d0 = std::fmax(0.0, b.dz[l]), d1 = std::fmax(0.0, b.dz[l + 1]);
      if (!(d0 > 0.0 && d1 > 0.0)) { continue; }
      const double zi = ztop[l] + d0;
      const double Dz = p.d_cryo * std::fmax(0.0, 1.0 - zi / p.z_cryo) + p.d_bio;
      double k = Dz / 12.0 / (0.5 * (d0 + d1));
      k = std::fmin(k, 0.25 * std::fmin(d0, d1));
      fl[l] = k * (s.soil[l] / d0 - s.soil[l + 1] / d1);   // > 0: downward
    }
    for (int l = 0; l < tb; l++) {
      if (cl) {   // T3: the MeHg moves with the sorbed Hg it is carried in
        const int src = (fl[l] > 0.0) ? l : l + 1;
        const double fmh = (s.soil[src] > 0.0) ? std::fabs(fl[l]) * std::fmin(1.0, std::fmax(0.0, s.mehg[src]) / s.soil[src]) : 0.0;
        if (fl[l] > 0.0) { s.mehg[l] -= fmh; s.mehg[l + 1] += fmh; } else { s.mehg[l + 1] -= fmh; s.mehg[l] += fmh; }
      }
      s.soil[l] -= fl[l]; s.soil[l + 1] += fl[l];
      if (!is_mineral(b.type[l]) && is_mineral(b.type[l + 1])) { acc.mixdown += fl[l]; }
    }
  }
  if (s.mpend != 0.0) { s.diss[0] += s.mpend; s.mpend = 0.0; }   // no days (nd = 0): to the top layer
  for (int l = 0; l < nb; l++) { if (s.mehg[l] > s.soil[l] + s.diss[l]) { if (mt) { mclamp += s.mehg[l] - std::fmax(0.0, s.soil[l] + s.diss[l]); } s.mehg[l] = std::fmax(0.0, s.soil[l] + s.diss[l]); } }
  if (mt) {   // phase M2: transport-step MeHg balance (start - end - removal - cap clamp)
    double mb1 = 0.0; for (int l = 0; l < MAX_SOI_LAY; l++) { mb1 += s.mehg[l]; }
    const double e = mb0 - mb1 - mexp - mclamp; s.mehg_tbal_m += e; s.mehg_tbal_y += e;
  }
}

// T2: 24-h mean cosine of the solar zenith angle (night = 0) at latitude lat (deg) and solar declination of
// day-of-year doy (Cooper 1969): (h0 sin(phi) sin(delta) + cos(phi) cos(delta) sin(h0)) / pi, h0 = sunset hour angle.
inline double cosz24(double lat_deg, double doy) {
  const double pi = 3.14159265358979323846;
  const double phi = lat_deg * pi / 180.0, dl = 23.45 * pi / 180.0 * std::sin(2.0 * pi * (284.0 + doy) / 365.0);
  const double x = -std::tan(phi) * std::tan(dl);
  const double h0 = (x >= 1.0) ? 0.0 : (x <= -1.0) ? pi : std::acos(x);
  return std::fmax(0.0, (h0 * std::sin(phi) * std::sin(dl) + std::cos(phi) * std::cos(dl) * std::sin(h0)) / pi);
}
// mid-month day of year (month 0-11) and days in the month (no leap years, as the model)
inline double mid_doy(int m0) { static const int c[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334}; static const int d[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31}; const int m = std::min(11, std::max(0, m0)); return c[m] + 0.5 * d[m] + 0.5; }
inline double days_in(int m0) { static const int d[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31}; return d[std::min(11, std::max(0, m0))]; }
// ORCHIDEE-Hg fixed fraction of dry deposition taken up by leaves (stomate_Hg.f90 l.1046-1052)
inline double f_fix(const Params& p, double lai) { return (lai > 1.0e-12) ? p.fol_fmax * std::fmin(1.0, lai / p.fol_lai) : 0.0; }

// T2 phase 3 (D3, hg_t2_foliar = 2): stomatal Hg(0) uptake per g C of GPP (ug/gC). Medlyn: g_sw = 1.6 m A / c_a
// (mol m-2 s-1), integrated over the month with A = GPP / 12; Hg(0) conductance g_sw / sqrt(M_Hg / M_H2O)
// (Wesely 1989 diffusivity scaling, 3.34); m3 via the molar air density P / (R T); x GEM (ng/m3) x veg_scale x hg_gs_eff.
// CLM5-Hg (Yuan et al. 2023) uses the same stomatal resistance in its Wesely dry deposition; Ra, Rb and the
// cuticular path are lumped into hg_gs_eff.
inline double stomatal_k(const Params& p, const Flux& f) {
  const double ca = ((f.co2 > 1.0) ? f.co2 : 400.0) * 1.0e-6;
  const double cair = 101325.0 / (8.314 * (std::fmax(-40.0, std::fmin(45.0, f.ta)) + 273.15));
  return p.gs_eff * p.gem * f.veg_scale * 1.6 * p.gs_m / (12.0 * ca * 3.3365 * cair) * 1.0e-3;
}
// T2 phase 3: ground Hg(0) sink of the month (ug/m2) = v_ground x GEM x veg_scale x seconds
inline double ground_sink(const Params& p, const Flux& f) { return p.v_ground * p.gem * f.veg_scale * std::fmax(0.0, f.ndays) * 86.4; }
// T2 phase 5b (hg_t2_snowsink): the snow-covered fraction fs takes up Hg(0) at hg_v_snow
inline double ground_sink_snow(const Params& p, const Flux& f, double fs) {
  return ((1.0 - fs) * p.v_ground + fs * p.v_snow) * p.gem * f.veg_scale * std::fmax(0.0, f.ndays) * 86.4;
}
// T2 phase 3: re-emitted fraction of the Hg released by decay in a layer centred at depth zm (m) of temperature ts (C)
inline double fev_layer(const Params& p, double fsnow, double zm, double ts) {
  return (ts > 0.0) ? p.fd * (1.0 - fsnow) * std::exp(-std::fmax(0.0, zm) / p.ev_z) : 0.0;
}
// Re-emission fix R: factors of G (each 1 when its switch is off)
inline bool ev_gon(const Params& p) { return p.t2_ev_light == 1 || p.t2_ev_air == 1 || p.ev_q10 != 1.0; }
inline double ev_glight(const Params& p, double tau) {
  return (p.t2_ev_light == 1) ? (1.0 - p.ev_wl) + p.ev_wl * std::fmin(1.0, std::fmax(0.0, tau)) / p.ev_tauref : 1.0;
}
// relative soil-air diffusivity eps^(10/3) / phi^2 of a layer (liq / ice in mm, dz in m); -1 = not available
inline double ev_dms(double por, double liq, double ice, double dz) {
  if (!(por > 0.0) || !(dz > 0.0)) { return -1.0; }
  const double ph = std::fmin(1.0, por);
  const double e = std::fmax(0.0, ph - std::fmax(0.0, liq) / (1000.0 * dz) - std::fmax(0.0, ice) / (1000.0 * dz));
  return std::pow(e, 10.0 / 3.0) / (ph * ph);
}
inline double ev_gair(const Params& p, double dms) {
  if (p.t2_ev_air != 1 || dms < 0.0 || p.ev_air_b == 0.0) { return 1.0; }
  return std::pow(dms / p.ev_dref, p.ev_air_b);
}
inline double ev_gtemp(const Params& p, double t) { return (p.ev_q10 != 1.0) ? std::pow(p.ev_q10, (t - p.ev_tref) / 10.0) : 1.0; }
// Depth-dependent evasion B: tortuosity factor of a pore phase with volume fraction x in porosity phi
inline double ev_tortf(const Params& p, double x, double phi) {
  if (!(x > 0.0) || !(phi > 0.0)) { return 0.0; }
  return (p.ev_tort == 1) ? 0.66 * x * std::pow(x / phi, 3.0) : std::pow(x, 10.0 / 3.0) / (phi * phi);
}
// effective Hg(0) diffusivity of a layer (m2/s): gas path + dissolved path (liq / ice in mm, dz in m, T in C); 0 = blocked
inline double ev_deff(const Params& p, double por, double liq, double ice, double dz, double tc) {
  if (!(por > 0.0) || !(dz > 0.0)) { return 0.0; }
  const double ph = std::fmin(1.0, por);
  const double th = std::fmin(ph, std::fmax(0.0, liq) / (1000.0 * dz));
  const double e = std::fmax(0.0, ph - th - std::fmax(0.0, ice) / (1000.0 * dz));
  const double tk = std::fmax(200.0, tc + 273.15);
  return p.ev_d0 * std::pow(tk / 296.15, 1.81) * ev_tortf(p, e, ph) + p.ev_dwh * ev_tortf(p, th, ph);
}
// soil Hg(0) sink rate k (1/s) from hg_ev_lref at the reference layer (phi 0.95, theta 0.35, eps 0.6, 5 C)
inline double ev_kref(const Params& p) { return ev_deff(p, 0.95, 350.0, 0.0, 1.0, 5.0) / (p.ev_lref * p.ev_lref); }
// optical depth dz / L of a layer (a blocked layer: 1e3)
inline double ev_tau(const Params& p, double k, double por, double liq, double ice, double dz, double tc) {
  const double d = ev_deff(p, por, liq, ice, dz, tc);
  return (d > 0.0) ? std::fmax(0.0, dz) * std::sqrt(k / d) : 1.0e3;
}

// T2 phase-1 surface part of a BGC step (f.t2 = 1): foliar uptake per PFT (returned in fol, ug/m2), snowpack, ground
// deposition; returns the Hg to add to the top C soil layer (deposition + melt release). Linear in Hg.
inline double surface_t2_(const Params& p, State& s, const Flux& f, Acc& acc, double fol[NUM_PFT], bool have_soil) {
  for (int i = 0; i < NUM_PFT; i++) { fol[i] = 0.0; }
  const double fs = (p.t2_snow == 1) ? std::fmin(1.0, std::fmax(0.0, f.swe) / p.swe_full) : 0.0;
  const double wet = std::fmax(0.0, f.dep_wet), d2 = std::fmax(0.0, f.dep_dry2), d0 = std::fmax(0.0, f.dep_dry0);
  // foliar uptake
  double fc = 0.0;   // canopy fraction that fixes dry deposition
  // T2 phase 4 (hg_wash): wash-off share of the intercepted dry Hg(II) (to the ground with the throughfall)
  const double fw = (p.wash > 0.0 && f.rain > 0.0) ? p.wash * f.rain / (f.rain + p.wash_pref) : 0.0;
  double washed = 0.0;
  if (p.t2_foliar == 1) {
    double w[NUM_PFT] = {}; double tw = 0.0;
    for (int i = 0; i < NUM_PFT; i++) {
      if (f.vegcov[i] > 0.0) { w[i] = p.fol_scale * f_fix(p, f.lai[i]) * f.vegcov[i] * (1.0 - fs); tw += w[i]; }
    }
    const double sc = (tw > 1.0) ? 1.0 / tw : 1.0;
    for (int i = 0; i < NUM_PFT; i++) {
      const double wo = w[i] * sc * d2 * fw; washed += wo;
      fol[i] = w[i] * sc * (d0 + d2) - wo; fc += w[i] * sc; acc.foliar += fol[i];   // booked as uptake in the leaf loop
    }
  } else if (p.t2_foliar == 2) {   // T2 phase 3 (D3): stomatal Hg(0) uptake from GPP + LAI interception of dry Hg(II)
    double w[NUM_PFT] = {}; double tw = 0.0;
    for (int i = 0; i < NUM_PFT; i++) {
      if (f.vegcov[i] > 0.0) { w[i] = p.fol_scale * f_fix(p, f.lai[i]) * f.vegcov[i] * (1.0 - fs); tw += w[i]; }
    }
    const double sc = (tw > 1.0) ? 1.0 / tw : 1.0;
    const double k = stomatal_k(p, f);   // ug Hg per g C of GPP
    for (int i = 0; i < NUM_PFT; i++) {
      const double st = k * std::fmax(0.0, f.gpp[i]);
      const double wo = w[i] * sc * d2 * fw; washed += wo;
      fol[i] = w[i] * sc * d2 - wo + st; fc += w[i] * sc; acc.foliar += fol[i]; acc.stomatal += st;
    }
  }
  // Hg(II) to the ground / snow (dry Hg(II) intercepted by the canopy removed); soil Hg(0) sink to the soil
  const double g = wet + d2 * (1.0 - fc) + washed;
  acc.wash += have_soil ? washed : washed * fs;   // booked in dep with the rest of g
  const double gsnow = g * fs, gground = g - gsnow;
  const double fpr = (p.t2_photored == 1) ? std::fmin(1.0, std::fmax(0.0, p.pr_a * std::exp(-p.pr_b * std::fmax(0.0, f.sw)))) : 0.0;
  const double pr = gground * fpr;
  double to_soil = 0.0;
  const double s0 = (p.t2_evasion == 1) ? ((p.t2_snowsink == 1) ? ground_sink_snow(p, f, fs) : ground_sink(p, f))
                                        : std::fmax(0.0, f.dep_soil0);   // phase 3: process ground Hg(0) sink (5b: under snow)
  if (have_soil) {
    acc.dep += g + s0; if (p.t2_evasion == 1) { acc.sink0 += s0; }
    acc.photored += pr; acc.evasion += pr;
    to_soil = gground - pr + s0;
  } else {   // no soil column: only the snow part is kept (as T1, deposition needs a soil layer)
    acc.dep += gsnow;
  }
  // snowpack
  s.snow += gsnow; acc.snowdep += gsnow;
  if (s.snow > 0.0) {
    const double swe = std::fmax(0.0, f.swe);
    const double zs = swe / p.snow_rho;   // m (swe mm = kg/m2)
    const double fph = (zs > 0.0) ? std::fmin(1.0, p.snow_photic / zs) : 1.0;
    const double red = s.snow * fph * (1.0 - std::exp(-p.snow_kred * 24.0 * std::fmax(0.0, f.cosz) * std::fmax(0.0, f.ndays)));
    s.snow -= red; acc.snowred += red; acc.evasion += red;
    const double mlt = std::fmax(0.0, f.melt), sub = std::fmax(0.0, f.sublim);
    const double sub_out = (p.snow_sublim_loss == 1) ? sub : 0.0;   // D7: 0 = sublimation concentrates Hg in the pack
    double rel = (swe < 0.5) ? 1.0 : (mlt + sub_out) / (mlt + sub_out + swe);
    if (!have_soil) { rel = 0.0; }
    if (rel > 0.0) {
      const double out = s.snow * rel;
      const double fsub = (mlt + sub_out > 0.0) ? sub_out / (mlt + sub_out) : 0.0;
      const double xs = out * fsub, xm = out - xs;
      s.snow -= out; acc.evasion += xs; acc.snowred += xs; acc.snowmelt += xm;
      if (p.t2_meltroute == 1 && p.t2_diss == 1) { s.mpend += xm; } else { to_soil += xm; }   // phase 3: delivered daily with the melt
    }
    if (s.snow < 0.0) { s.snow = 0.0; }
  }
  return to_soil;
}

// One sub-step. a, b: C before / after; f: the sub-step's external C fluxes. Updates s (and s.m, s.cum).
// Phase M2 item h: thaw-release evasion fraction of a layer with mid depth zmid (m) below the reference depth zpf.
inline double thaw_fev(const Params& p, double zmid, double zpf) {
  if (p.t2_thaw_evz > 0.0) { return p.f_thaw_evade * std::exp(-std::fmax(0.0, zmid - zpf) / p.t2_thaw_evz); }
  return p.f_thaw_evade;
}
inline void step(const Params& p, State& s, const Snap& a, const Snap& b, const Flux& f) {
  if (!s.init) { return; }
  Acc acc;
  // T3 (hg_t3_closure): the MeHg is withheld from the layer Hg for the C-driven part of the step (decay release, evasion,
  // thaw release, internal C transfers act on Hg(II) = THg - MeHg) and put back before the transport sub-step; with a
  // geometry change it is re-mapped with the C, MeHg of lost C goes to the pot as Hg(II)
  const bool cl3 = (p.t3 == 1 && p.t3_closure == 1 && p.mehg == 1);
  if (cl3) {
    for (int l = 0; l < MAX_SOI_LAY; l++) { const double w = std::fmin(std::fmax(0.0, s.mehg[l]), std::fmax(0.0, s.soil[l])); s.mehg[l] = w; s.soil[l] -= w; }
  }
  const bool td = (p.t2 == 1 && p.t2_diss == 1);   // T2 phase 2: explicit dissolved pool (export explicit, no f_export)
  const double f_exp = td ? 0.0 : p.f_export;
  const double rv[NUM_PFT_PART] = {p.r_leaf, p.r_stem, p.r_root};
  const int na = std::min(a.nsl, MAX_SOI_LAY), nb = std::min(b.nsl, MAX_SOI_LAY);
  // T2 phase 3 (hg_t2_evasion, BGC step): re-emitted fraction of decay-released Hg by layer, woody debris, the pot
  const bool ev3 = (f.t2 == 1 && p.t2 == 1 && p.t2_evasion == 1);
  double fev[MAX_SOI_LAY]; double fev_wd = p.f_evade;
  double fev0[MAX_SOI_LAY]; double fev0_wd = p.f_evade;   // R: the same with G = 1 (diagnostic HG_SOILEV0)
  for (int l = 0; l < MAX_SOI_LAY; l++) { fev[l] = p.f_evade; fev0[l] = p.f_evade; }
  double pesc[MAX_SOI_LAY]; for (int l = 0; l < MAX_SOI_LAY; l++) { pesc[l] = 1.0; }   // B: escape probability by layer
  if (ev3) {
    const double fsn = (p.t2_snow == 1) ? std::fmin(1.0, std::fmax(0.0, f.swe) / p.swe_full) : 0.0;
    const bool gon = ev_gon(p); const double gl = gon ? ev_glight(p, f.gtrans) : 1.0;
    const bool dif = (p.t2_ev_diff == 1); const double kk = dif ? ev_kref(p) : 0.0; double tcum = 0.0;
    double z = 0.0;
    for (int l = 0; l < na; l++) {
      const double d = std::fmax(0.0, a.dz[l]); fev[l] = fev_layer(p, fsn, z + 0.5 * d, f.ts[l]); fev0[l] = fev[l];
      if (dif) {
        const double t = ev_tau(p, kk, f.por[l], f.liq[l], f.ice[l], d, f.ts[l]); pesc[l] = std::exp(-(tcum + 0.5 * t)); tcum += t; s.pesc_l[l] = pesc[l];
        fev[l] = (f.ts[l] > 0.0) ? p.fd * (1.0 - fsn) * pesc[l] : 0.0;
        if (f.ts[l] > 0.0) { acc.pw += std::fmax(0.0, f.decomp[l]) * pesc[l]; acc.pn += std::fmax(0.0, f.decomp[l]); }
      }
      if ((gon || dif) && fev[l] > 0.0) { fev[l] = std::fmin(1.0 - f_exp, fev[l] * gl * ev_gair(p, ev_dms(f.por[l], f.liq[l], f.ice[l], d)) * ev_gtemp(p, f.ts[l])); }
      z += d;
    }
    if (dif) { for (int l = na; l < MAX_SOI_LAY; l++) { s.pesc_l[l] = 0.0; } }
    fev_wd = fev_layer(p, fsn, 0.0, f.ta); fev0_wd = fev_wd;
    if (gon && fev_wd > 0.0) { fev_wd = std::fmin(1.0 - f_exp, fev_wd * gl * ev_gtemp(p, f.ta)); }
    if (p.t2_ev_light == 1) { acc.gtrans += f.gtrans; }
  }
  // T2 phase 6b (hg_t2_thawrel): layers (start geometry) below the permafrost reference depth that are thawed this month
  // (layer T > 0 C; frozen-soil decomposition below zpf re-sorbs as before) release at the thaw fractions
  const bool thr = (p.t2_thawrel == 1 && td && f.t2 == 1 && s.zpf >= 0.0);
  bool thl[MAX_SOI_LAY] = {}; double fxl[MAX_SOI_LAY]; bool thany = false;
  for (int l = 0; l < MAX_SOI_LAY; l++) { fxl[l] = f_exp; }
  if (thr) {
    double z = 0.0;
    for (int l = 0; l < na; l++) {
      if (z >= s.zpf && f.ts[l] > 0.0 && f.decomp[l] > 0.0) { thl[l] = true; thany = true; fev[l] = thaw_fev(p, z + 0.5 * std::fmax(0.0, a.dz[l]), s.zpf); fev0[l] = fev[l]; fxl[l] = p.f_thaw_export;
        if (p.t2_ev_diff_thaw == 1) { fev[l] = p.f_thaw_evade * pesc[l]; } }   // B: thaw release escapes from depth
      z += std::fmax(0.0, a.dz[l]);
    }
  }
  const bool same = same_geometry(a, b);
  if (td && !same) {   // geometry change: the dissolved Hg re-sorbs (follows the C re-map)
    for (int l = 0; l < MAX_SOI_LAY; l++) { if (s.diss[l] != 0.0) { s.soil[std::min(l, std::max(0, na - 1))] += s.diss[l]; s.diss[l] = 0.0; } }
  }
  // top soil layer that holds C (the moss layer usually has no SOM C): target of deposition and of
  // unassigned Hg, so that Hg never piles up in a layer without C turnover
  int topc = 0;
  for (int l = 0; l < nb; l++) { if (b.soil[l] > 1.0e-6) { topc = l; break; } }
  // T2 phase 1 (hg_t2): surface interface (foliar uptake, snowpack, deposition components)
  const bool t2 = (f.t2 == 1 && p.t2 == 1);
  double fol[NUM_PFT] = {}; double t2_soil = 0.0;
  if (t2) { t2_soil = surface_t2_(p, s, f, acc, fol, nb > 0); }

  // ---- non-soil pools (flattened): veg parts, standing dead, woody debris
  double* hp[NPOOL]; double dint[NPOOL]; double r[NPOOL];
  int k = 0;
  for (int i = 0; i < NUM_PFT; i++) {
    for (int j = 0; j < NUM_PFT_PART; j++, k++) {
      hp[k] = &s.veg[i][j];
      const double in = f.npp[i][j];
      const double hin = (t2 && p.t2_foliar >= 1 && j == 0) ? fol[i] : std::fmax(0.0, in) * rv[j] * f.veg_scale;
      *hp[k] += hin; acc.uptake += hin;
      r[k] = ratio_(*hp[k], a.veg[i][j] + std::fmax(0.0, in));
      dint[k] = b.veg[i][j] - a.veg[i][j] - in;
    }
  }
  for (int i = 0; i < NUM_PFT; i++, k++) { hp[k] = &s.dead[i]; r[k] = ratio_(s.dead[i], a.dead[i]); dint[k] = b.dead[i] - a.dead[i]; }
  {
    hp[k] = &s.wd; r[k] = ratio_(s.wd, a.wd);
    const double rel = std::fmin(s.wd, std::fmax(0.0, f.decomp_wd) * r[k]);
    acc.evasion += rel * fev_wd; acc.export_ += rel * f_exp; s.wd -= rel * (fev_wd + f_exp);
    if (ev3) { acc.soilev += rel * fev_wd; acc.soilev0 += rel * fev0_wd; }
    dint[k] = b.wd - a.wd + f.decomp_wd;
    k++;
  }

  // ---- soil
  double sd[MAX_SOI_LAY] = {};      // same geometry: dC_int by layer
  double rs[MAX_SOI_LAY] = {};      // Hg:C at the start of the step
  double pot_decomp = f.pot_decomp, lateral = f.lateral;
  double fev_pot = p.f_evade;       // T2 phase 3: re-emitted fraction of the pot's decomposition
  double fev0_pot = p.f_evade;      // R: the same with G = 1 (diagnostic)
  double fxp_pot = f_exp, thev_pot = 0.0, thex_pot = 0.0;   // T2 phase 6b: exported fraction of the pot, thaw shares
  double soilnet = 0.0;             // different geometry: net soil C change (after the external fluxes)
  double h0soil[MAX_SOI_LAY];
  for (int l = 0; l < MAX_SOI_LAY; l++) { h0soil[l] = s.soil[l]; rs[l] = (l < na) ? ratio_(s.soil[l], a.soil[l]) : 0.0; }
  double leach_in[MAX_SOI_LAY] = {};   // hg_f_leach: decay-released Hg moved one layer down (added after the MeHg map)
  if (same) {
    for (int l = 0; l < na; l++) {
      double rel = std::fmin(s.soil[l], std::fmax(0.0, f.decomp[l]) * rs[l]);
      const double frl = fev[l] + fxl[l];
      acc.evasion += rel * fev[l]; acc.export_ += rel * fxl[l]; s.soil[l] -= rel * frl;
      if (ev3) { acc.soilev += rel * fev[l]; acc.soilev0 += rel * fev0[l]; }
      if (thl[l]) { acc.thawev += rel * fev[l]; acc.thawex += rel * fxl[l]; }
      if (td) { const double dv = std::fmin(s.soil[l], rel * (1.0 - frl)); s.soil[l] -= dv; s.diss[l] += dv; }   // T2: released Hg -> dissolved
      if (p.f_leach > 0.0) {
        const double lx = std::fmin(s.soil[l], rel * p.f_leach); s.soil[l] -= lx;
        if (l + 1 < na) { leach_in[l + 1] += lx; } else { acc.export_ += lx; }
      }
      const double ex = std::fmin(s.soil[l], std::fmax(0.0, f.doc[l]) * rs[l]);
      acc.export_ += ex; s.soil[l] -= ex;
      sd[l] = b.soil[l] - a.soil[l] + f.decomp[l] + f.doc[l];
    }
  } else {
    double c0 = 0.0, c1 = 0.0, dec = 0.0, doc = 0.0;
    for (int l = 0; l < na; l++) { c0 += a.soil[l]; dec += f.decomp[l]; doc += f.doc[l]; }
    for (int l = 0; l < nb; l++) { c1 += b.soil[l]; }
    if (ev3 && dec + std::fmax(0.0, f.pot_decomp) > 0.0) {   // phase 3: decomposition-weighted re-emission of the pot
      double w = std::fmax(0.0, f.pot_decomp) * p.f_evade, w0 = w;
      for (int l = 0; l < na; l++) { w += std::fmax(0.0, f.decomp[l]) * fev[l]; w0 += std::fmax(0.0, f.decomp[l]) * fev0[l]; }
      fev_pot = w / (dec + std::fmax(0.0, f.pot_decomp)); fev0_pot = w0 / (dec + std::fmax(0.0, f.pot_decomp));
    }
    if (thany && dec + std::fmax(0.0, f.pot_decomp) > 0.0) {   // phase 6b: thaw layers' shares of the pot
      const double dt = dec + std::fmax(0.0, f.pot_decomp);
      double wx = std::fmax(0.0, f.pot_decomp) * f_exp, we = 0.0, wt = 0.0;
      for (int l = 0; l < na; l++) {
        wx += std::fmax(0.0, f.decomp[l]) * fxl[l];
        if (thl[l]) { we += std::fmax(0.0, f.decomp[l]) * fev[l]; wt += std::fmax(0.0, f.decomp[l]) * fxl[l]; }
      }
      fxp_pot = wx / dt; thev_pot = we / dt; thex_pot = wt / dt;
    }
    pot_decomp += dec; lateral += doc;          // per-layer fluxes with a geometry change: from the pot
    soilnet = c1 - c0 + dec + doc;
  }
  if (f.dep_soil > 0.0 && nb > 0) { acc.dep += f.dep_soil; }   // added to the top C layer after the remap
  const double dep_add = t2 ? t2_soil : acc.dep;                 // T2: deposition to the ground + snow melt release

  // ---- donors / receivers
  double D = 0.0, R = 0.0;
  for (int i = 0; i < NPOOL; i++) { if (dint[i] < 0) D -= dint[i]; else R += dint[i]; }
  if (same) { for (int l = 0; l < na; l++) { if (sd[l] < 0) D -= sd[l]; else R += sd[l]; } }
  else { if (soilnet < 0) D -= soilnet; else R += soilnet; }
  const double S = std::fmax(0.0, f.burn) + std::fmax(0.0, lateral) + std::fmax(0.0, pot_decomp);
  const double g = (D > 0.0) ? std::fmin(1.0, (R + S) / D) : 0.0;
  const double cflow = D * g;
  acc.unexpl_closs = D - cflow;

  double P = 0.0; double give[NPOOL] = {}; double give_soil[MAX_SOI_LAY] = {}; double give_col = 0.0;
  // T2 phase 4 switches of this step (fire step: f.burn > 0; RTS step: f.lateral / f.pot_decomp > 0)
  const bool ash4 = (p.t2 == 1 && p.fire_ash > 0.0 && f.burn > 0.0 && nb > 0);
  const bool rts4 = (p.t2 == 1 && p.t2_rts == 1 && (f.lateral > 0.0 || f.pot_decomp > 0.0));
  for (int i = 0; i < NPOOL; i++) {
    if (dint[i] < 0) { give[i] = std::fmin(*hp[i], -dint[i] * r[i] * g); *hp[i] -= give[i]; P += give[i]; }
  }
  // MeHg follows Hg losses of a layer proportionally (same geometry); with a geometry change it is mapped.
  double mehg_new[MAX_SOI_LAY] = {};
  if (same) {
    for (int l = 0; l < na; l++) {
      if (sd[l] < 0) { give_soil[l] = std::fmin(s.soil[l], -sd[l] * rs[l] * g); s.soil[l] -= give_soil[l]; P += give_soil[l]; }
      mehg_new[l] = (h0soil[l] > 0.0) ? s.mehg[l] * (s.soil[l] / h0soil[l]) : 0.0;
    }
    if (cl3) { for (int l = 0; l < MAX_SOI_LAY; l++) { mehg_new[l] = s.mehg[l]; } }   // T3: MeHg not lost with the Hg(II)
  } else {
    // old column (top -> bottom), take the net loss from the top
    double cc[MAX_SOI_LAY], hh[MAX_SOI_LAY], mm[MAX_SOI_LAY];
    for (int l = 0; l < na; l++) { cc[l] = std::fmax(0.0, a.soil[l]); hh[l] = s.soil[l]; mm[l] = s.mehg[l]; }
    if (soilnet < 0) {
      double t = -soilnet * g;
      for (int l = 0; l < na && t > 0.0; l++) {
        const double x = std::fmin(cc[l], t);
        const double fx = (cc[l] > 0.0) ? x / cc[l] : 0.0;
        const double h = hh[l] * fx, m = mm[l] * fx;
        cc[l] -= x; hh[l] -= h; mm[l] -= m; t -= x; give_col += h; P += h;
        if (cl3) { give_col += m; P += m; }   // T3: MeHg of the lost C -> pot (as Hg(II))
      }
      if (t > 0.0) { acc.unexpl_closs += t; }
    }
    // bottom-up map onto the new layers
    double newh[MAX_SOI_LAY] = {}, newm[MAX_SOI_LAY] = {}, excess[MAX_SOI_LAY] = {};
    int i = na - 1;
    for (int j = nb - 1; j >= 0; j--) {
      double need = std::fmax(0.0, b.soil[j]);
      while (need > 0.0 && i >= 0) {
        if (cc[i] <= 0.0) { newh[j] += hh[i]; newm[j] += mm[i]; hh[i] = 0; mm[i] = 0; cc[i] = 0; i--; continue; }
        const double x = std::fmin(cc[i], need);
        const double fx = x / cc[i];
        const double h = (fx >= 1.0) ? hh[i] : hh[i] * fx, m = (fx >= 1.0) ? mm[i] : mm[i] * fx;
        newh[j] += h; newm[j] += m; hh[i] -= h; mm[i] -= m; cc[i] -= x; need -= x;
        if (fx >= 1.0) { cc[i] = 0; i--; }
      }
      excess[j] = need;
    }
    // leftover old material (C loss with no sink): Hg stays, in the top new layer
    double lh = 0.0, lm = 0.0;
    for (int l = 0; l <= i && l < na; l++) { lh += hh[l]; lm += mm[l]; }
    if (nb > 0) { newh[topc] += lh; newm[topc] += lm; } else { P += lh; give_col += lh; if (cl3) { P += lm; give_col += lm; } }
    for (int l = 0; l < MAX_SOI_LAY; l++) { s.soil[l] = (l < nb) ? newh[l] : 0.0; mehg_new[l] = (l < nb) ? newm[l] : 0.0; }
    // receivers: the top excess
    R = 0.0;
    for (int ii = 0; ii < NPOOL; ii++) { if (dint[ii] > 0) R += dint[ii]; }
    for (int j = 0; j < nb; j++) { sd[j] = excess[j]; R += excess[j]; }
  }
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.mehg[l] = mehg_new[l]; }
  if (same) { for (int l = 0; l < na; l++) { s.soil[l] += leach_in[l]; } }

  // ---- sinks from the pot
  if (P > 0.0 && cflow > 0.0) {
    const double sc = (S > cflow) ? cflow / S : 1.0;
    const double hb = P * std::fmax(0.0, f.burn) * sc / cflow;
    const double hl = P * std::fmax(0.0, lateral) * sc / cflow;
    const double hd = P * std::fmax(0.0, pot_decomp) * sc / cflow;
    double ash = 0.0;   // phase 4: burned soil Hg kept in the ash (soil donors' share of the pot)
    if (ash4) {
      double gs = give_col, ga = give_col;
      for (int l = 0; l < MAX_SOI_LAY; l++) { gs += give_soil[l]; ga += give_soil[l]; }
      for (int i = 0; i < NPOOL; i++) { ga += give[i]; }
      if (ga > 0.0) { ash = hb * p.fire_ash * gs / ga; }
    }
    acc.fire += hb - ash; acc.ash += ash; acc.evasion += hd * fev_pot;
    if (ev3) { acc.soilev += hd * fev_pot; acc.soilev0 += hd * fev0_pot; }
    if (thany) { acc.thawev += hd * thev_pot; if (!rts4) { acc.thawex += hd * thex_pot; } }
    if (rts4) {   // phase 4: the slumped material leaves as particulate export, with the Hg of its respired C not re-emitted
      const double xp = hl + hd * (1.0 - fev_pot);
      acc.export_ += xp; acc.partic += xp;
      P -= hb + hl + hd;
    } else {
      acc.export_ += hl + hd * fxp_pot;
      P -= hb + hl + hd * (fev_pot + fxp_pot);
    }
    if (P < 0.0) { P = 0.0; }
    if (ash > 0.0) { s.soil[topc] += ash; }
  }
  // ---- receivers
  if (P > 0.0) {
    if (R > 0.0) {
      double left = P;
      int last = -1;
      for (int i = 0; i < NPOOL; i++) { if (dint[i] > 0) last = i; }
      int lastl = -1;
      const int ns = same ? na : nb;
      for (int l = 0; l < ns; l++) { if (sd[l] > 0) lastl = l; }
      for (int i = 0; i < NPOOL; i++) {
        if (dint[i] > 0) { const double h = P * dint[i] / R; *hp[i] += h; left -= h; }
      }
      for (int l = 0; l < ns; l++) {
        if (sd[l] > 0) { const double h = P * sd[l] / R; s.soil[l] += h; left -= h; }
      }
      // roundoff remainder to the last receiver (exact conservation)
      if (lastl >= 0) { s.soil[lastl] += left; } else if (last >= 0) { *hp[last] += left; }
    } else {
      // nothing received C: the remaining pot goes back to the donors
      double tg = 0.0; for (int i = 0; i < NPOOL; i++) tg += give[i];
      for (int l = 0; l < MAX_SOI_LAY; l++) tg += give_soil[l];
      tg += give_col;
      double left = P;
      if (tg > 0.0) {
        for (int i = 0; i < NPOOL; i++) { if (give[i] > 0) { const double h = P * give[i] / tg; *hp[i] += h; left -= h; } }
        for (int l = 0; l < MAX_SOI_LAY; l++) { if (give_soil[l] > 0) { const double h = P * give_soil[l] / tg; s.soil[l] += h; left -= h; } }
      }
      if (nb > 0) { s.soil[topc] += left; } else { s.wd += left; }
    }
  }
  if (dep_add > 0.0) { s.soil[topc] += dep_add; }
  acc.unexpl_cgain = std::fmax(0.0, R - (cflow - std::fmin(S, cflow)));
  if (cl3) { for (int l = 0; l < MAX_SOI_LAY; l++) { s.soil[l] += s.mehg[l]; } }   // T3: MeHg back into the layer Hg
  if (f.tr == 1 && p.transport == 1) { if (td) { diss_transport_(p, s, b, f, acc); } else { transport_(p, s, b, f, acc); } }
  s.nsl = nb;
  s.m.add(acc); s.y.add(acc); s.cum.add(acc);
}

// ---- Hg spin-up (hg_spinup = 1)
struct Rec { Snap a, b; Flux f; };   // one recorded tracer step
const int NVEC = NPOOL + 2 * MAX_SOI_LAY + 2;   // + T2 snowpack Hg, + T2 dissolved Hg by layer, + T2 pending melt Hg (0 when off)
inline void to_vec_(const State& s, double* x) {
  int k = 0;
  for (int i = 0; i < NUM_PFT; i++) for (int j = 0; j < NUM_PFT_PART; j++) x[k++] = s.veg[i][j];
  for (int i = 0; i < NUM_PFT; i++) x[k++] = s.dead[i];
  x[k++] = s.wd;
  for (int l = 0; l < MAX_SOI_LAY; l++) x[k++] = s.soil[l];
  x[k++] = s.snow;
  for (int l = 0; l < MAX_SOI_LAY; l++) x[k++] = s.diss[l];
  x[k++] = s.mpend;
}
inline void from_vec_(State& s, const double* x) {
  int k = 0;
  for (int i = 0; i < NUM_PFT; i++) for (int j = 0; j < NUM_PFT_PART; j++) s.veg[i][j] = x[k++];
  for (int i = 0; i < NUM_PFT; i++) s.dead[i] = x[k++];
  s.wd = x[k++];
  for (int l = 0; l < MAX_SOI_LAY; l++) s.soil[l] = x[k++];
  s.snow = x[k++];
  for (int l = 0; l < MAX_SOI_LAY; l++) s.diss[l] = x[k++];
  s.mpend = x[k++];
}
// Affine map x -> M x + b (row-major M, NVEC x NVEC).
struct Aff { std::vector<double> M, b; };
inline Aff compose_(const Aff& B, const Aff& A) {   // B o A
  Aff C; C.M.assign(NVEC * NVEC, 0.0); C.b.assign(NVEC, 0.0);
  for (int i = 0; i < NVEC; i++) {
    for (int k = 0; k < NVEC; k++) {
      const double bik = B.M[i * NVEC + k];
      if (bik == 0.0) continue;
      for (int j = 0; j < NVEC; j++) C.M[i * NVEC + j] += bik * A.M[k * NVEC + j];
      C.b[i] += bik * A.b[k];
    }
    C.b[i] += B.b[i];
  }
  return C;
}
// Apply hg_spinup_years of the recorded cycle to s (s = the state at the end of the cycle, geometry
// rec.back().b). T1d: geometry closure. The C model is not exactly periodic over the recorded years (layer
// C drifts, layers are re-divided, the layer count may differ at the two ends). Repeating the raw record
// would book the C drift of one cycle again in every repetition (layers that gained C over the cycle keep
// receiving Hg, the donors keep losing it), which biased the equilibrium (T1c: TVC +13 vs -12.5 mg m-2 for
// 10- vs 1-yr cycles). The closure is one C-neutral step from the end snapshot back to the start snapshot
// (the same step function: internal C transfers at the layers' Hg:C, bottom-up re-map if the geometry
// differs), so that the repeated map  start -> cycle -> end -> closure -> start  is periodic in C and
// geometry and its fixed point is the Hg equilibrium for the recorded C state. The jump is
//   s -> closure -> (cycle + closure)^(n-1) -> cycle,   n = round(spinup_years / cycle),
// i.e. it ends in the current geometry. If the record is periodic (end snapshot == start snapshot) the
// closure step changes nothing and the jump is n plain repetitions. Exactly conservative except for the
// closure's dilution / concentration of unexplained C (no Hg created or lost: Hg is only moved). Returns false
// (s unchanged) if s is not at the end geometry of the record or the result is not finite.
inline bool snap_equal_(const Snap& a, const Snap& b) {
  if (a.nsl != b.nsl) { return false; }
  for (int l = 0; l < MAX_SOI_LAY; l++) { if (a.soil[l] != b.soil[l] || a.dz[l] != b.dz[l] || a.type[l] != b.type[l]) { return false; } }
  for (int i = 0; i < NUM_PFT; i++) { for (int j = 0; j < NUM_PFT_PART; j++) { if (a.veg[i][j] != b.veg[i][j]) { return false; } } if (a.dead[i] != b.dead[i]) { return false; } }
  return a.wd == b.wd;
}
// Closure mode 0: soil Hg / MeHg of the layers of geometry `from` are moved to the layers of `to` within each soil
// horizon: organic layers (moss, fibric, humic) by overlap in relative depth z / Z_org of the organic horizon,
// mineral layers by overlap in depth below the organic-mineral interface (below the new column -> its bottom
// layer). A horizon missing in `to` sends its Hg to the nearest layer of the other horizon; zero-thickness layers
// keep their index. Linear, exactly conservative, the identity for the same geometry. T1d: plain depth overlap
// moved mineral Hg up into a thinning organic horizon in every repetition (HPC lost its mineral Hg).
inline void depth_map_(State& t, const Snap& from, const Snap& to) {
  const int nf = std::min(from.nsl, MAX_SOI_LAY), nt = std::min(to.nsl, MAX_SOI_LAY);
  if (nt <= 0) { return; }
  if (same_geometry(from, to)) {   // exact identity (same layer count and thicknesses)
    bool st = true; for (int l = 0; l < nt; l++) { if (from.type[l] != to.type[l]) { st = false; } }
    if (st) { t.nsl = to.nsl; return; }
  }
  for (int l = 0; l < MAX_SOI_LAY; l++) { if (t.diss[l] != 0.0) { t.soil[l] += t.diss[l]; t.diss[l] = 0.0; } }   // T2: re-sorb before the map
  auto coords = [](const Snap& g, int n, double* c0, double* c1, bool* org, int& no, int& nm) {
    double zo = 0.0; no = 0; nm = 0;
    for (int l = 0; l < n; l++) { org[l] = !is_mineral(g.type[l]); if (org[l]) { zo += std::fmax(0.0, g.dz[l]); no++; } else { nm++; } }
    double z = 0.0, zm = 0.0;
    for (int l = 0; l < n; l++) {
      const double d = std::fmax(0.0, g.dz[l]);
      if (org[l]) { c0[l] = (zo > 0.0) ? z / zo : 0.0; z += d; c1[l] = (zo > 0.0) ? z / zo : 0.0; }
      else { c0[l] = zm; zm += d; c1[l] = zm; }
    }
  };
  double f0[MAX_SOI_LAY], f1[MAX_SOI_LAY], t0[MAX_SOI_LAY], t1[MAX_SOI_LAY]; bool fo[MAX_SOI_LAY], to_[MAX_SOI_LAY];
  int nfo, nfm, nto, ntm;
  coords(from, nf, f0, f1, fo, nfo, nfm); coords(to, nt, t0, t1, to_, nto, ntm);
  int topo = -1, boto = -1, topm = -1, botm = -1;
  for (int l = 0; l < nt; l++) { if (to_[l]) { if (topo < 0) topo = l; boto = l; } else { if (topm < 0) topm = l; botm = l; } }
  double h[MAX_SOI_LAY] = {}, m[MAX_SOI_LAY] = {};
  for (int k = 0; k < MAX_SOI_LAY; k++) {
    const double hk = t.soil[k], mk = t.mehg[k];
    if (hk == 0.0 && mk == 0.0) { continue; }
    if (k >= nf) { h[nt - 1] += hk; m[nt - 1] += mk; continue; }
    const bool og = fo[k];
    const int bot = og ? (boto >= 0 ? boto : topm) : (botm >= 0 ? botm : boto);
    if ((og && topo < 0) || (!og && topm < 0)) { h[bot] += hk; m[bot] += mk; continue; }   // horizon missing in `to`
    const double dk = f1[k] - f0[k];
    if (!(dk > 0.0)) { const int l = std::min(k, nt - 1); h[l] += hk; m[l] += mk; continue; }
    double left = 1.0;
    for (int l = 0; l < nt && left > 0.0; l++) {
      if (to_[l] != og) { continue; }
      const double ov = std::fmin(f1[k], t1[l]) - std::fmax(f0[k], t0[l]);
      if (ov <= 0.0) { continue; }
      const double fr = std::fmin(left, ov / dk); h[l] += hk * fr; m[l] += mk * fr; left -= fr;
    }
    if (left > 0.0) { h[bot] += hk * left; m[bot] += mk * left; }
  }
  for (int l = 0; l < MAX_SOI_LAY; l++) { t.soil[l] = h[l]; t.mehg[l] = m[l]; }
  t.nsl = to.nsl;
}
inline bool spinup_jump(const Params& p, State& s, const std::vector<Rec>& rec, int /*nsl_start*/) {
  if (rec.empty() || s.nsl != rec.back().b.nsl) { return false; }
  const Snap& a0 = rec.front().a; const Snap& b1 = rec.back().b;
  if (p.spinup_closure == 2 && a0.nsl != b1.nsl) { return false; }
  const bool periodic = snap_equal_(a0, b1);
  const Flux none;
  auto closure = [&](State& t) {
    if (periodic || p.spinup_closure == 2) { t.nsl = a0.nsl; return; }
    if (p.spinup_closure == 1) { step(p, t, b1, a0, none); } else { depth_map_(t, b1, a0); }
  };
  auto pools = [&](const State& src, State& dst) { std::vector<double> x(NVEC); to_vec_(src, &x[0]); from_vec_(dst, &x[0]); dst.nsl = src.nsl; };
  auto run = [&](const double* x0, double* x1) {   // start geometry -> cycle -> closure -> start geometry
    State t; t.init = true; t.nsl = a0.nsl; t.zmax = s.zmax; t.zpf = s.zpf; from_vec_(t, x0);   // phase 6b: thaw state of s
    for (const Rec& r : rec) { step(p, t, r.a, r.b, r.f); }
    closure(t);
    to_vec_(t, x1);
  };
  long n = std::lround(p.spinup_years / std::max(1, p.spinup_cycle));
  if (n < 1) n = 1;
  // s (end geometry) -> start geometry
  State t0s; t0s.init = true; t0s.zmax = s.zmax; t0s.zpf = s.zpf; pools(s, t0s); closure(t0s); t0s.nsl = a0.nsl;
  std::vector<double> x(NVEC), xn(NVEC, 0.0);
  to_vec_(t0s, &x[0]);
  if (n > 1) {
    Aff A; A.M.assign(NVEC * NVEC, 0.0); A.b.assign(NVEC, 0.0);
    std::vector<double> z(NVEC, 0.0), y(NVEC);
    run(&z[0], &A.b[0]);
    for (int j = 0; j < NVEC; j++) {
      std::vector<double> e(NVEC, 0.0); e[j] = 1.0;
      run(&e[0], &y[0]);
      for (int i = 0; i < NVEC; i++) A.M[i * NVEC + j] = y[i] - A.b[i];
    }
    long m = n - 1;
    Aff R; R.M.assign(NVEC * NVEC, 0.0); R.b.assign(NVEC, 0.0);
    for (int i = 0; i < NVEC; i++) R.M[i * NVEC + i] = 1.0;
    Aff B = A;
    while (m > 0) { if (m & 1) R = compose_(B, R); m >>= 1; if (m > 0) B = compose_(B, B); }
    for (int i = 0; i < NVEC; i++) {
      double v = R.b[i];
      for (int j = 0; j < NVEC; j++) v += R.M[i * NVEC + j] * x[j];
      if (!std::isfinite(v)) { return false; }
      xn[i] = std::fmax(0.0, v);
    }
  } else { xn = x; }
  // last cycle (no closure): back to the end geometry
  State t; t.init = true; t.nsl = a0.nsl; t.zmax = s.zmax; t.zpf = s.zpf; from_vec_(t, &xn[0]);
  for (const Rec& r : rec) { step(p, t, r.a, r.b, r.f); }
  to_vec_(t, &xn[0]);
  for (int i = 0; i < NVEC; i++) { if (!std::isfinite(xn[i])) { return false; } xn[i] = std::fmax(0.0, xn[i]); }
  double h0[MAX_SOI_LAY]; for (int l = 0; l < MAX_SOI_LAY; l++) h0[l] = s.soil[l];
  const double tt0 = s.total();
  from_vec_(s, &xn[0]);
  for (int l = 0; l < MAX_SOI_LAY; l++) {
    s.mehg[l] = (h0[l] > 0.0) ? std::fmin(s.soil[l], s.mehg[l] * s.soil[l] / h0[l]) : 0.0;
  }
  const double d = s.total() - tt0;
  s.m.spin += d; s.y.spin += d; s.cum.spin += d;
  return true;
}
// Relative soil C drift of a record (|C_end - C_start| / C_start; diagnostic of how far the C cycle is from periodic).
inline double rec_c_drift(const std::vector<Rec>& rec) {
  if (rec.empty()) { return 0.0; }
  double c0 = 0.0, c1 = 0.0;
  for (int l = 0; l < MAX_SOI_LAY; l++) { c0 += std::fmax(0.0, rec.front().a.soil[l]); c1 += std::fmax(0.0, rec.back().b.soil[l]); }
  return (c0 > 0.0) ? std::fabs(c1 - c0) / c0 : 0.0;
}

// MeHg index for one month. a_turn[l]: anaerobic C turnover fraction of the month (-); ts[l]: layer T (C).
// Phase M1 diagnostics: effective first-order methylation rate on the layer Hg of the producing layers
// k_m,eff = sum P / sum Hg (1/month; 1/d = / 30.44) and the production-weighted k_demeth = sum P kd / sum P.
inline double mehg_kmeff_d(double prod, double hsub) { return (hsub > 0.0) ? prod / hsub / 30.44 : 0.0; }
inline double mehg_kdeff_d(double kdp, double prod) { return (prod > 0.0) ? kdp / prod / 30.44 : 0.0; }
// Phase M2 item 1: methylation freeze factor of a layer at monthly T t (1 when hg_t2_mehg_frz = 0).
inline double mehg_frz_factor(const Params& p, double t) {
  if (p.t2_mehg_frz == 1) { return (t <= p.t2_mehg_frz_t0) ? 0.0 : 1.0; }
  if (p.t2_mehg_frz == 2) { return std::fmin(1.0, std::fmax(0.0, (t - p.t2_mehg_frz_t0) / p.t2_mehg_frz_dt)); }
  return 1.0;
}
// Phase M4 A: month mean of the daily saturation of a layer (top z, thickness dz) from the daily water table wt[d] (m), each
// day weighted by g[d] (daily freeze factor or thawed indicator, 0-1).
inline double sat_daily(double z, double dz, const double* wt, const double* g, int nd) {
  if (nd <= 0 || !(dz > 0.0)) { return 0.0; }
  double s = 0.0;
  for (int d = 0; d < nd; d++) { if (std::isfinite(wt[d])) { s += std::fmax(0.0, std::fmin(1.0, ((z + dz) - wt[d]) / dz)) * std::fmax(0.0, std::fmin(1.0, g[d])); } }
  return s / nd;
}
// Phase M3: month mean of the daily freeze factors of a layer (hg_t2_mehg_frzd = 1); dts = the month's daily layer T.
inline double mehg_frz_daily(const Params& p, const double* dts, int nd) {
  if (nd <= 0) { return 1.0; }
  double f = 0.0; for (int d = 0; d < nd; d++) { f += mehg_frz_factor(p, dts[d]); }
  return f / nd;
}
inline void mehg_month(const Params& p, State& s, const double* a_turn, const double* ts, int nsl, bool ch4_driver,
                       const double* ffrz = nullptr) {
  const double km = ch4_driver ? p.k_meth_ch4 : p.k_meth_proxy;
  double prod = 0.0, hsub = 0.0, kdp = 0.0;
  // T3: closure substrate Hg(II) = THg - MeHg; rate factor g_class x f_SO4; bioavailability blend; reductive demethylation
  const bool cl3 = (p.t3 == 1 && p.t3_closure == 1);
  const double g3 = t3_rate(p, s.cmt);
  const double wa = (p.t3 == 1) ? p.t3_wavail : 0.0;
  double phb = 0.0;
  if (wa > 0.0) {
    double w = 0.0;
    for (int l = 0; l < std::min(nsl, MAX_SOI_LAY); l++) { const double hl = s.soil[l] + s.diss[l]; if (hl > 0.0) { phb += hl * s.phieq[l]; w += hl; } }
    phb = (w > 0.0) ? phb / w : 0.0;
  }
  const double fr3 = (p.t3 == 1) ? p.t3_fred : 0.0; double red = 0.0, dem = 0.0;
  for (int l = 0; l < MAX_SOI_LAY; l++) {
    const double hl = s.soil[l] + s.diss[l];   // T2: layer Hg = sorbed + dissolved (diss = 0 without hg_t2_diss)
    s.mehg_prodl[l] = 0.0;
    if (l >= nsl || !(hl > 0.0)) { s.mehg[l] = 0.0; continue; }
    const double t = std::isfinite(ts[l]) ? ts[l] : p.t_ref;
    const double m_old = s.mehg[l];
    // phase M1 (hg_t2_mehg_subst): substrate = layer Hg (0), dissolved Hg (1) or Kd-equilibrium dissolved share x Hg (2)
    double hs;
    if (!cl3) {
      hs = (p.t2_mehg_subst == 1) ? std::fmin(hl, std::fmax(0.0, s.diss[l]))
         : (p.t2_mehg_subst == 2) ? hl * std::fmin(1.0, std::fmax(0.0, s.phieq[l])) : hl;
    } else {
      const double h2 = hl - std::fmin(std::fmax(0.0, m_old), hl);   // T3: Hg(II)
      hs = (p.t2_mehg_subst == 1) ? std::fmin(h2, std::fmax(0.0, s.diss[l]))
         : (p.t2_mehg_subst == 2) ? h2 * std::fmin(1.0, std::fmax(0.0, s.phieq[l])) : h2;
    }
    double pr = km * hs * std::fmax(0.0, a_turn[l]) * std::pow(p.q10_meth, (t - p.t_ref) / 10.0);
    if (p.t2_mehg_frz > 0) { pr *= (p.t2_mehg_frzd == 1 && ffrz != nullptr) ? ffrz[l] : mehg_frz_factor(p, t); }   // M2 item 1 / M3 daily
    if (g3 != 1.0) { pr *= g3; }
    if (wa > 0.0 && phb > 0.0) { pr *= (1.0 - wa) + wa * s.phieq[l] / phb; }
    s.mehg_prodl[l] = pr;
    const double kd = p.k_demeth * std::pow(p.q10_demeth, (t - p.t_ref) / 10.0);
    const double meq = pr / kd;
    s.mehg[l] = meq + (s.mehg[l] - meq) * std::exp(-kd);
    s.mehg[l] = std::fmin(std::fmax(s.mehg[l], 0.0), hl);
    const double dl = pr - (s.mehg[l] - m_old); dem += dl;   // T3 diagnostic: gross demethylation
    if (fr3 > 0.0 && dl > 0.0 && t > 0.0) {   // T3 (T5): reductive share to Hg(0), the escape-probability share evades
      const double x = std::fmin(fr3 * dl * std::fmax(0.0, std::fmin(1.0, s.pesc_l[l])), std::fmax(0.0, s.soil[l] - s.mehg[l]));
      s.soil[l] -= x; red += x;
    }
    prod += pr;
    if (pr > 0.0) { hsub += hl; kdp += pr * kd; }   // phase M1 rate diagnostics (layer Hg of the producing layers)
  }
  s.mehg_prod_m += prod; s.mehg_prod_y += prod;
  s.mehg_dem_m += dem; s.mehg_dem_y += dem;
  if (red > 0.0) { Acc a; a.evasion = red; a.soilev = red; a.t3red = red; s.m.add(a); s.y.add(a); s.cum.add(a); }
  s.mehg_hsub_m += hsub; s.mehg_hsub_y += hsub; s.mehg_kdp_m += kdp; s.mehg_kdp_y += kdp;
}

// Restart layout (version 4): [0] version, veg (NUM_PFT x 3), dead (NUM_PFT), wd, soil (MAX_SOI_LAY),
// mehg (MAX_SOI_LAY), h_init, cum uptake, dep, evasion, export, fire, spin, spun (diagnostic continuity), snow (T2),
// diss (MAX_SOI_LAY, T2 phase 2). Still read: v3 (T2 phase 1, NSTATE - MAX_SOI_LAY values), v2 (T1b-T1d, NSTATE -
// MAX_SOI_LAY - 1) and v1 (T1, NSTATE - MAX_SOI_LAY - 3).
const int NSTATE = 1 + NUM_PFT * NUM_PFT_PART + NUM_PFT + 1 + 3 * MAX_SOI_LAY + 9;
inline void pack(const State& s, double* v) {
  int k = 0; v[k++] = 4.0;
  for (int i = 0; i < NUM_PFT; i++) for (int j = 0; j < NUM_PFT_PART; j++) v[k++] = s.veg[i][j];
  for (int i = 0; i < NUM_PFT; i++) v[k++] = s.dead[i];
  v[k++] = s.wd;
  for (int l = 0; l < MAX_SOI_LAY; l++) v[k++] = s.soil[l];
  for (int l = 0; l < MAX_SOI_LAY; l++) v[k++] = s.mehg[l];
  v[k++] = s.h_init; v[k++] = s.cum.uptake; v[k++] = s.cum.dep; v[k++] = s.cum.evasion; v[k++] = s.cum.export_; v[k++] = s.cum.fire;
  v[k++] = s.cum.spin; v[k++] = (double)s.spun;
  v[k++] = s.snow;
  for (int l = 0; l < MAX_SOI_LAY; l++) v[k++] = s.diss[l] + ((l == 0) ? s.mpend : 0.0);   // mpend is 0 at month ends
}
inline bool unpack(State& s, const double* v, int nsl) {
  if (!(v[0] == 1.0 || v[0] == 2.0 || v[0] == 3.0 || v[0] == 4.0)) { return false; }
  int k = 1;
  for (int i = 0; i < NUM_PFT; i++) for (int j = 0; j < NUM_PFT_PART; j++) s.veg[i][j] = v[k++];
  for (int i = 0; i < NUM_PFT; i++) s.dead[i] = v[k++];
  s.wd = v[k++];
  for (int l = 0; l < MAX_SOI_LAY; l++) s.soil[l] = v[k++];
  for (int l = 0; l < MAX_SOI_LAY; l++) s.mehg[l] = v[k++];
  s.h_init = v[k++]; s.cum.clear(); s.cum.uptake = v[k++]; s.cum.dep = v[k++]; s.cum.evasion = v[k++]; s.cum.export_ = v[k++]; s.cum.fire = v[k++];
  s.spun = 0; s.spin_tries = 0;
  if (v[0] >= 2.0) { s.cum.spin = v[k++]; s.spun = (int)std::lround(v[k++]); }
  s.snow = (v[0] >= 3.0) ? v[k++] : 0.0;
  for (int l = 0; l < MAX_SOI_LAY; l++) { s.diss[l] = (v[0] >= 4.0) ? v[k++] : 0.0; }
  s.nsl = nsl; s.init = true; s.m.clear(); s.y.clear();
  return true;
}

} // namespace hgtr
#endif /*HGTRACER_H_*/
