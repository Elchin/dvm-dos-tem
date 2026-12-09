# Production-candidate preparation for feat/hg-panarctic-ready (2026-12-08)

Base: `feat/hg-panarctic-ready` @ `09e4b92c` (clean at start). This commit adds docs and one config file only: **no code, no
`parameters/`, no change to `config/config.js`, no default change.** Production `v5q-gpp-fleaf2` (29f26b5d) is not touched. Nothing is pushed.
Authorisation: Elchin, 2026-12-08 7:41 PM ET, "Proceed with your advice and prepare the production branch".

## What the advice was
For a carbon science run: use both layer switches in the config, keep Hg off, run straight through. That is enough for native Toolik CMT06
at this stage. It is **not** enough to call every community type ready, and it says nothing about equilibrium C:N or permafrost.
Calibration-expert (advisory) agreed: both switches 1 in the science config, committed defaults stay 0 (a default change would move the
regression baseline and was not requested), record both values in the run config.

## What was added
| File | Purpose |
|---|---|
| `config/config_science_carbon.js` | Science config for a carbon run, separate from `config/config.js`. |
| `docs_src/panready_20261208/RUN_CHECKLIST.md` | Layer-switch decision recorded (set both to 1 in the science config; defaults remain 0; run straight through; Hg off). |
| `docs_src/panready_20261208/PRODPREP_NOTES.md` | These notes. |
| `docs_src/panready_20261208/figures/prodprep_slf_fig1_cn.png`, `prodprep_slf_fig2_n_npp.png`, `prodprep_fig3_caveat_cmts.png` | Plots from the science-layerfix run data. |

## The science config
`config/config_science_carbon.js` is `config/config.js` with:
1. **Explicit switches** (new keys at the top of `model_settings`): `layer_n_remap_fix` 1, `layer_bookkeep_fix` 1, `hg_tracer` 0.
   `layer_bookkeep_fix` 1 requires `layer_n_remap_fix` 1 (the model exits FATAL otherwise), so the pair is set together. It was tested only as a pair.
2. **The Toolik-template overrides of the completed L runs** (`runs/SLF/*L`, template `hg_t2/sites2/NL_P01_S/config.js`), carried over so that the file
   reproduces the runs the layer-switch check was made with: `thermal_solver` 1, `moss_water_scheme` 1, `moss_tc_scheme` 2, `org_tc_*`
   (scheme 1, dry 0.08571, kfrz 0.5134, kunf 0.27, thre_f 0.1795, thre_h 0.5638), `snowmelt_heat_cap` 1, `bnf_scheme` 3 (`bnf_asym` 0.6, `bnf_const` 0),
   `n_leach_fix` 1, `n_leach_curn_fix` 1, `eq_nunlim_years` 0, `energy_diag` 1, `richards_ksat_harmonic` 1, `richards_lowsat_deriv_fix` 1,
   `richards_sat_deriv_fix` 0, `richards_mass_guard` 0, the `thermokarst_*` parameter keys (read only when `thermokarst` = 1, which stays 0),
   and three changed repo values: `n_safetynet_conserve` 2 -> 1, `baseline_start` 1901 -> 1940, `baseline_end` 1931 -> 1970 (each marked `SCIENCE override`).
   **Superseded 2026-12-09:** the baseline override was dropped; the science config now uses `baseline_start` 1901 / `baseline_end` 1931 (exclusive end, so the 1901–1930 mean, same as `config/config.js`). See `docs_src/panready_20261209/PROD_FOLLOWUP_NOTES.md`.
   These are the Toolik calibration template's settings. **They are not calibrated for other CMTs or regions**; review them per site before a pan-Arctic run.
3. Nothing else differs from `config/config.js`. Run-specific `IO` paths are the repo template (relative `demo-data/...` paths, `output/`): the file is a
   template, so copy it and set `parameter_dir`, the input files, `output_dir`, `output_spec_file`, `restart_from ""` and the `output_nc_*` flags for the run.
   `fire_wiemip_fixes` keeps the repo default -1; the L runs left it absent, which is the same default.
   Process fire stays off (`fire_process_wildfire` is not set).

## Verification (all on calib-elchin, binary `bins/binHD` = 09e4b92c model code, md5 c6d84fe1...)
- Defaults unchanged: parsed `config/config.js` has neither layer key (code default 0) and no `hg_tracer`; `config/config.js` and `parameters/` are byte-identical to HEAD (`git status`/`git diff` clean).
- Science config accepted by the model: a fresh Toolik CMT06 run, pr 10 + eq 65 (75 yr), 1 core, written to a new directory
  (`runs/PRODPREP/T06S`), exit 0. Its `config_record.js` shows `layer_n_remap_fix` 1, `layer_bookkeep_fix` 1, `hg_tracer` 0.
- The run config was the science config with only the `IO` block replaced by that of T06L. Its non-IO sections equal T06L's except the two explicit/default keys
  (`hg_tracer` 0 and `fire_wiemip_fixes` -1 are defaults that T06L left absent).
- **All 72 variables in 36 eq NetCDF files are bit-identical to the existing T06L result.** Soil safety-net events 125, vegetation give-ups 0 (same as T06L). T06L was not overwritten.
- Unit tests: 592/592 test cases passed (doctest status SUCCESS; the summary line also lists 8 failed assertions out of 3,188,786, which the runner does not count as failed test cases).

## Results the config rests on (75 fresh years, Toolik CMT06 with reading-A start C:N 24.56)
| | defaults (legacy remap) | both switches 1 |
|---|---|---|
| End available N / unrooted | 728 / 727 g N m-2 | 0.41 / 0.006 |
| Largest 1-yr available-N rise | +771 (eq yr 11) | 0.21 |
| Stranded organic N (C:N < 5) | 672 g N m-2 | 0 |
| Humic C:N / first mineral C:N | 44.7 / 37.1 | 25.6 / 23.7 |
| NPP, last 10 yr | 173 | 164 (about 5 % lower) |
| Soil safety-net events / give-ups | 23 / 0 | 125 / 0 |

Figures: `figures/prodprep_slf_fig1_cn.png` (humic and first-mineral C:N, all CMTs, D vs L), `prodprep_slf_fig2_n_npp.png` (available-N release, stranded N, NPP),
`prodprep_fig3_caveat_cmts.png` (NPP, stranded N and column N change for the CMTs below). The default-remap 44.7 is not a clean reference (672 g N stranded, bottom-layer C:N 0.79).

## Caveats: why this is a production candidate for native Toolik CMT06 only, not "every CMT is ready"
- **75 years is not equilibrium** and does not form permafrost at Toolik (active layer about 5.5 m).
- **Humic C:N 25.6 is acceptable for this stage, not evidence that equilibrium humic C:N will land in 36-79.** A 1,000-year run from a uniform start near 24 still had humic C:N below 36.
  Reading A fixes the start provenance, not equilibrium C:N. Do not recalibrate CMT06 to push the 75-year value into 36-79; do not turn the layer switches off to recover 44.7.
- **CMT12 and CMT20** (forced on the Toolik template) still leave organic N in the bottom layer: 65.7 and 87.5 g N m-2 (bottom C:N 1.27 and 0.25). CMT20 NPP is about 1,205 g C m-2 yr-1, a forced-template result, not a site calibration.
- **CMT14** (boreal birch forced on Toolik) builds available N from about 68 to 333 g N m-2 over the 65 eq years with about 203 g unrooted; the switches barely change it. This is not the remap release.
  Check CMT12, CMT20 and CMT14 on their own inputs before treating them as ready. Do not retune them from the Toolik template.
- **CMT32 NPP drops about half** with the switches on (Toolik 177 -> 72, bog 67 -> 34) while stranded N on Toolik goes 192 -> 0. It is hidden by the median NPP change of -0.4 %.
  Look at it before saying wetland carbon is unaffected. It is not a reason to keep the legacy remap. CMT03 (Toolik 251 -> 140) and CMT69 (145 -> 93) also fall.
- **Native CMT06 NPP** falls only 173 -> 164 (about 5 %), but soil safety-net events rise 23 -> 125. Give-ups stay 0. This is not a collapse.
- **Process fire is still blocked** by the Fireweed integer-lambda bug. Do not set `fire_process_wildfire`. Classic fire is OK.
- **Restart chains are not bitwise** with the enthalpy solver. Run pr + eq (and later stages) straight through from a fresh start (`restart_from ""`).
- **Hg is off** for carbon science. If Hg is turned on later, an absent `hg_t2` means the T2 preset, **not T3K**; T3K needs the B2F overlay and hg_t3 settings passed explicitly. RI and f_conn are not adopted.
- **Column N drift**: soil column N still rises by about 38-40 g N m-2 over the 75 years in the Toolik CMT06 pair (ecosystem 38.4, soil column 39.6), with or without the switches. That is the parked N-drift item, not a new effect.
- The pair of switches was tested together; this does not show that either one alone is enough. A science run that leaves the committed defaults untouched gets the legacy remap and the CMT06/55 release.
- Decisions left to Elchin: whether to ever change the committed defaults (moves the regression baseline), the inherited Toolik-template overrides for other regions, a push, and any pin/rename of production.

## Run recipe
`cp config/config_science_carbon.js <rundir>/config.js`, set the IO block (inputs, `parameter_dir` = the repo `parameters/` or a copy that passes `check_init_soil_cn.py --strict`),
set `restart_from ""`, use a fresh `output_dir`, pass the config with `-f`, then check the written `config_record.js` for `layer_n_remap_fix` 1, `layer_bookkeep_fix` 1, `hg_tracer` 0.
Pin the commit that adds this file and rebuild with `~/tem-dev/build.sh` so the Git_SHA has no "-dirty" (see RUN_CHECKLIST).
