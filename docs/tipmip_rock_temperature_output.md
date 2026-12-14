# TIPMIP: monthly rock-layer temperature output (TROCK, ROCKDEPTH, ROCKDZ)

Branch `tipmip` (local, off production `v5q-gpp-fleaf2` @ d72bf3c4). Output only: no physics, inputs,
parameters or default config change. Requested by Elchin Jafarov for TIPMIP-permafrost (deadline 2027-01-01):
Goran's permafrost-extent metric needs the full soil + rock column temperature (tsl), but rock temperatures were
only written to the restart file as an end-of-stage snapshot.

## What existed before (d72bf3c4)

* The ground column is snow + soil + rock. Soil has at most `MAX_SOI_LAY` = 22 layers (1 moss + 3 shallow +
  3 deep organic + 15 mineral, `include/layerconst.h`). Below it are `MAX_ROC_LAY` = 5 rock (`ParentLayer`,
  `isRock`) layers.
* **TLAYER, LAYERDEPTH, LAYERDZ and LAYERTYPE exclude rock.** They use dimension `layer` = `MAX_SOI_LAY` (22) and are
  filled from `d_sois.ts` / `cd.m_soil.z,dz`, which `Soil_Env::retrieveDailyTM` fills only for `isSoil` layers
  (unused slots are fill). At the Toolik demo pixel 20 of the 22 slots are used and the soil column ends at 5.33 m.
* Rock temperatures were computed every day (`d_sois.trock[5]`, same loop) but never averaged or written to
  NetCDF output; only `restart-*.nc` `TSrock(Y, X, rocklayer)` / `DZrock` carried the end-of-stage values.
  `TBOTROCK` is not an output_spec variable either.
* **Rock geometry is fixed in code, not in parameters:** `ROCKTHICK = {2, 4, 8, 16, 20}` m
  (`layerconst.h`), `Ground::soilparent.thick = 50.0` m (`Ground.cpp`), clipped by
  `SoilParent::updateThicknesses`: exactly 5 layers, 50 m of rock. A restart run reads `DZrock` back from
  the restart file (same values). So the full column bottom = soil bottom + 50 m (55.33 m at the demo pixel).
  The rock layers move with the soil bottom (organic layer growth or fire burn-off shifts ROCKDEPTH, not ROCKDZ).

## What was added

| variable | dims | units | resolutions | content |
|---|---|---|---|---|
| `TROCK` | (time, rocklayer, y, x) | degree_C | daily, monthly, yearly | rock layer temperature: day value / monthly mean of the days / yearly mean of the months |
| `ROCKDEPTH` | (time, rocklayer, y, x) | m | monthly, yearly | depth from the soil surface to the top of each rock layer (end of month / year) |
| `ROCKDZ` | (time, rocklayer, y, x) | m | monthly, yearly | rock layer thickness (2, 4, 8, 16, 20) |

`rocklayer` = 5, top to bottom; the same dimension name the restart file already uses for `TSrock`.

New `config/output_spec.csv` rows (all default off: no resolution selected):

```
ROCKDEPTH,Depth from soil surface to top of rock (bedrock) layer,m,,,invalid,invalid,invalid,forced,double,
ROCKDZ,Rock (bedrock) layer thickness,m,,,invalid,invalid,invalid,forced,double,
TROCK,Temperature by rock (bedrock) layer below the soil column,degree_C,,,,invalid,invalid,forced,double,
```

Enable monthly (in a copy of output_spec.csv put `m` in the Monthly column, or use pyddt outspec):

```
TROCK,Temperature by rock (bedrock) layer below the soil column,degree_C,,m,,invalid,invalid,forced,double,
ROCKDEPTH,Depth from soil surface to top of rock (bedrock) layer,m,,m,invalid,invalid,invalid,forced,double,
ROCKDZ,Rock (bedrock) layer thickness,m,,m,invalid,invalid,invalid,forced,double,
```

To rebuild the full profile for tsl, also enable `TLAYER`, `LAYERDEPTH` and `LAYERDZ` at the same resolution:
the soil layers (valid LAYERDZ slots) come first, then the 5 rock layers. `ROCKDEPTH[0]` equals the soil column bottom
(sum of LAYERDZ) every month, and `ROCKDEPTH[k+1] = ROCKDEPTH[k] + ROCKDZ[k]` (both checked in the test runs).

Code: `include/RockOutput.h` (name test, geometry from the layer list, missing-safe mean); `EnvData`
(`daily_trock`, monthly/yearly means of `trock` in the grnd_* begin/end functions; these state slots were unused
before, so nothing else reads them); `OutputSpec.rocklayer` and the `rocklayer` dimension in
`ModelData::create_netCDF_output_files`; writers after TLAYER in `Runner::output_netCDF`; holders in
`OutputHolder.h`. `pyddt` preflight: rock variables no longer trip the "layer output without LAYERDZ" error, and
TROCK without ROCKDZ/ROCKDEPTH is a warning.

## Default-off, bit-identical check

Both binaries were built on calib-elchin with `./build-conda.sh -j8` (conda gxx 13): d72bf3c4 itself and this branch.
Toolik demo (`demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10`, 2 run pixels), repo
`config/config.js` and `parameters/`, `-p 10 -e 75 -s 25 -t 75 -n 0`, 1 thread. Compared with
`ncident.py` (every variable bitwise, variable attributes, dims; only the build tag `Git_SHA`, wall-clock
`total_runtime` and the `config_record.js` `git_sha` line are skipped):

| comparison | files | result |
|---|---|---|
| default output_spec, d72bf3c4 vs tipmip | 6 nc + config_record | identical |
| "broad" spec (229 existing variables enabled, monthly/yearly with all dims), d72bf3c4 vs tipmip | 231 nc | identical |
| broad, d72bf3c4 vs tipmip with TROCK + ROCKDEPTH + ROCKDZ monthly also on | 231 common nc | identical (+3 new files) |
| closure spec, 1 pixel, `-t 1 -n 75` (sc 2001-2075), d72bf3c4 vs tipmip + rock outputs | 50 common nc | identical (+6 new files) |

Mass balance (`tests/regression/closure.py` formulas, sc 2001-2075, pixel 0,0), identical for both binaries:
water residual -0.18 % of P (pass < 1 %), C max |annual residual| 0.0020 gC/m2/yr (pass < 0.5),
N mean residual 4e-6 gN/m2/yr (pass < 1).

## Sanity of the new output (tr 1966-1975, pixel 0,0)

| | bottom soil layer (19) | rock 0 (5.3-7.3 m) | rock 1 (7.3-11.3) | rock 2 (11.3-19.3) | rock 3 (19.3-35.3) | rock 4 (35.3-55.3) |
|---|---|---|---|---|---|---|
| Jan mean (degC) | -5.78 | -5.33 | -4.51 | -4.87 | -4.71 | -4.57 |
| Jul mean (degC) | -4.91 | -5.46 | -6.04 | -5.12 | -4.73 | -4.58 |
| annual range (K) | 5.15 | 4.41 | 2.00 | 0.38 | 0.064 | 0.013 |
| annual mean (degC) | | -5.30 | -5.20 | -5.00 | -4.73 | -4.58 |

* Continuous with the bottom soil layer. The amplitude damps with depth and the phase lags
  (rock 1 is coldest in summer). The annual mean warms slightly with depth. No fill values at run pixels
  (fill only outside the run mask).
* The last day's daily TROCK == `restart-tr.nc` `TSrock`, bit for bit (both pixels). Monthly TROCK is the
  December mean, so it differs from the restart snapshot by up to 0.63 K in the top rock layer (< 0.002 K at
  2075 in the sc run). Mean of daily TROCK == monthly TROCK (max diff 5e-15); mean of monthly == yearly (3e-15).
* ROCKDZ is 2, 4, 8, 16, 20 every month; ROCKDEPTH[0] varies 5.3293-5.3305 m with the organic layer.
* With model_settings.fire = 1, tr.fire = true and fire_process_wildfire = true, the run and the checks also pass
  (no burn happened at these pixels in 1901-1975, so it is only a smoke test).

![depth-time](figures/tipmip_rock/trock_fig1_depth_time.png)

*Fig. 1. Soil (TLAYER) + rock (TROCK) monthly temperature vs depth (symlog axis), 1966-1975, and annual means 1901-1975.*

![profile](figures/tipmip_rock/trock_fig2_profile_amplitude.png)

*Fig. 2. 1966-1975 climatology (trumpet curve) and annual range vs depth: the rock layers continue the soil profile.*

![timeseries](figures/tipmip_rock/trock_fig3_timeseries_restart.png)

*Fig. 3. Monthly (markers) and daily (thin) TROCK with the bottom soil layer, and the restart TSrock (x) = last daily value.*

Figures: `python3 docs/figures/tipmip_rock/plot_trock.py ~/tem-dev/tipmip_runs/runs docs/figures/tipmip_rock`.

## Tests

* `tests/unit/test_rock_output.cpp` (doctest suite `rock_output`, 6 cases): name test, layer constants
  (5 layers, 50 m), geometry from a layer list, EnvData daily/monthly/yearly means (bit-equal), missing-day
  propagation, and `create_netCDF_output_files` gives TROCK/ROCKDEPTH `(time, rocklayer=5, y, x)` while TLAYER
  keeps `layer=22` and an unrequested ROCKDZ makes no file.
* `tests/regression/check_trock_output.py OUTPUT_DIR [STAGE]`: dims, time steps, no fill at run pixels, range,
  ROCKDZ values, ROCKDEPTH stacking and soil-bottom match, daily restart equality. It passes on the monthly, daily,
  yearly, fire-on and sc test runs, and fails (as it should) on a run without TROCK.
* Full unit suite (`./build-conda.sh -j8 unittest`): 598 test cases pass (592 before + 6 new); the 8 failing
  assertions are the existing `[KNOWN BUG: xfail]` cases, the same as on d72bf3c4.
  `tests/regression/test_closure.py`: 15 tests OK.

## TIPMIP run notes (config, not code)

Process-based wildfire is a run-config matter; this branch does not touch fire code. The switches are:
`model_settings.fire` = 1 (master switch); `stage_settings.<stage>.fire` = true for tr/sc (eq/sp use FRI only);
`fire_process_wildfire` = true in the `dsb.fire` block (Reburn: Fireweed + Burnup; needs `scripts/get_external.sh`
and the `fire_fuel_model_file` / `fire_fosberg_*_file` IO entries); `ignition_tr`/`ignition_sc` = 0 (explicit
fire files `hist_exp_fire_file` / `proj_exp_fire_file`, here the WIEMIP fire inputs); and
`model_settings.fire_wiemip_fixes` (-1 = follow `fire`). Note: `config/config_science_carbon.js` says "Do not use
fire_process_wildfire", so the TIPMIP config has to override that deliberately.

Test-run layout on calib-elchin: `~/tem-dev/tipmip_runs/{bin,runs,tools,logs,closure}` (tools/specgen.py,
mkrun.sh, ncident.py, sanity.py).
