# wetland.ch4_legacy_limiter: positivity limiter and `wtlayer` pre-resolve in the legacy CH4Flux

Elchin Jafarov, 2026-12-15. Branch `tipmip-ch4-limiter` (parent: `1c2c7054`, tipmip = production d72bf3c4 + TROCK).
Default OFF. With the switch off the model is bit-identical to `1c2c7054`.

## The bug

With `wetland.ch4_conserve = 0` (legacy), `Soil_Bgc::CH4Flux` does the following.

* It runs an hourly loop with `dt = 1/24` (a day fraction applied to per-hour rates). `alpha` stays 0, so there is no inter-layer diffusion.
* Oxidation is explicit Michaelis-Menten: `oxid = (1-sat) Vmax TResp c/(km+c) + plant`.
* The layer concentration `c` has no lower bound.

One explicit step is `c' = c - dt V c/(km+c)` with `V = Vmax TResp`. Its minimum over `c` is `-km (s-1)^2` with `s = sqrt(dt V/km)`. That falls below `-km`, the pole of the rate, when `dt V > 4 km`, i.e. `Vmax TResp/km > 96`.

Past the pole `c` is negative and `oxid` is huge and positive. `c` then drifts by `-V dt` per substep and never recovers. The boreal-fen parameters (CMT32: Vmax 50, km 3, Tref 6, q10 1.909) cross that threshold when the top soil layer is warmer than about 33.1 °C. That is the case every July under MIROC-ES2L from about 2050, so 2217 of 5940 CMT32 cell-months (5 cells, 2001-2099) have a large negative `CH4EFFLUXTOT` (down to -5e5 g C m-2 month-1). The thresholds for the other CMTs are CMT6 about 29.1 °C (Tref 2) and CMT31 about 35.9 °C (Vmax 49, km 3.1, Tref 8).

The second defect is a stale `wtlayer`. It is set only inside the bottom-up layer loop, so layers below the water table put their ebullition into a stale layer (initially `fstshlwl`). That adds a concentration to a layer of a different `dz`, so mass is not conserved. It causes the 747 g C m-2 month-1 CMT6 spike (cell (16,22), Sep 2055). Upstream `68d0fac0` already resolves `wtlayer` before the loop (commit 5184a861).

## The switch

```js
"model_settings": { "wetland": { "enabled": true, "ch4": true, "ch4_legacy_limiter": 1 } }   // default 0
```

`ch4_legacy_limiter` is read in `ModelData.cpp` next to `ch4_conserve` and takes 0 or 1 (anything else is FATAL). `Cohort.cpp` passes it to `soilbgc`. It acts only in the legacy path. With `ch4_conserve = 1` it has no effect, because `CH4FluxConserve` already has both fixes.

With the switch on:

1. For each layer-hour, `sink = (oxid + plant + ebullition-efflux) dt` is scaled by `f = min(1, max(c,0)/sink)`. All three terms and the per-PFT `ch4_transport` are scaled by the same `f`. This is the rule of `CH4FluxConserve` (l.1285-1300), exposed as `Soil_Bgc::ch4LimitScale`.
2. `wtlayer` is resolved before the layer loop each hour, as upstream does.

Nothing else changes: no change to diffusion, production or parameters.

## Verification

Test runs: 5 CMT32 cells (Manitoba, MIROC-ES2L, 2001-2099, from the cluster `batch_2` restart) and a mix of 5 CMT6/CMT31 cells. Each run was single-threaded with its own copy of the inputs and parameters. The baseline binary is the same tree at `1c2c7054`, built with the same toolchain and flags.

| check | result |
|---|---|
| switch OFF (explicit `0`) vs baseline binary, 5 CMT32 cells | all 55 output files bit-identical (`tests/regression/identdir.py`: every NetCDF variable byte for byte, restart included) |
| switch OFF vs baseline, 5 CMT6/31 cells | 55 of 55 files bit-identical |
| switch ON, CMT32 | 0 bad months (baseline 2217 of 5940), min -0.0076 |
| switch ON + `oxidkmch4` 8 | 0 bad months, min -0.0076 |
| switch ON, CMT6/31 | the 747 spike in Sep 2055 becomes 0.03 in that month. The largest value in those 5 cells is now 42.8, in 2056. |
| unit tests | 601 of 601 test cases pass (3 new: parsing/default/FATAL, `ch4LimitScale`, step instability and limiter) |

Mean annual CH4 efflux (g C m-2 yr-1, mean over the 5 cells):

| set | 2001-40 legacy | switch on | switch on + km 8 | 2071-99 legacy | switch on | switch on + km 8 |
|---|---|---|---|---|---|---|
| CMT32 | -103 (runaway) | 21.5 | 21.7 | -802 489 (runaway) | 49.5 | 49.6 |
| CMT6/31 | 11.2 | 10.7 | 10.9 | 11.4 | 10.8 | 10.9 |

Oxidation, 2001-40 and 2071-99, in the same units: CMT32 legacy 69.7 and 1568 (runaway), switch on 79.6 and 141.8, switch on + km 8 79.5 and 141.8. CMT6/31 legacy 32.8 and 43.7, switch on 36.0 and 48.9, switch on + km 8 36.0 and 48.9.

Where the legacy run is stable the limiter still changes results a little. The explicit step overshoots 0 slightly at low `c` even at 20 °C, and the limiter removes that. Effluxes are 0.7-1.2 % lower in the clean CMT32 decades (4-6 % in the CMT6/31 set). Oxidation is 6-25 % higher with the switch on; in the diagnostic runs the limiter alone changed it by at most about 1 %, so most of that comes from the `wtlayer` fix (ebullition no longer deposited in a stale layer).

![CMT32 efflux](figures/ch4_legacy_limiter/fig1_cmt32_efflux.png)

![CMT6 spike and CMT6/31 means](figures/ch4_legacy_limiter/fig2_cmt6_31.png)

## `oxidkmch4` 3 → 8 (parameter change, not in this commit)

With km 8 the pole is reached only above about 48 °C (CMT32), 44 °C (CMT6) and 51 °C (CMT31). It removes the CMT32 runaway by itself, with 0 bad months, but it does not fix the stale-`wtlayer` spike. Use it together with the switch. Edits to `parameters_tipmip_reburn/cmt_calparbgc.txt` (not tracked in this repo):

```
line  270  CMT06: 3.000000     // oxidkmch4:   ->  8.000000     // oxidkmch4:
line  532  CMT31: 3.10000      // oxidkmch4:   ->  8.00000      // oxidkmch4:
line  576  CMT32: 3.000000     // oxidkmch4:   ->  8.000000     // oxidkmch4:
```

## Reproduce

* Build: `make` as usual. There are no new compile flags.
* Switch-off identity: run the same case with the baseline binary and with this binary (`"ch4_legacy_limiter": 0`), then `python3 tests/regression/identdir.py OUT_A OUT_B`.
* Unit tests: `make unittest`, then `tests/unit/dvmdostem_unittest -tc='ch4_legacy*'`.

