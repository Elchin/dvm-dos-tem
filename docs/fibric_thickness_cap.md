# fibric_max_thick: default-off cap on the fibric (shallow organic) horizon thickness

Elchin Jafarov, 2026-12-15. Branch `fibric-thickness-cap`, based on `v5q-gpp-fleaf2` at `d72bf3c4`. Default OFF. With the switch off, the model is bit-identical to `d72bf3c4`. Not pushed.

## Why

In the CMT06 equilibrium runs of the hybrid recalibration (TDDD-48, step 3), the fibric horizon thickness comes from its carbon through the Yi et al. (2009) relation, T = (C/1e4/coefshlwa)^(1/coefshlwb) cm. For CMT06, coefshlwa is 0.0652 and coefshlwb is 0.708, and the relation has no upper limit. SHLWDZ grows from 0.10 m to 3.2–4.7 m over the 2000 eq years. Most of the shallow C ends up in L03, which sits at about −0.01 °C. Decomposition there is suppressed by rhmoistfrozen and by the litter C:N factor, and the only export is s2df. SHLWC therefore overshoots its target (3358 gC/m²) by +1000% or more in every wave-3 member.

## The switch

`model_settings.fibric_max_thick` (m):
* 0, the default, turns the cap off. When the key is absent the binary default is 0, and no new code path runs.
* Otherwise the value must be a finite number in [0.02, 5.0] m. Anything else is FATAL. This is the same validation as `humic_max_thick`.

No repo `config/` or `parameters/` file was changed. To use the cap, add the key to a run's own config copy.

## Conservation approach (and why this one)

Once a year, at the DSL step (`Cohort::updateMonthly_DIMgrd`, `currmind == 0`) and **before** `Ground::updateOslThickness5Carbon`, `Soil_Bgc::capFibricThickness()` runs these steps:

1. It finds the fibric layers (top to bottom) and the first humic layer under them, the receiver.
2. It computes the cap carbon C(cap) = coefshlwa · (100·cap)^coefshlwb · 1e4 gC/m². This is the same Yi relation that sets the thickness, so a fibric horizon holding C(cap) is exactly `cap` m thick.
3. It moves the fibric C above C(cap) into the receiver, taking from the **bottom fibric layer first** and working upward. Within a layer, all four C pools (rawc, soma, sompr, somcr) and orgn and avln move in the same fraction. A whole layer moves exactly and leaves zeros (`Soil_Bgc::fibricCapMove`).
4. It refreshes the layer C from `bd`. The existing thickness update and `redivideSoilLayers` then do the rest: the fibric layers shrink to the cap (squeezed water is booked as expelled water by the existing v5f path), and the humic layer thickens with its new C (Yi humic relation).

Why this approach:
* **It works on the `bd` soil arrays**, where C and N live between months, not on the `Layer` copies. In the legacy configuration (`layer_n_remap_fix 0`, the production default) layer N is not synced from `bd` before the re-division, so a layer-level move would conserve C but not N. A `bd`-level move conserves both, whatever `layer_n_remap_fix` is set to.
* **It runs before the C→thickness update.** The thickness then never exceeds the cap at the yearly update, and no new geometry code is needed: the existing Yi relation, the layer split/combine code and the water/front bookkeeping handle the change. Layer thickness is only recomputed in January, so the cap holds all year.
* **It is a pure internal transfer** between two layers of the same column. Column C and N don't change, so no new budget term is needed, and the C and N budgets close exactly as before (see below).
* **Bottom first, pro rata within a layer.** The bottom of the fibric horizon is its oldest material and lies right on top of the humic horizon. That is the material the fibric→humic conversion (the s2df path) acts on. The pools keep their chemistry and their C:N.
* Alternatives I rejected:
  * Capping `dz` alone in `getOslThickness5Carbon` would break the C↔thickness relation and leave a C-dense layer that the rest of the code doesn't expect.
  * Raising s2df changes the decomposition parameters for every cell, not only thick ones.
  * Moving the excess into mineral soil would change MINEC directly.
* No humic layer below the fibric horizon (rare: `redivideDeepLayers` creates one from the last fibric layer once it holds enough SOM): nothing moves that year. `fibcap_noreceiver` counts these years and a warning is logged.

Files changed:
* `include/ModelData.h` and `src/ModelData.cpp`: key, default and validation.
* `include/Soil_Bgc.h` and `src/Soil_Bgc.cpp`: `capFibricThickness`, `fibricCapMove`, `fibricCapCarbon` and counters.
* `src/Cohort.cpp`: pass-through and the call, gated by `fibric_max_thick > 0`.
* `tests/unit/test_fibcap.cpp` (new).
* `tests/regression/fibcap_identity.py` and `fibcap_capcheck.py` (new).
* `tests/README.md`.
* `docs_src/fibric_thickness_cap/`: analysis script and results.

## Tests

* Unit tests (`tests/unit/test_fibcap.cpp`, suite `fibcap`): 7 test cases with 16,140 assertions.
  * Default and parsing, including death tests.
  * `fibricCapCarbon` equals `Ground::carbonFromThickness` (CMT06 hand value: 0.5 m gives 10,393 gC/m²).
  * A hand case for `fibricCapMove`.
  * A property test over 500 random columns: every pool is conserved to 1e-13, fibric C equals the cap C, and all pools stay ≥ 0.
  * On a CMT06-like column: off and below-cap are bit-identical no-ops. With the cap on, fibric dz equals the cap after `updateOslThickness5Carbon` and column C and N are conserved. A column with no humic receiver moves nothing.
  * Full suite: **599 of 599 pass**.
* Switch-off bit-identity (`tests/regression/fibcap_identity.py`; both binaries built with the same `GIT_SHA`; identical environment). In every case diff is 0 and max |A−B| is 0:

| case | A | B | files | data-identical | byte-identical |
|---|---|---|---|---|---|
| prod config, Toolik demo, 4 cells, -p 10 -e 200 -s 20 -t 30 (tr outputs + restarts) | d72bf3c4 | this branch | 51 | 51 | 50 (run_status: runtime) |
| same with eq/sp/tr outputs on | d72bf3c4 | this branch | 143 | 143 | 142 |
| same 4 cells, --force-cmt 6, explicit `"fibric_max_thick": 0` in B | d72bf3c4 | this branch | 52 | 52 | 51 |
| CMT06 wave-3 control config (S3L3_CMT06_00), -p 100 -e 300 | campaign pin 3b4d2bba | 3b4d2bba + this patch | 52 | 52 | 0 (different GIT_SHA attribute) |

## Results: CMT06 wave-3 control with the cap on

Setup: the S3L3_CMT06_00 config and parameter copy (wave-3 control: S2HM2 centre _22, rescaled init pools, initminec 73000). `--force-cmt 6 -p 100 -e 2000 -s 0 -t 0`, using a binary of the campaign pin 3b4d2bba with this patch applied, because the campaign config uses the recal-fix switches. The new output dirs are in ~/tem-dev/fibcap/cap_runs/. "off" is the finished wave-3 control run. Values are for the last eq year; the trends compare the last 10 years with years 1891–1900, in % per century.

| run | SHLWDZ (m) | humic dz (m) | SHLWC vs 3358 | DEEPC vs 8401 | MINEC vs 44252 | ORGN vs 2698 | SHLWC trend | DEEPC trend | total SOC | max abs C residual | max abs N residual |
|---|---|---|---|---|---|---|---|---|---|---|---|
| off | 3.200 | 0.168 | +1054% | +1% | −0% | +2% | +3.97 | −0.04 | 91,329 | 9.1e-3 | 1.3e-3 |
| cap 1.0 m | 1.000 | 0.575 | +407% | +237% | −0% | +2% | −0.11 | +3.44 | 89,371 | 8.9e-3 | 1.3e-3 |
| cap 0.5 m | 0.500 | 0.628 | +210% | +267% | −1% | +1% | −0.03 | +3.15 | 85,133 | 9.3e-3 | 1.3e-3 |
| cap 0.3 m | 0.300 | 0.508 | +116% | +199% | −4% | −0% | +0.02 | +3.27 | 74,651 | 7.3e-3 | 1.7e-3 |

* The cap works as designed: the fibric horizon never exceeds the cap (`fibcap_capcheck.py` PASS for all three runs), and SHLWC sits at C(cap) and stops trending.
* Budgets: the yearly C residual is d(SOC+VEGC+DEADC+DWDC) − (GPP − RECO − DOCLEACH), and the N residual is d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) − (NINPUT − NLOST − NLOSTBR − DONLEACH). Both stay at the float32 output round-off level, < 0.01 gC/m²/yr and < 0.002 gN/m²/yr, the same as with the cap off. The transfer adds no residual.
* The carbon moves down a horizon. DEEPC is +199% to +267% and still rising about 3.3% per century, the same pattern as s2df ×10 in wave 3. Total SOC drops at the lower caps (−18% at 0.3 m), so some of the moved C does decompose in the humic layer.
* To meet the SHLWC target through the cap alone, it would have to be about 0.10 m, since C(0.10 m) ≈ 3,300 gC/m² for CMT06. That is about the initial fibric thickness.
* MINEC is unaffected (the cap doesn't move C into mineral). ORGN is unchanged.

![trajectories](figures/fibric_thickness_cap/fig1_trajectories.png)

![budget residuals](figures/fibric_thickness_cap/fig2_budget_residuals.png)

![profiles](figures/fibric_thickness_cap/fig3_profile_last_eq_year.png)

## Notes and caveats

* The cap fixes the geometry problem (a frozen 3–4 m fibric slab). It does not fix the export problem: humic C now accumulates instead. Pairing the cap with a higher humic export (d2mf or deep-pool kdc) is the natural wave-4 combination.
* Moved C keeps its pool identity, so rawc and soma land in the humic layer and decompose at humic-layer conditions. The per-layer litterfall C:N history (`prvltrfcnque`) is not moved; that is the legacy behaviour, with `layer_bookkeep_fix 0`.
* The cap is applied once a year, at the same time as the thickness update. Within a year fibric C grows, but dz is fixed until the next January.
* The post-fire re-division path doesn't call the cap. Fire only thins the fibric horizon.
* No new restart state. The counters (`fibcap_moved_c`, `fibcap_cum_c`, `fibcap_noreceiver`) are not written to output.

Refs: organic C↔thickness relation: Yi et al. 2009, doi:10.1029/2008JG000841; Yi et al. 2010, doi:10.1029/2010JG001302. The cap itself (fibric→humic conversion at a maximum thickness) has no published source.
