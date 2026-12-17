# front_order_guard default ON (TIPMIP)

Branch tipmip-front-order-default-on, parent 39c99da0 (nonvasc_leafc_cap = 2), on top of 304b47b5 (front_order_guard added, default off).
Local only, not pushed. Elchin approved the default change on 2026-12-16, 8:26 PM ET. front_null_guard is the precedent (also default on).

## What changed

- src/ModelData.cpp: model_settings.front_order_guard is read with default 1. The constructor default with no config is also 1.
  Valid values are still 0 and 1; anything else is FATAL.
- include/Ground.h: Ground::front_order_guard is 1 by default. Cohort still copies the ModelData value, so a run always uses the config value.
- Comments in ModelData.h, Ground.h, Ground.cpp and Cohort.cpp updated.
- config/tipmip/config.tipmip_fixes.js (this branch's own copy of the TIPMIP template): adds "front_order_guard": 1 next to front_null_guard,
  so the setting is explicit in the template. config/config.js has no TIPMIP switches, so it is unchanged and runs with the code default (1).
  No parameters/ file is touched, and the production checkout's config/ is not edited.

To get the legacy, pre-guard behaviour, set "front_order_guard": 0 in model_settings.

What the guard does is unchanged (see tipmip_cmt50_front_order_nanfix.md). When a shrinking organic layer would leave the freeze/thaw front deque
out of depth order, the fronts inside that layer are compressed with it, and frozenfrac from fronts is limited to [0, 1]. Where that never happens,
nothing changes. **Default on is not bit-identical to the old default in cells where the guard fires.** Earlier 304b47b5 tests had it firing in 11 of 20 non-NaN cells, changing soil C by -6.8% to +4.7%.

## Tests

Unit (tests/unit/test_tipmip_diag.cpp):
- ModelData default, key absent and empty config all give 1, which equals explicit 1. Explicit 0 gives 0. 2 and -1 are FATAL. A default Ground is 1.
- The legacy test cases now set front_order_guard = 0 explicitly. They have the same expected values as before, so explicit 0 still gives the legacy result.
- New case: a default Ground behaves exactly like explicit 1. On the CMT50 shrink case its fronts are compressed and sorted with one fix counted, and explicit 0 is unsorted.
  Growth, a small shrink and callers with no old thickness are bit-identical across default, 0 and 1. frozenfrac from the unsorted deque is 1.0 for both default and 1, and 1.65 for 0.
- Full suite: 618 test cases, 618 passed. 8 assertions fail, all in the 5 known [KNOWN BUG: xfail] cases. Those are the same failing cases as at 39c99da0 (617 cases).

Integration: single-cell full spins, -p 100 -e 2000 -s 200 -t 0, MIROC inputs, parameters_respin_cfall040, nonvasc_leafc_cap 1, front_null_guard 1.
Raw compare of restart-pr/eq/sp and run_status, with mask_and_scale off and total_runtime excluded:

| cell | new binary setting | reference run | result | guard fixes |
|---|---|---|---|---|
| 53.75N 67.25W (CMT50 NaN cell) | key absent (default) | 304b47b5 binary, explicit 1 | bit-identical | 1 |
| 53.75N 67.25W | explicit 0 | b5cef232 (pre-guard) | bit-identical | 0 |
| 52.25N 70.25W (guard fires) | key absent | 304b47b5, explicit 1 | bit-identical | 3 |
| 52.25N 70.25W | explicit 0 | b5cef232 | bit-identical | 0 |
| 52.25N 73.75W (guard never fires) | key absent | 304b47b5, explicit 1 | bit-identical | 0 |
| 52.25N 73.75W | explicit 0 | b5cef232 | bit-identical | 0 |

![default vs explicit 0, NaN cell](figures/tipmip_front_order_default_on/nan_cell_default_vs_off.png)

With explicit 0 the NaN cell ends eq with one NaN SOM layer under 1 mm thick, which is the original CMT50 symptom. With the default it has no NaN layer.

![bit-identity checks](figures/tipmip_front_order_default_on/bitid_checks.png)

Runs, scripts and results are on calib-elchin in ~/tem-dev/front_order_default/ (runs/, tools/, bitid_results.json, unit.log).

