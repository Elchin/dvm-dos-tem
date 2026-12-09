# Process fire fix: Fireweed all-zero fuel check (2026-12-08)

Branch `feat/hg-panarctic-ready`, on top of 1b755f08. VM calib-elchin. Local commit, not pushed.

## Cause (from PANREADY §3)
Fireweed a3391c0 includes 45fbc5c (2026-08-10). In `SpreadCalcsRothermelAlbini_Het`
(`C++/FireweedRAFireSpread.cpp:2119`) the early return for "no fuel" is
`std::all_of(w_o_ij.begin(), w_o_ij.end(), [](int i) { return i == 0.0; })`.
The lambda takes `int`, so every loading below 1 kg m-2 truncates to 0. Tundra fuel beds
(F1p: w_o_ij 0.644, 0, 0.503, 0, 0.259, 0) take the early return with R = I_R = heatSource = 0.
Burnup then has no igniting intensity, and the fire never ignites.

## Change
- `scripts/external_patches/Fireweed/0001-all-zero-fuel-check-double.patch`: one line, the lambda takes `double`
  (`[](double w) { return w == 0.0; }`). Nothing else in Fireweed or Burnup changes.
- `scripts/get_external.sh`: after checking out the pinned hash, it applies every
  `scripts/external_patches/<Module>/*.patch`. It is idempotent: a patch that is already applied is skipped.
  When the pin changes, it reverse-applies the patches first so the checkout is clean.
  It now fetches only when the pinned commit is not present locally. Before this change it fetched on every call.
  Pins are unchanged: Fireweed a3391c0, Burnup cd48660.
- `external/ExternalReadMe.txt`: points to the script and the patches.
- The CI workflow (`.github/workflows/rts-tests.yml`) and `tests/regression/reburn/run_all.sh` already call
  `scripts/get_external.sh`, so both pick up the patch.
- Model code, `parameters/`, layer-switch defaults, Hg defaults and classic fire are unchanged. Production `v5q-gpp-fleaf2` is untouched.

How the fix survives a fresh checkout: the patch is tracked in this repo and the fetch script applies it.
Test: copy only `scripts/get_external.sh` and `scripts/external_patches/` into an empty directory, run the script
(fresh clones from GitHub), and `diff -r -x .git` against the worktree's external clones. Both Fireweed and Burnup match.
Running the script a second time in the worktree reports "already applied".
Limit: an existing unpatched clone only gets the fix when `scripts/get_external.sh` is run again. The Makefile does not check it.

## Verification (binary bins/binFW md5 43b93c28; reference bins/binHD md5 c6d84fe1 = 09e4b92c/1b755f08 model code, unpatched)
Figures: `figures/processfire_fig1_f1p_burns.png`, `processfire_fig2_f1c_classic.png`, `processfire_fig3_ignition_intensity.png`;
numbers: `data/processfire_summary.json`.

1. Debug run, -n 17, `-l debug`, from a copy of the same pre-merge binFC spin restart (same protocol as runs/FD):
   | run | ignited | Burnup igniting intensity (kW m-2) |
   |---|---|---|
   | D1 pre-merge binFC (Fireweed 31051b0) | yes | 980.11 |
   | D5 current binHD (unpatched a3391c0) | no (log ends at "Dump the spread calculations", exit 139) | - |
   | D4 earlier scratch fix binFF | yes | 980.281 |
   | **fixed binFW** | **yes, main yr 15** | **980.281** |
   binFW outputs equal the scratch-fix D4 outputs in all 104 files (only `run_status.nc:total_runtime` differs).
   The +0.17 kW m-2 (0.02%) against pre-merge comes from the other Fireweed and model changes between the two pins. Both start from the same restart.
   The `-l debug` segfault does not occur with the fix, exit 0.
2. Full F1p case (spin 20 + main 75, process fire), run_case.py:
   | run | burn years (main) | burned soil C per fire (g C m-2) | total soil C | total veg C | safety-net events (main) |
   |---|---|---|---|---|---|
   | pre-merge binFC (hgmerge) | 15, 30, 45, 60 | 497, 470, 360, 466 | 1794 | 238 | 25 |
   | current binHD | none | - | 0 | 0 | 0 |
   | **fixed binFW** | **15, 30, 45, 60** | **498, 469, 413, 485** | **1865** | **244** | 34 |
   All runs exit 0 with run_status 100. `cell_timelimit` is 0, the repo default.
3. Classic fire F1c, binFW vs binHD: bit-identical in all spin (77) and main (104) output files, except `total_runtime`.
   It burns in main years 15/30/45/60, 1771 g C m-2.
4. Fire-off regression sets: prod (8 cases) and calib8 (8 cases), binFW against the existing binHD runs
   (runs/REG_*_PR1vHD/B): **A==B bit-identical in all 16 cases, RESULT: PASS** for both sets.
5. Unit tests: 592/592 test cases passed. There are 8 failed assertions, which is the same count as the binHD baseline (unittest_hd2).

## Caveats
- This is a local patch on top of the upstream pin. It should still be reported to JoshuaRady/Fireweed. Nothing was sent or pushed upstream.
- In debug mode, a genuinely zero fuel bed still takes the early return, and the debug dump of its empty SpreadCalcs vectors could still crash.
  This only affects `-l debug`. It was not changed here.
- Process-fire burn severity is checked only on one Toolik/TVC F1p case. It is not calibrated pan-Arctic.
  Soil C burned at main year 45 is 15% above the pre-merge run, and there are more safety-net events (34 vs 25). Both are within this one 75-year case.
- Post-fire soil C differs from the pre-merge run, even though the amounts burned are similar (fig 1, right panel).
  The fixed run ends main year 75 at 52,797 g C m-2. The pre-merge run ends at 54,122 and the unburned binHD run at 54,700.
  The extra loss is a decline in the years after the fires, mainly years 30-37, not in the burn itself.
  It comes from the merged model's post-fire soil response, not from this patch. It was not investigated here.
  Look at it before using process-fire soil C results.
- Restart chains with the enthalpy solver are still not bitwise.

## VM time (/usr/bin/time, data/time/)
build -j2 223 CPU-s; debug run 19; 20 case runs (-P 2) 747; unit tests 234; analysis about 10.
**Total about 1233 CPU-s, or 0.34 core-h** (wall about 11 min). At most 2 model processes ran at once. All runs used n ≤ 75 and fresh dirs under runs/PF.
