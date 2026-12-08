# Merge of latest upstream dvmdostem and the WIEMIP fire model into the Hg line (2026-12-08)

Branch `merge/hg-upstream-fire-20261208` (local on calib-elchin, worktree `~/tem-dev/hgmerge/wt`; **not pushed**).
Request (Elchin, 2026-12-08 1:58 PM ET): "check the most recent version of the original dvmdostem repo and fire
model, and incorporate them into this branch".

## 1. Target branch and why
- "This branch" = the Hg branch (request came right after "is the Hg branch ready to go pan-Arctic").
- Base: `feat/hg-t3` @ 4cc7585f (Hg line of record, T3K adopted, on the fork). The new branch was cut there; feat/hg-t3
  itself was not moved.
- Then fast-forwarded to local `feat/hg-fconn` @ fedb4c3a (5 commits on top of feat/hg-t3; feat/hg-fconn not moved):
  - abbeb3ea: f_conn switch code `hg_t2_fconn_trait` (Hg only: HgTracer.h, Cohort.cpp, Runner.cpp, 3 output_spec rows,
    4 unit tests). Default off; bitwise T3K when off (WORK_NOTES_hg_t2 28.3). **f_conn is not adopted** (hg_fconn_b 0).
  - c9c7ff17, 158f2234, df6d2a0e, fedb4c3a: docs only (WORK_NOTES_hg_t2 30, 32, 33, 34; fconn_fit data; figs 53-61).
  - No N-cycle switches, no N-ri candidate code (that lives on feat/n-ri-candidate and is not merged).
- `feat/hg-t2` (75fccfb1) is an ancestor line of feat/hg-t3 and was not used separately.

## 2. Latest upstream (uaf-arctic-eco-modeling/dvm-dos-tem)
- Default branch `master` @ c0fa75cb (2026-10-13, PR #847). Already contained in feat/hg-t3 (0 new commits).
- Development branch `develop` @ **bc66555a (2026-12-04 1:23 PM ET, PR #872 pyddt_crs_id)**, fetched today into
  `~/tem-dev/dvm-dos-tem` (remote-tracking ref moved 051927a8 -> bc66555a). 11 commits new vs the Hg line: PRs #868, #869,
  #872 (Ruth Rutter), pyddt only (util/netcdf.py, util/output.py, pyddt-netcdf CLI, compare_output_sets, sphinx docs).
  No C++, parameters/, config or restart-layout change. Develop up to c7a9fb27 was already in the line (merge 27c723f4,
  2026-11-21). Merge commit 701e1109, no conflicts.
- Latest tag still v0.8.4 (2026-10-08). Other upstream branches (RTS, cmt_change) are not "the latest version" and were
  not merged (they remain in the sync_check report as manual merges).

## 3. Fire model: source and choice
- "Fire model" in this project = Joshua Rady's process-based wildfire, Reburn (upstream discussion #789; Fireweed and
  Burnup external libraries). History: merge plan 2.1-2.3 and the Reburn notes treat `rady/Reburn` as the fire model.
- `rady/Reburn` @ ce80b344 (2026-08-10) is **already in feat/hg-t3** (0 new commits).
- Newer fire work on the same fork: `rady/WIEMIP4` @ **144ed082 (2026-09-28 5:35 PM ET)** = Reburn + 48 commits
  (43 Rady; WIEMIP, WIEMIP2 (chujin, TR->SC restart continuity), WIEMIP3, WIEMIP_Fatal all contained). Fireweed message
  routing into the TEM logger, fatal fire errors as exceptions (stop the cell, not the run), fuel-model checks
  (live woody check fixed), GFProfile layer counting, VPD clamp, null-layer guards, litterfall C:N and thin-layer guards.
  This is the branch Rady made for the WIEMIP runs, so it is the fire model incorporated here.
- Alternatives considered: `rady/fix/soil-null-guards-netcdf-fire` (e5f4797b, 2026-08-30, Elchin): its Ground.h,
  Soil_Env.cpp and TEMUtilityFunctions.cpp are identical in WIEMIP4; its remaining FW_Interface/Ground/WildFire edits are
  covered differently by WIEMIP4; not merged separately. `rady/WIEMIP`, `WIEMIP2`, `WIEMIP3`, `WIEMIP_Fatal`: all in
  WIEMIP4. Upstream `post-fire-avln-fix` (2024), `new-fire-input-validation-tools` (2022), PR #662 (2024): old side
  branches, not the fire model; not merged.
- External libraries: `scripts/get_external.sh` pins bumped Fireweed 31051b0 -> **a3391c0** (main, 2026-09-26,
  "Update Msg calls to pointer") and Burnup 6d56e29 -> **cd48660** (main). WIEMIP4 needs them (`Msg` is a pointer).
  The Fireweed Input_Files are identical between the two pins.

## 4. Conflicts (merge of rady/WIEMIP4) and resolution
| file | hunk | resolution |
|---|---|---|
| Ground.cpp | litter-seeded fibric layer thickness | ours (layer_bookkeep_fix newc) + WIEMIP floor `MIN_VIABLE_SHLW_THICK`, gated (sec. 5) |
| Ground.cpp | combineTwoSoilLayersL2U avln `=+` typo | ours: `layer_n_remap_fix` switch (1 = WIEMIP's `+=`), legacy default kept; CH4 line kept |
| Ground.cpp | new functions | union (RTS/excess-ice functions + WIEMIP getTopOrganicLayer) |
| Soil_Bgc.cpp | netnmin rescale 0/0 guard | ours: `rescaleNetNmin` already skips totnetnmin == 0 for every guard value (same as WIEMIP) |
| Soil_Env.cpp | updateDailySM domain top layer | WIEMIP (top organic, else mineral, else return): equals ours whenever ours does not crash |
| Soil_Env.cpp | Richards call moss guard | WIEMIP (NULL-safe moss check), identical when moss exists |
| Soil_Env.cpp | moss water matching | ours (moss_water_scheme gate, fstsoill) |
| Vegetation.cpp | `l.front()` | ours (`(void)l.front()`, C++20 nodiscard; no-op either way) |
| WildFire.cpp | should_ignite tr-run check | same fix on both sides; kept ours (comment) |
Auto-merged: Cohort.cpp, FW_Interface.cpp, GFProfile.cpp, Ground.h, Soil_Bgc.cpp, TEMUtilityFunctions.cpp,
Vegetation_Bgc.cpp, WildFire.cpp; new FireweedToTEMLogger.h/.cpp. **No Hg file conflicted** (HgTracer, Hg code in
Cohort/Runner untouched by WIEMIP4).

Build fixes (WIEMIP4 builds with Rady's local makefile, not the repo one): added `FireweedToTEMLogger.o` to both object
lists in Makefile; `src/FireweedToTEMLogger.cpp` include path `./include/` -> `../include/`.

## 5. Gating of WIEMIP4 changes that act outside fire months (`fire_wiemip_fixes`)
First build (ungated, binHM md5 9f567b17): Hg-off prod 8-case identity **FAIL** on the 4 nfeed cases (nonfeed identical);
T3K TVC/HPC 140-179 variables differ (fire off). Cause: WIEMIP4 robustness changes that are not limited to fire months:
1. fibric layer thickness floor 0.5 mm (new litter-seeded layer, and getOslThickness5Carbon);
2. litterfall C:N only computed when layer litter C > 1e-3 g/m2 (was > 0);
3. `getKdyrly` C:N floored at 1;
4. restart read of prvltrfcnque: clear once and read 12 months (legacy clears inside the loop over 10);
5. restart sets `mthsdist = yrsdist*12` and `deadc0/deadn0` (WIEMIP2);
6. moss-layer fine-root fraction reset to 0.
Fork rule (new options default off; fire off must be bit-identical, merge plan 2.3 item 0) -> one switch,
`model_settings.fire_wiemip_fixes`: -1 (default) = same as `model_settings.fire`, 0 = pre-merge, 1 = on
(`temutil::wiemip_fire_fixes`, set in ModelData; FATAL outside -1..1). So **fire-off runs are bit-identical to the
pre-merge Hg line, and fire-on runs get Rady's full WIEMIP4 behaviour**. Not gated (identical when the layers exist; the
old code would dereference NULL): Soil_Env/Ground/FW_Interface null guards, getCarbonForDepthRange, NC_DOUBLE read.

## 6. Build and tests (binHMg md5 4dec3097, conda toolchain, make -j2)
| test | result |
|---|---|
| unit tests | 589/589 test cases pass; 8 failed assertions = the known xfail svp cases, same as binFC |
| Hg off, fire off, 8-case prod (S22/S21H, 20-yr spin + 75-yr main) vs binR runs `hg_t2/out/R0P_B` | **RESULT: PASS** (bitwise) |
| Hg T3K (FCA0 case dirs) TVC + HPC, spin000 + main, vs binFC runs `hg_t2/out/FCA0_*` | **0 differing variables** (371/386/364/386 vars) |
| fire smoke F1c / F1p / E1 (fire 1), gated binHMg vs ungated binHM | identical 2/2 stage folders each |
| fire smoke vs pre-merge binFC | differ (expected: WIEMIP4 fire model); figure 1 |

![fig1](figures_merge_20261208/merge_fig1_fire_smoke.png)
![fig2](figures_merge_20261208/merge_fig2_fireoff_gating.png)

Figure 1: classic fire (F1c FRI, E1 explicit) burns in the same months (main yr 15, 30, 45, 60) with somewhat larger soil
C combustion (main BURNSOIL2AIRC total 1771 vs 1532 g C/m2) and mean VEGC 39.8 vs 33.8 g C/m2.
**Process fire (F1p) no longer burns:** the fire is ignited each FRI month, but the log says "Igniting fire cannot dry
fuel. Surface fire failed to ignite." (main and spin-up; pre-merge burned 4 times in main). Probable cause: WIEMIP4 commit
90f32e0a corrects the live woody fuel check (`LiveHerbaceousPresent` -> `LiveWoodyPresent`), so live woody fuel now enters
the fuel bed of this TVC case (FM 123), so the fuel bed is wetter. This is not established; it was not tested on pure
WIEMIP4. **Open item before any process-fire WIEMIP run.** Classic fire (`fire_process_wildfire` false, fork default) works.
Figure 2: fire off, HPC_Warming_nfeed: ungated changes AVLN by up to 0.33 g N/m2, ALD by up to 0.13 m and VEGC by up to
30 g C/m2; gated it is bit-identical.

Compute: 3 run sets (10 + 6 + 13 runs, <= 4 processes, 99 + 106 + 152 s wall) + 2 short F1p debug runs (-n 17):
about 0.4 core-h. Runs in `~/tem-dev/hgmerge/{out,out2,fout,fout2,fdbg}`; scripts in `docs_src/merge_20261208/src`.
Regression cases and the Reburn smoke cases (`wet-work/rbsmoke/cs`) were read only (run_case.py copies them).

## 7. Defaults and status
- Hg: `hg_tracer`/`hg_t2`/`hg_t3` defaults unchanged (off); `hg_t2` not turned on; f_conn not adopted (`hg_fconn_b` 0);
  N-ri candidate not merged.
- Fire: `model_settings.fire` 0, `fire_process_wildfire` false, `fire_wiemip_fixes` -1 (follows fire).
- parameters/ untouched. Nothing pushed; production v5q-gpp-fleaf2 untouched; /workspace/dvm-dos-tem untouched.
- Pan-Arctic readiness: not decided here. Open: F1p no-burn (process fire), start C:N issue (separate),
  fire inputs for WIEMIP 0.5 deg.
