# Reading A start C:N: all-CMT test (2026-12-08)

Elchin asked at 15:06 ET: "Could you please test it across all cmts and confirm it works as expected?" Here "it" is the reading-A start C:N parameter copy.
- Branch feat/hg-panarctic-ready (based on 9efc24d7), binary binPR1.
- Local only. Repo `parameters/` unchanged. No defaults changed. Hg off. No RI. No f_conn.
- Every run is a fresh pr10 + eq65 (75 yr): no restarts, ≤4 processes, fresh output directories. **65 eq years is not equilibrium.** Nothing here says the equilibrium C:N is fixed.

## Verdict
1. **Parameter level: works as expected for all 39 CMTs.**
   - Only CMT06/55/31/61 differ between the repo file and the copy (`initsoln` only).
   - Each changed value equals that CMT's own pre-99cb5928 C:N: 06/55 84.22 → 24.56, 31/61 56.26 → 22.81.
   - CMT00 stays at 43.54 and CMT32 at 38.05 (watch item). The other 33 are unchanged.
2. **Initialization: works as expected for every CMT that runs** (38 of 39). In all 108 completed runs the year-0 C:N is uniform and equals the parameter value within 0.5 %.
3. **Dynamics with the default legacy layer N remap: not as expected for CMT06 and CMT55 on the deep-carbon Toolik template.**
   - A release spike of +771 g N m-2 in one year (eq yr 11) leaves 727 g N m-2 of unrooted AVLN.
   - The unscaled pair does not spike, but strands 420 g N m-2 of organic N on near-zero C.
   - CMT31/61 are fine in both templates.
   - **With the existing `layer_n_remap_fix 1` + `layer_bookkeep_fix 1`, all four changed CMTs behave as expected in both templates**: no spike, no stranded N, and CMT06 AVLN 0.41.
4. **The stranded deep N is a legacy-remap problem across many CMTs, not caused by reading A.**
   - 10 unchanged CMTs strand 89-520 g N m-2 with defaults on the Toolik template: 01, 04, 12, 20, 32, 44, 50, 69, 71, plus 75 on the dedupTEST copy (see 5), in both templates.
   - Their parameters are identical in the repo file and the copy, so reading A has no effect on them.
   - The layer fixes remove it, except for a residual 66 g in CMT12 and 87 g in CMT20 in the bottom 5 m layer.
5. **New blocker, independent of reading A: CMT75, 92 and 93 cannot run with this branch's parameter files.**
   - The run stops with `FATAL: expected 18 or 35 or 41 lines of data, found 59 (cmt_calparbgc.txt, community 75/92/93)`.
   - `cmt_calparbgc.txt` and `cmt_bgcvegetation.txt` each hold **two blocks** for CMT75, 92 and 93: a newer "Bonanza Creek / imnavait calibration" block and an older one.
   - It happens on the Hg line (4cc7585f, fedb4c3a, 85ebb030), but not in production 29f26b5d, upstream bc66555a or WIEMIP4 144ed082.
   - A pan-Arctic run with these CMTs would fail.
   - To test the start C:N only, I made a **TEST copy** (`params_..._readingA_dedupTEST`) that keeps the first (newer) block. I did not choose which calibration is correct.
6. CMT00 (bare ground) gives "Problem with initial parameter files" and the cell fails. It is not a vegetated cohort; this is expected and unrelated to reading A.

**Summary for Elchin:** reading A restores the intended start in every CMT it touches and leaves all the others exactly as before. It only meets "no large stranded or released deep N pool" when paired with `layer_n_remap_fix 1` + `layer_bookkeep_fix 1`. Under the defaults, CMT06/55 on a deep-carbon column release about 770 g N m-2. Whether to pair the two is for Elchin and Calibration-expert to decide; no defaults were changed. The CMT75/92/93 duplicate blocks need to be resolved before any pan-Arctic run.

## Setup
- **Templates.** CMT06 is the only native site.
  - **T (Toolik)**: hg_t2/sites2/NL_P01_S. Upland, deep_carbon 1, thermal_solver 1, Toolik inputs. Every CMT was run here; CMT06 is native, the rest are **forced-CMT tests** (`--force-cmt`).
  - **W (bog W5b)**: wet-work/cmt31_nup template. wetland on, deep_carbon 0. The 8 wetland-list CMTs (06, 31, 32, 55, 61, 75, 92, 93) were also run here, all forced.
  - Forced-CMT runs are not calibrated site runs. The climate, soils and wetland settings are not each CMT's own.
- **Pairs and fixes.** The changed CMTs (06/31/55/61) also ran with the unscaled copy as a pair. Every completed CMT was then rerun with `layer_n_remap_fix 1` + `layer_bookkeep_fix 1` as a config override; the repo defaults are unchanged.
- **Run count.** 118 runs in total: 55 default + 48 layer-fix + 12 on the dedupTEST copy + 3 retries.
  - Three layer-fix runs (T32A_LF, W31A_LF, W32A_LF) hit a NetCDF "HDF error" while writing output at the end of eq, after all 65 years had run. Disk had 1.7 TB free. Fresh reruns (`*_R2_LF`) completed and are the ones scored; the first attempts are kept.
  - 108 runs completed and were scored. 7 starts could not run: T00A, and T/W 75, 92, 93 on the repo copy.
- **VM time:** 118 runs, 2420 CPU-s ≈ **0.67 core-h** (`time/AC_*.time`), plus about 1 min of analysis.
- **Metrics.** The same `score()` as item 1 (an_item1.py). New metrics:
  - max one-year rise in column AVLN; "release spike" means more than 50 g N m-2
  - organic N in layers with C:N < 5 in the last year; "stranded" means more than 50 g N m-2
- **Identical pairs.** CMT06 and CMT55 have identical parameter blocks in all 8 files, so their runs are identical. CMT31 and CMT61 differ only in envcanopy, and their results are identical to 3 significant figures.

## Per-CMT summary (data/allcmt_summary.md)
| CMT | changed | template | year-0 C:N (A) = param | default A | default U | layer fixes A | layer fixes U | AVLN end A default / fixes | NPP last10 A default | note |
|---|---|---|---|---|---|---|---|---|---|---|
| 00 | no | Toolik | - | crash/not run | - | - | - | - | - | bare ground: 'Problem with initial parameter files', not a vegetated cohort; forced-CMT test |
| 01 | no | Toolik | 21.39 yes | stranded 395 | - | ok | - | 4.19 / 3.22 | 94.2 | forced-CMT test |
| 02 | no | Toolik | 23.46 yes | ok | - | ok | - | 2.8 / 2.95 | 185 | forced-CMT test |
| 03 | no | Toolik | 28.42 yes | ok | - | ok | - | 37.3 / 2.08 | 251 | forced-CMT test |
| 04 | no | Toolik | 24.53 yes | stranded 520 | - | ok | - | 45.8 / 38.6 | 244 | forced-CMT test |
| 05 | no | Toolik | 24.41 yes | ok | - | ok | - | 34.8 / 34.8 | 79.1 | forced-CMT test |
| 06 | **yes** | Toolik | 24.56 yes | SPIKE+stranded 672 | stranded 420 | ok | ok | 728 / 0.41 | 173 | native Toolik site |
| 06 | **yes** | bog W5b | 24.56 yes | stranded 1913 | stranded 274 | ok | ok | 0.00338 / 0.0108 | 5.25 | forced-CMT test; veg collapse in this template |
| 07 | no | Toolik | 24.75 yes | ok | - | ok | - | 42.7 / 42.7 | 54.2 | forced-CMT test |
| 12 | no | Toolik | 16.37 yes | stranded 511 | - | stranded 66 | - | 19.1 / 1.64 | 638 | forced-CMT test |
| 13 | no | Toolik | 26.19 yes | ok | - | ok | - | 36.3 / 33.5 | 165 | forced-CMT test |
| 14 | no | Toolik | 19.47 yes | ok | - | ok | - | 348 / 333 | 127 | forced-CMT test |
| 15 | no | Toolik | 25.10 yes | ok | - | ok | - | 41.7 / 41.7 | 191 | forced-CMT test |
| 20 | no | Toolik | 28.10 yes | stranded 491 | - | stranded 87 | - | 142 / 17.3 | 1.21e+03 | forced-CMT test |
| 21 | no | Toolik | 30.32 yes | ok | - | ok | - | 38.4 / 38.5 | 87.4 | forced-CMT test |
| 31 | **yes** | Toolik | 22.81 yes | ok | ok | ok | ok | 0.393 / 0.392 | 93 | forced-CMT test |
| 31 | **yes** | bog W5b | 22.81 yes | ok | ok | ok | ok | 0.478 / 0.432 | 104 | forced-CMT test; LF run retried after transient NetCDF write error |
| 32 | no | Toolik | 38.05 yes | stranded 192 | - | ok | - | 0.327 / 0.361 | 177 | forced-CMT test; LF run retried after transient NetCDF write error |
| 32 | no | bog W5b | 38.05 yes | ok | - | ok | - | 0.0762 / 0.0491 | 66.9 | forced-CMT test; LF run retried after transient NetCDF write error |
| 44 | no | Toolik | 24.53 yes | stranded 225 | - | ok | - | 39.8 / 36.2 | 156 | forced-CMT test |
| 50 | no | Toolik | 26.63 yes | stranded 282 | - | ok | - | 37.4 / 49.1 | 112 | forced-CMT test |
| 51 | no | Toolik | 20.00 yes | ok | - | ok | - | 35.3 / 34.9 | 133 | forced-CMT test |
| 52 | no | Toolik | 13.02 yes | ok | - | ok | - | 8.31 / 8.31 | 26.6 | forced-CMT test |
| 55 | **yes** | Toolik | 24.56 yes | SPIKE+stranded 672 | stranded 420 | ok | ok | 728 / 0.41 | 173 | forced-CMT test |
| 55 | **yes** | bog W5b | 24.56 yes | stranded 1913 | stranded 274 | ok | ok | 0.00338 / 0.0108 | 5.25 | forced-CMT test; veg collapse in this template |
| 56 | no | Toolik | 20.61 yes | ok | - | ok | - | 8.6 / 9.49 | 71.7 | forced-CMT test |
| 57 | no | Toolik | 26.72 yes | ok | - | ok | - | 0.655 / 0.655 | 73.6 | forced-CMT test |
| 60 | no | Toolik | 27.37 yes | ok | - | ok | - | 33.2 / 34.2 | 104 | forced-CMT test |
| 61 | **yes** | Toolik | 22.81 yes | ok | ok | ok | ok | 0.393 / 0.392 | 93 | forced-CMT test |
| 61 | **yes** | bog W5b | 22.81 yes | ok | ok | ok | ok | 0.478 / 0.432 | 104 | forced-CMT test |
| 65 | no | Toolik | 13.90 yes | ok | - | ok | - | 63.4 / 63.4 | 104 | forced-CMT test |
| 66 | no | Toolik | 27.05 yes | ok | - | ok | - | 54.3 / 44.7 | 179 | forced-CMT test |
| 67 | no | Toolik | 28.93 yes | ok | - | ok | - | 21.9 / 17.8 | 204 | forced-CMT test |
| 69 | no | Toolik | 29.12 yes | stranded 120 | - | ok | - | 53.4 / 42.4 | 145 | forced-CMT test |
| 70 | no | Toolik | 16.51 yes | ok | - | ok | - | 33.9 / 33.9 | 91.4 | forced-CMT test |
| 71 | no | Toolik | 23.69 yes | stranded 89 | - | ok | - | 68 / 29.5 | 7.44 | forced-CMT test; veg collapse in this template |
| 73 | no | Toolik | 14.60 yes | ok | - | ok | - | 31.8 / 30.8 | 136 | forced-CMT test |
| 74 | no | Toolik | 24.35 yes | ok | - | ok | - | 64.1 / 64.1 | 282 | forced-CMT test |
| 75 | no | Toolik | 20.26 yes | stranded 517 | - | ok | - | 2.2 / 3.33 | 33.8 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test |
| 75 | no | bog W5b | 20.26 yes | stranded 237 | - | ok | - | 0.00764 / 0.0117 | 4.38 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test; veg collapse in this template |
| 76 | no | Toolik | 23.87 yes | ok | - | ok | - | 20.2 / 19.1 | 139 | forced-CMT test |
| 82 | no | Toolik | 20.25 yes | ok | - | ok | - | 1.89 / 1.89 | 110 | forced-CMT test |
| 90 | no | Toolik | 14.72 yes | ok | - | ok | - | 31.9 / 31.9 | 78.2 | forced-CMT test |
| 92 | no | Toolik | 21.81 yes | ok | - | ok | - | 30.3 / 30.6 | 34.1 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test |
| 92 | no | bog W5b | 21.81 yes | ok | - | ok | - | 0.107 / 0.118 | 32.4 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test |
| 93 | no | Toolik | 29.17 yes | ok | - | ok | - | 32.8 / 33 | 8.09 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test; veg collapse in this template |
| 93 | no | bog W5b | 29.17 yes | ok | - | ok | - | 0.00323 / 0.00137 | 3.63 | repo calparbgc/bgcvegetation FATAL (duplicate CMT block); run on dedupTEST copy; forced-CMT test; veg collapse in this template |

The full per-run table is in data/allcmt_table.md: AVLN total and unrooted, humic and first-mineral C:N (diagnostics only), NPP and safety-net counts. The parameter table is data/allcmt_params_table.md. Item-1 numbers are reproduced (T06A/T06U, W31A/W31U).

![fig1](figures/allcmt_fig1_start_cn.png)
![fig2](figures/allcmt_fig2_avln.png)
![fig3](figures/allcmt_fig3_stranded_n.png)

## Caveats
- **Vegetation collapse (NPP < 10 g C m-2 yr-1 at the end) in some forced runs, in both arms.** Bog template: CMT06/55 (both U and A, with and without fixes), CMT75 and CMT93. Toolik template: CMT71 and CMT93. This shows template incompatibility, not a reading-A effect. For CMT06 on the bog template, the unscaled default run also has NPP ≤ 3 for eq years 2-40, recovering only near the end (last-10 mean 189), and the unscaled run with the layer fixes ends at NPP 4.
- **Gradual AVLN build-up with no spike** in several unchanged upland CMTs on the Toolik template: CMT14 348 g, CMT20 142 g, about 30-60 g in many others. It is present with and without the fixes and is independent of reading A. It probably reflects forcing these CMTs onto Toolik climate and soils.
- **Pre-99cb5928 values for CMT75 (17.95 → 20.26) and CMT92 (22.81 → 21.81)** differ from the current file because of later recalibration (efa2118a), not unscaled deep C. Both are inside 8-40, so they were left unchanged, as in the earlier check.
- **Thermal state not spun up.** The Toolik ALD reaches the 5 m column bottom in 75 fresh years, so all comparisons are paired, not absolute.

## Files
- `docs_src/panready_20261208/allcmt/` (this note, `data/`, `figures/`, `src/`).
- Run directories on calib-elchin: `~/tem-dev/panarctic_ready/runs/AC/`.
- Parameter copies: `params_merged_85ebb030_readingA/`, `params_merged_85ebb030_UNSCALED/`, `params_merged_85ebb030_readingA_dedupTEST/` (TEST only; diff in src/dedupTEST.diff).
