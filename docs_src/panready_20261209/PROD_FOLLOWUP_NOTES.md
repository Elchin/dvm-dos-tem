# feat/hg-panarctic-ready: science baseline 1901–1930 and CMT20 parameter fix (2026-12-09)

Committed on top of `c1b43cf6` (VM calib-elchin, worktree `~/tem-dev/panarctic_ready/wt`). Not pushed. Production
`v5q-gpp-fleaf2` (`29f26b5d`) was not touched. No model code, `config/config.js`, layer-switch defaults, `fnloss` or
other CMT rows changed.

Files in this commit:
```
config/config_science_carbon.js   baseline_start 1940 -> 1901, baseline_end 1970 -> 1931 (2 lines)
parameters/cmt_calparbgc.txt      CMT20 block only: cmax row, cfall(0) leaf row
parameters/cmt_dimvegetation.txt  CMT20 block only: static_lai[0..11] rows
docs_src/panready_20261209/       these notes, figures, score table
docs_src/panready_20261208/PRODPREP_NOTES.md   baseline statement marked superseded
```

All numbers below come from the 75-year runs (`-p 10 -e 65`, fresh starts, last 10 eq years unless stated) made on
2026-12-09 in `~/tem-dev/panarctic_ready/prod_followup_20261209/runs/`, binary `cmt121420/bin/binHD` (md5 c6d84fe1).
`bins/binFW` (HEAD build with the Fireweed patch) is bit-identical on the Toolik check. No new runs were made for the
commit: the committed `parameters/` files are byte-identical (`cmp`) to the tested candidate copy `params/p_F5_K10L025CM02/`,
and the check runs `T06_sci1901_HD` and `C20EML_REPOAPPLIED` read `wt/parameters/` directly with the 1901/1931 baseline.

## A. Science config baseline: 1901–1930 spin-up climate

```
-    "baseline_start": 1940,  // SCIENCE override (repo config.js default: 1901)
-    "baseline_end": 1970,  // SCIENCE override (repo config.js default: 1931)
+    "baseline_start": 1901,  // SCIENCE = repo config.js default 1901 (Toolik-template 1940 override dropped, Elchin 2026-12-09)
+    "baseline_end": 1931,  // SCIENCE = repo config.js default 1931 (Toolik-template 1970 override dropped, Elchin 2026-12-09)
```

- `baseline_end` is **exclusive** in `Climate::avg_over` (src/Climate.cpp: `for (iy = start_idx; iy < end_idx; ++iy)`,
  window length `end_yr - start_yr`). The spin-up climate is therefore the mean of **1901 through 1930** (30 years).
  This is the same as the repo default in `config/config.js`.
- Elchin's decision (2026-12-09): pan-Arctic runs all use the 1901–30 spin. The 1940–1970 values were inherited from the
  Toolik calibration template and are dropped.
- Accepted caveat: a historic climate record that starts after 1901 cannot use this config unchanged (the Gydan climate
  starts in 1940; both CMT20 runs on it exited with code 1). Elchin: this is OK. The production-type tile
  (ai_emulator MRI-ESM2-0), EML and Toolik inputs all start in 1901.
- Nothing else in the file changed: `layer_n_remap_fix` 1, `layer_bookkeep_fix` 1, `hg_tracer` 0, `thermal_solver` 1,
  `moss_tc_scheme` 2 / `moss_water_scheme` 1 and `n_safetynet_conserve` 1 are unchanged.

Check: Toolik CMT06, science config, fresh pr10+eq65 (`T06_sci1901_HD`, `T06_sci1901_FW`, exit 0, bit-identical to each
other), compared with the earlier 1940–1970 science run (`runs/SLF/T06L`, same binary):

| Toolik CMT06 (last 10 eq yr) | 1940–1970 | 1901–1931 |
|---|---|---|
| NPP | 164.2 | 180.2 |
| GPP | 378.8 | 415.2 |
| VEGC | 258 | 272 |
| AVLN | 0.39 | 0.35 |
| SOC change over 65 yr | +309 | +149 |
| soil N change over 65 yr | +39.6 | +40.8 |
| ALD | 5.52 | 5.52 |
| safety-net events | 125 | 123 |

![Toolik CMT06, 1901–1931 vs 1940–1970 baseline](figures/pf_fig6_t06_baseline.png)

## B. CMT20 (EML Shrub Tundra): NPP and vascular LAI fix

**Diagnosis** (src/Vegetation_Bgc.cpp, src/Vegetation.cpp, PFT-resolved runs). Three inherited problems; no single fix
was enough:
1. **cmax.** GPP scales with cmax (ffoliage is about 1 for CMT20). The CMT20 cmax values (Joy's 2017 calibration, commit
   2ad2b83f, identical in every ref on the VM including production) are 10–30x the sibling CMT21. Feather moss cmax 510
   vs 64 for CMT21 OMoss and 124 for CMT06.
2. **Leaf litterfall.** cfall(0) leaf is 1e-5 for Betnan, Carex and Ericoid, so leaves never fall; Betnan keeps its
   initial leaf C (LAI 5.6) for all 65 years whatever cmax is.
3. **Leaf-C cap.** `maxleafc = max(static_lai) · ffoliage / sla`; static_lai peaks of 2.0 per shrub PFT and 2.5 for
   Rubcha allow a vascular LAI of about 8.5.

Screen: cmax alone (K10, K20) leaves vascular LAI at about 10; static_lai alone (L03) leaves NPP at about 1,790; cfall
without the cap (F1) gives vascular LAI 2.6. Only all three together (candidate F5) bring both down.

**Fix (F5), CMT20 rows only:**

| parameter | before | after | reason |
|---|---|---|---|
| cmax Betnan / Carex / Ericoid / Rubcha | 2470 / 300 / 1710 / 285 | 247 / 30 / 171 / 28.5 | vascular x0.1; keeps CMT20 above CMT21 |
| cmax Feather | 510 | 102 | x0.2, close to CMT06 Feather (124) |
| cfall(0) leaf Betnan / Carex / Ericoid | 1e-5 / 1e-5 / 1e-5 | 0.083 / 0.083 / 0.028 | deciduous/annual leaves 0.083 per month (code comment in Vegetation_Bgc.cpp); Ericoid about a 3-year leaf life |
| static_lai[0..11] Betnan, Carex, Ericoid, Rubcha | peaks 2.0 / 2.0 / 2.0 / 2.5 | x0.25 (peaks 0.5 / 0.5 / 0.5 / 0.625) | caps maxleafc at a shrub-tundra vascular LAI |

nmax, initial vegetation C/N, the soil block, the moss/lichen static_lai and every other CMT are unchanged. Nothing was
copied from CMT21 (different PFTs).

**Before/after** (last 10 of 65 eq years; science config, 1901–1931 baseline; Gydan with 1940–1970 because its climate
starts in 1940). Full table in `data/score_table.md`.

| input | NPP | vascular NPP | vascular LAI mean / peak | stranded N | AVLN end (rooted) | SOC end | safety-net events |
|---|---|---|---|---|---|---|---|
| AI tile, 6 px, before | 1140–1496 | 977–1287 | 9.2–16.2 / 9.2–16.5 | 74–97 | 5–48 (4.9–28) | 24.1–25.9 k | 8 |
| AI tile, 6 px, after F5 | 189–241 | 108–136 | **0.33–0.64** / 0.46–0.81 | 0–37 | 40–66 (39) | 23.7–25.9 k | 0 |
| EML climate, before | 1771 | 1485 | 11.5 / 11.9 | 0 | 34 (16) | 37.5 k (rising, litter flood) | 0 |
| EML climate, after F5 | 313 | 179 | 1.09 / 1.32 | 0 | 56 (39) | 27.0 k (start 28.1 k) | 0 |
| Gydan (1940–70), before | 1019 | 879 | 14.0 / 14.3 | 81 | 15 (12) | 24.4 k | 1 |
| Gydan (1940–70), after F5 | 170 | 98 | 0.38 / 0.52 | 25 | 42 (39) | 23.3 k | 0 |
| native CMT21, EML | 165 | 130 | 1.43 / 1.89 | 0 | 36 (36) | 57.3 k | 15 |

Reference: MODIS vascular LAI for CMT20 cells is about 0.57 (annual mean of monthly values, ILAMB work notes). No
crashes, no negative pools (minimum pool 0). `C20EML_REPOAPPLIED` (reads `wt/parameters/` directly) is bit-identical
to the scratch-copy F5 run on all 175 variables in 39 output files.

![CMT20 before/after on the tile, EML and Gydan](figures/pf_fig1_cmt20_before_after.png)

![CMT20 NPP, vascular LAI and AVLN over time](figures/pf_fig3_cmt20_timeseries.png)

**Remaining caveats (not fixed by this commit)**
- This is a correction of clearly wrong parameters, not a calibration; there is no calibrated CMT20 site, and these
  are 75-year runs, not equilibrium.
- Stranded N is lower but not gone on the 4 shallow-ALD tile pixels: 31–37 g N/m², down from 74–97 (gone on the 2
  deep-ALD pixels). This is the layer-bottom N problem, not a vegetation-parameter issue.
- Rooted AVLN settles near 39 g N/m² (native CMT21 36). `fnloss` is 0 in every CMT; it was not changed here.
- Humic C:N falls to 14–16 (start 28.1); watch it in a longer spin-up.
- CMT14 was not retuned (different problem: low NPP with available-N build-up). CMT12 is not shown ready.
- Wetland CMT32 spin-up past 75 years is designed but not run.

## Provenance
Box copy of the full work notes, scripts, scores and all six figures:
`/workspace/panarctic_ready/prod_followup_20261209/`; VM: `~/tem-dev/panarctic_ready/prod_followup_20261209/`
(also `runs/`, `params/`, `time/`). Run cost for the underlying experiments: 36 model runs, about 0.36 core-hours.
