# TIPMIP spin fixes: LAI > 10, runaway snow, batch-110 front segfault

Branch tipmip-fixes-lai-snow-front, based on 2986ecf5 (TIPMIP production build). TEM-dev, 2026-12-16.
Decisions approved by Elchin: "Take care of all 4 questions. Yes to 2 and 3. And crash guard by default." Masking is the primary snow fix.

Every regression run below is on calib-elchin, under ~/tem-dev/tipmip_diag/runs_reg/. Each run is a full spin (-p 100 -e 2000 -s 200 -t 0) with fire on and the TIPMIP reburn parameters. The runs use 19 cells in total (n ≤ 75).

## 1. sla typo in CMT65 / CMT67 (parameter fix, committed)

**Cause.** In parameters/cmt_dimvegetation.txt, sla for PFT0 is 2.0200 m2/gC in both CMT65 and CMT67 (lines 1088 and 1174). Other CMTs use ~0.02 for the same PFT, so this is a factor-100 typo. In dynamic-LAI mode the model computes LAI = sla × leafC (Vegetation.cpp:245), which turns 30–40 g C m-2 of leaf C into an LAI of 60–80.

**Fix.** Set 2.0200 → 0.0202 for CMT65 and CMT67, PFT0 only.

**Result (MIROC b10, CMT65).** The base run on the VM reproduces the cluster restart LAI exactly (61.37 / 80.20 / 74.27).

| cell | LAI before | LAI after | PFT0 leaf C before → after (g m-2) |
|---|---|---|---|
| 52.25N 103.25W | 61.4 | 3.62 | 30 → 166 |
| 52.25N 102.75W | 80.2 | 3.57 | 40 → 164 |
| 52.25N 102.25W | 74.3 | 3.58 | 37 → 164 |

CMT67 (MIROC b62, 61.25N 23.25E / 28.75E) had no LAI > 10 cells. Before the fix, its leaf C was stuck at ~1 g m-2, because maxleafc = laimax·ffoliage/sla collapses when sla is 100× too large. After the fix, LAI goes from 5.5/5.3 to 4.9/4.5 and leaf C goes from 1 to 121/112 g m-2.

**Other sla values flagged, not changed:**
- 0.3546 for CMT06 PFT3, CMT55 PFT3 and CMT93 PFT2 (forbs). These are probably 0.03546; CMT06 and CMT55 are part of the recalibration.
- CMT69 PFT1 at 0.0609 and PFT5 at 0.0865 are borderline.

**Finding only (not changed):** CMT65 cfall(0) = 0.001729 per month (CMT67: 0.003735). This leaf turnover is very low and should be reviewed during recalibration.

## 2. Moss / Rm>GPP leaf-C cap: nonvasc_leafc_cap (code default 0, set to 1 in the TIPMIP config)

**Cause.** Vegetation_Bgc::delta() caps leaf growth at dleafc = maxleafc·fleaf − leafC, but only in the normal positive-NPP branch (line 467). Two paths are not capped:
- (a) The moss/lichen branch, where stems and roots get no allocation. All remaining C_avail goes to leaves (lines 497-500).
- (b) The Rm > GPP branch (lines 434-456).

**Fix.** With the switch on:
- (a) is skipped.
- In (b), the leaf innpp is clipped to dleafc using the new helper Vegetation_Bgc::capLeafNpp, and rg is recomputed.

Because ingpp = innpp + rm + rg, GPP is down-regulated and carbon still closes. With the switch at 0 (default) the code is bit-identical to 2986ecf5 (see section 5).

**Result (UKESM b53 CMT01, 60.25N).** The cap holds moss LAI at the parameterised maximum. CMT01 moss static_lai = 9.71, so the moss PFT stays at about 9.6.

| cell | LAI sum off → on | moss leaf C off → on (g m-2) | VEGC off → on |
|---|---|---|---|
| 35.25E | 3.5 → 5.5 | 123 → 192 | 158 → 260 |
| 42.25E | 14.8 → 9.3 | 505 → 329 | 1120 → 458 |
| 49.75E | 15.2 → 10.5 | 491 → 356 | 1013 → 616 |
| 58.75E | 14.4 → 10.9 | 485 → 357 | 916 → 759 |

The 35.25E cell rose because its trajectory differs once the cap is on; it is still well under the cap. An LAI sum of about 10 remains in the other cells because CMT01 moss static_lai is 9.71 with klai 0.1. That is a calibration question for CMT01, not something the code can fix.

**Carbon closure (yearly, eq + sp, all 4 cells, both runs):**
- Vegetation: ΔVEGC − (NPP − LFVC − LFNVC) has a median of 2–8e-5 and a p95 below 3e-4 g C m-2 yr-1. These values are the same with the cap off and on.
- Ecosystem: Δ(VEGC+SOC+DEADC+DWDC) − (NPP − RHSOM − RHDWD − DOCLOST) has a median of about 1e-3 g C m-2 yr-1 with the cap both off and on; fire years are included and the burn fluxes are not in the output.

The unit test checks the capLeafNpp identity: innpp_capped·(1+frg) ≤ C_avail.

## 3. Runaway snow: glacier mask (primary fix); swe_cap_mm kept as a default-off option

**Cause.** Snow is removed only by melt (snow-layer T > 0) and by sublimation (Snow_Env::updateDailyM). There is no firn or ice-discharge term, and Ground divide keeps at most about 5 layers (Ground.cpp:1070). On perennially cold, snow-covered cells, SWE therefore grows without bound. UKESM b180 cell 76.75N 78.25W reaches 214,678 mm at the end of sp, matching the cluster exactly.

**Primary fix: drop glaciated and perennial-snow cells from the run-mask.** A cell is dropped (glacier = 1) if any of the following holds in either ESM:
- (i) HPC-bot's RGI7 / Natural-Earth glacier fraction ≥ 0.10. This is the existing /workspace/tipmip_glacier mask, 630 cells.
- (ii) Spin-restart vegetation C < 10 g m-2 AND the climatological warmest-month tair from the spin climate is < 2 °C.
- (iii) Spin-restart SWE > 1000 mm, i.e. runaway or perennial snow.

The drop list is the union over both ESMs, so the two ESMs keep the same domain.

| | MIROC | UKESM |
|---|---|---|
| domain cells | 16,024 | 16,024 |
| RGI7/NE ≥ 0.10 | 630 | 630 |
| vegC≈0 & Twarm<2 °C | 159 | 522 |
| restart SWE > 1000 mm | 1 | 24 |
| climate/state cells not in RGI/NE | 71 | 307 |
| dropped if masked per ESM only | 701 | 937 |
| **final drop (union, both ESMs)** | **957** | **957** |
| remaining | 15,067 | 15,067 |

The mask adds 327 cells beyond HPC-bot's RGI/NE mask, mostly CMT57 (225) and CMT90 (66) polar-desert / ice cells. The rest are 22 CMT73 cells and a few CMT06/07/20.

**Outputs** (in ~/tem-dev/tipmip_diag/glacier_mask/ on calib-elchin):
- glacier_mask_tipmip_05deg.nc: on the 0.5° grid of glacier_mask_05deg.nc. Contains run (1 = keep), glacier (1 = drop) and twarm_<ESM>.
- glacier_mask_cells.csv: every domain cell with every criterion.
- glacier_drop_list.csv
- build_glacier_mask.py

**swe_cap_mm** (Ground::capSnowSWE, default 0 = off) is kept as an option. It removes SWE above the cap, taking from the bottom layer first and leaving 1 cm per layer. The removed mass is reported as snow_icedisch (column added to water_daily.csv when the cap is on). On b180 with swe_cap_mm = 2000, the annual-mean SWE plateaus at about 1970 mm in eq and ends sp at 855 mm. Without the cap it grows to 272,000 mm.

## 4. Batch-110 segfault: front_null_guard (DEFAULT ON)

**Cause.** Soil_Env calls setFstLstFrontLayers (Ground.cpp:759), which looks for the soil layers that contain the first and last fronts. A front lying exactly on a layer boundary belongs to neither layer. This happens because two places use inconsistent tests:
- Stefan updateLayerFrozenState uses 0 < dz ≤ layer dz.
- Ground.cpp:2182 uses ≥ / ≤.

Floating-point rounding adds to the problem. Thickness-change front shifts (Ground.cpp:2147) bypass Stefan's 0.9999·dz rule (Stefan.cpp:315/494). In the x=80 case the front sat at 4.311497 m on the layer 20/21 boundary, so fstfntl stayed NULL and was dereferenced at TemperatureUpdator.cpp:227.

**Fix.**
- When the guard is on and fstfntl is NULL, Ground::snapBoundaryFronts (tol 1e-4 m) moves a boundary front to 0.9999·dz of the upper layer, or to 0.0001·dz of the top soil layer. Fronts already owned by an unfrozen-flag layer are not touched.
- If no front layer exists even after the snap, TemperatureUpdator falls back to processColumnNofront instead of dereferencing NULL.
- Counts are printed to stderr as "front_null_guard summary: ..." only when they are > 0.
- front_null_guard: 0 in model_settings restores the legacy path.

**Verification.**
- Cluster (HPC-bot): x=80 crashes with guard 0 and completes with guard 1. The snap path fired and the fallback never did. x79 and x81 are bit-identical.
- VM, normal cells (section 5): bit-identical, and no guard summary printed.

## 5. Regression and unit tests

- Unit tests (doctest, tests/unit/test_tipmip_diag.cpp plus the existing suite): 608/608 test cases pass. The 8 failed assertions are pre-existing expected failures.
- **A. Bit-identity**, UKESM b110 normal cells (65.75N; 18.25E, 28.25E, 52.75E, 53.75E, 63.25E). The three runs below were compared variable by variable on restart-pr/eq/sp and **are identical**; the guard summary was never printed.
  - base 2986ecf5 binary
  - branch binary with defaults (guard on, cap off, swe cap off)
  - branch binary with guard 0
- **B. Moss cap:** see section 2. LAI is lower in 3 of 4 cells and carbon closes.
- **C. sla fix:** see section 1. CMT65 LAI goes from 61–80 to about 3.6 after a full spin.
- **D. SWE cap:** see section 3.

## 6. Figures

![LAI before/after](figures/tipmip_lai_snow_front/lai_by_cmt_before_after.png)
![SWE capped vs uncapped](figures/tipmip_lai_snow_front/swe_trajectory_capped_vs_uncapped.png)
![Glacier mask](figures/tipmip_lai_snow_front/glacier_mask_map.png)
![Moss leaf C](figures/tipmip_lai_snow_front/moss_leafc_before_after.png)

## 7. How to use for the TIPMIP respin

- config/tipmip/config.tipmip_fixes.js is a template copied from cell x080, with nonvasc_leafc_cap 1, front_null_guard 1 and swe_cap_mm 0. Use it with the sla-fixed parameters on this branch.
- Apply the glacier run-mask.
- Respin lists: the CSVs listed in section 8.

## 8. Open issues

- **Batch 187 NaN soil T** (6 cells, the same in both ESMs: 82.25–82.75N, CMT57/90). In the restart:
  - vegetation C = 0,
  - a 0.5 mm shallow-organic layer,
  - rawc = NaN from that layer downward, then TSsoil NaN.

  With TSsoil NaN, the tsno ≤ 0 test (Ground.cpp:996) is false, so snow piles up in snwextramass (up to 36,046 mm). The likely cause is a 0/0 in soil-C handling for a zero-input, minimum-thickness organic layer. It is not caused by the climate inputs, which are NaN-free. The mask drops 5 of the 6. 82.75N 33.75W stays (glacier fraction 0.076, Twarm > 2 °C). UKESM b172 (73.75N 54.25E) has a NaN deeper in the column. Both cells need a code look before they are respun.
- **CMT01 moss static_lai of 9.71** keeps LAI near 10 even with the cap. This is a calibration item.
- **Builds diverge numerically between the VM and the cluster**, so crash reproduction has to be done on the cluster.
