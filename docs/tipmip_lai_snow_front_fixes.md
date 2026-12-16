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
- (iv) NaN soil temperature in the spin restart (reason code nan_soilT), added 2026-12-16 at Elchin's request.

The drop list is the union over both ESMs, so the two ESMs keep the same domain.

| | MIROC | UKESM |
|---|---|---|
| domain cells | 16,024 | 16,024 |
| RGI7/NE ≥ 0.10 | 630 | 630 |
| vegC≈0 & Twarm<2 °C | 159 | 522 |
| restart SWE > 1000 mm | 1 | 24 |
| climate/state cells not in RGI/NE | 71 | 307 |
| dropped if masked per ESM only | 701 | 937 |
| NaN soil T in restart (nan_soilT) | 6 | 7 |
| **final drop (union, both ESMs)** | **959** | **959** |
| remaining | 15,065 | 15,065 |

The mask adds 329 cells beyond HPC-bot's RGI/NE mask: 327 from the climate/state criteria (mostly CMT57 (225) and CMT90 (66) polar-desert / ice cells, then 22 CMT73 cells and a few CMT06/07/20) and 2 from nan_soilT. The two nan_soilT additions are 82.75N 33.75W (batch 187, CMT90, both ESMs) and 73.75N 54.25E (batch 172, CMT90; NaN in UKESM only, masked in both). Every cell with a NaN soil temperature in either restart (7 cells) is now in the drop list. HPC-bot's three open entries (MIROC b187, UKESM b172, UKESM b187) are these two locations. There is no further CMT90 NaN cell in the domain.

**Outputs** (in ~/tem-dev/tipmip_diag/glacier_mask/ on calib-elchin):
- glacier_mask_tipmip_05deg.nc: on the 0.5° grid of glacier_mask_05deg.nc. Contains run (1 = keep), glacier (1 = drop) and twarm_<ESM>.
- glacier_mask_cells.csv: every domain cell with every criterion.
- glacier_drop_list.csv (reason codes: rgi_ne, swe>1000, vegc0&twarm<2, nan_soilT, other_esm; the previous versions are kept in _aside/glacier_mask_v1/)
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
![Forb sla (open item)](figures/tipmip_lai_snow_front/forb_sla_before_after.png)
![cfall before/after](figures/tipmip_lai_snow_front/cfall_before_after.png)

## 7. How to use for the TIPMIP respin

- **Config:** config/tipmip/config.tipmip_fixes.js is a template copied from cell x080, with nonvasc_leafc_cap 1 (this also caps the Rm>GPP branch), front_null_guard 1 and swe_cap_mm 0. Edit the cluster paths per batch.
- **Parameters:** run with a copy of parameters_tipmip_reburn that has the four parameter edits: CMT65 and CMT67 PFT0 sla 0.0202, CMT65 PFT0 cfall(0) 0.040 (Elchin 2026-12-16), CMT01 moss cfall(0) 0.0125. config/tipmip/apply_tipmip_param_fixes.py SRC DST makes this copy. Its cmt_dimvegetation.txt is byte-identical to HPC-bot's parameters_tipmip_laifix; its cmt_calparbgc.txt differs from it only in CMT65 cfall(0) (0.040 here, 0.064 there). The repo parameters/ dir differs from the TIPMIP run dir in cmt_firepar.txt, so use the script rather than parameters/ directly.
- **Mask:** apply glacier_mask_tipmip_05deg.nc (959 cells dropped).
- Respin lists: respin/respin_MIROC.csv and respin/respin_UKESM.csv (section 10).

## 8. Open issues

- **Batch 187 / 172 NaN soil T: masked (2026-12-16).** The 7 affected cells (82.25–82.75N, CMT57/90, plus 73.75N 54.25E) are all in the drop list. In the restart they have:
  - vegetation C = 0,
  - a 0.5 mm shallow-organic layer (layer 1),
  - rawc = NaN from that layer downward, then TSsoil NaN.

  With TSsoil NaN, the tsno ≤ 0 test (Ground.cpp:996) is false, so snow piles up in snwextramass (up to 36,046 mm). The likely cause is a 0/0 in soil-C handling for a zero-input, minimum-thickness organic layer. It is not caused by the climate inputs, which are NaN-free. The cause is not fixed in code; masking removes the cells from the TIPMIP domain only.
- **Early stage of the same signature, NOT masked:** UKESM 52.75N 73.25W (batch 12, CMT50) has a 0.5 mm layer 1 with NaN rawc/soma/sompr/somcr, but TSsoil is finite and vegC is 898 g m-2. It is fine in MIROC. It needs a look from Calibration-expert or Elchin.
- **CMT01 moss static_lai of 9.71** keeps LAI near 10 with the cap alone. With the cfall change in section 10 this is no longer visible in the regression cells (all LAI sums below 10). It remains a calibration item.
- **Forb sla 0.3546** (CMT06, CMT55, CMT93): open item for Elchin, see section 9. Not changed.
- **Builds diverge numerically between the VM and the cluster**, so crash reproduction has to be done on the cluster.

## 9. Review of the other suspicious sla values (2026-12-16, second commit; no parameter change)

Sources checked: the same PFT type in other CMTs, git history (git log -S / blame on parameters/cmt_dimvegetation.txt, including the 2014 upstream history), the production commit d72bf3c4, the upstream master in the repo (origin/master), the TIPMIP spin restarts (both ESMs), and literature-typical SLA. Unit conversion: m2/gC = (m2/kg dry mass) / (1000 × 0.45–0.5 gC/gDM), so 0.03546 m2/gC is about 16–18 m2/kg, a normal forb. These literature ranges (TRY / GLOPNET style) are from general knowledge and were not re-fetched.

| value | where | evidence | verdict |
|---|---|---|---|
| 0.3546 | CMT06 PFT3 (Forbs), CMT55 PFT3 (Forbs), CMT93 PFT2 (Herbs) | About 160–180 m2/kg, 4–10× the plausible forb range (10–40 m2/kg). Other forbs/herbs in the file are 0.0072–0.0203 (CMT04 0.012, CMT05 0.014, CMT32 0.0108, CMT12 0.0203); every other PFT in CMT06 is the placeholder 0.0072. History: the string 0.3546 comes from a 2014 uncalibrated 10-value list (a0927cdf, C. Tucker, 2014-05-23: 0.0320 0.1254 0.0126 0.1047 0.3546 ...); the 2015 re-calibration (387fde6c) replaced that list, but the CMT06 line kept 0.3546. CMT55 copies CMT06; CMT93 was created 12/13/25 as a copy ("might need to update"). Upstream master and production d72bf3c4 have the same values. | **Implausible, probably a legacy value. Not a provable decimal typo, and the intended value is unknown.** Not changed (production CMT06/55 are in recalibration). |
| 0.0609 | CMT69 PFT1 (DecidTree) | BOREAS set (c4de9baa, H. Genet 2025-09-27). About 30 m2/kg: the upper end of deciduous broadleaf, 3× the file's other deciduous trees (0.0185). A decimal shift (0.00609) would be implausibly low for a deciduous tree, lower than the evergreen (0.00356). Restarts, 1362 cells per ESM: PFT1 LAI 0.03–0.18, leaf C 0.5–2.9 g m-2, total LAI 0.4–4.9. | **Rejected as typo.** Keep. |
| 0.0865 | CMT69 PFT5 (Lichen) | Same BOREAS set. About 43 m2/kg: high but not impossible for lichen thalli. Other lichens in the file are 0.0072–0.048. Restarts: LAI 0.11–0.25, leaf C 1.2–2.8 g m-2. | **Rejected as typo.** Keep (borderline high; small LAI). |

### Forb sla 0.3546 -> 0.03546: regression result, an open item for Elchin (NOT applied)

I ran the correction as a test only: MIROC b34 (CMT06, 3 cells) and b16 (CMT55, 3 cells), full spin, branch binary, sla-fixed CMT65/67 parameters, forb sla 0.3546 versus 0.03546.

| cell | forb LAI | forb leaf C (g m-2) | cell VEGC (g m-2) |
|---|---|---|---|
| CMT06 x=92 | 0.315 → 0.019 | 0.40 → 0.24 | 787 → 89 |
| CMT06 x=96 | 0.300 → 0.029 | 0.38 → 0.37 | 327 → 525 |
| CMT06 x=97 | 0.306 → 0.029 | 0.39 → 0.37 | 227 → 856 |
| CMT55 x=128 | 0.189 → 0.038 | 0.24 → 0.49 | 80 → 438 |
| CMT55 x=129 | 0.249 → 0.030 | 0.32 → 0.38 | 93 → 116 |
| CMT55 x=130 | 0.253 → 0.023 | 0.32 → 0.29 | 119 → 116 |

- Forb LAI falls about 10× (0.2–0.3 → 0.02–0.04) and forb leaf C is about unchanged (0.3–0.5 g m-2, versus 8–10 in CMT04/05). The forbs stay carbon-starved either way.
- Whole-cell VEGC swings widely in both directions (787 → 89, 227 → 856, 80 → 438) with only this one parameter changed. Carbon closes in all runs (vegetation residual median ≤ 2e-5 g C m-2 yr-1).
- The change perturbs calibrated production CMTs in an unpredictable way. It is not neutral, so I did not commit it. There are 229 CMT06 and 186 CMT55 cells per ESM in the TIPMIP domain; CMT93 has none.
- The opt-in patch is ~/tem-dev/tipmip_diag/forb_sla_patch.diff (not committed; applies cleanly with git apply). config/tipmip/apply_tipmip_param_fixes.py has a --with-forb flag.
- **Production:** production (d72bf3c4 / v5q-gpp-fleaf2) has the same 0.3546. It is unchanged, and so are parameters/ forb values on this branch.
- The forb cells are not on the respin lists because of this change. Figure: figures/tipmip_lai_snow_front/forb_sla_before_after.png.


## 10. cfall(0) leaf turnover: CMT65 PFT0 0.001729 → 0.040, CMT01 moss 0.003753 → 0.0125

Proposed by HPC-bot (DIAGNOSIS.md), approved by Elchin. CMT67 cfall(0) and the CMT01 moss static_lai are not changed.

**What the parameter does.** Vegetation_Bgc.cpp:526: ltrfalc = cfall × leaf C every month, all year, and there is no seasonal factor (the fltrfall block is commented out). So 0.001729 per month is 2% per year: a 48-year leaf life for a deciduous aspen. 0.064 is a monthly loss of 6.4% (about 54% per year). New growth is capped by dleafc = maxleafc × fleaf − leaf C (floored at 0), so a deciduous PFT only sheds through cfall.

**Evidence (same PFT type in other CMTs, from cmt_calparbgc.txt):**
- Deciduous woody PFTs (n = 47): median 0.044, p10 0.0022, p90 0.24. The CMT03 deciduous tree (PFT2) is 0.064, which is HPC-bot's value. CMT65 0.001729 is in the lowest decile.
- Sphagnum (n = 19): median 0.028, range 0.0038–0.085. CMT01's 0.003753 is the lowest in the file. In the same PFT, CMT02 is 0.0125 (HPC-bot's value) and CMT03 is 0.0055. Feathermoss median is 0.020.
- History: both values come from the calibration updates (c4de9baa, H. Genet 2025-09-27; 842155d1, B. Maglio 2026-01-30). CMT65 was calibrated with the sla typo present, so its leaf cycle was never exercised in dynamic mode.
- Literature (not re-fetched): deciduous broadleaf leaf life is under 1 year, evergreen needle 2–8 years, and green moss shoots about 1–5 years. That gives 0.064 as plausible for aspen. 0.003753 for a moss is a 22-year life, and 0.0125 (7 years) is still long but within the calibrated range.
- These are calibrated parameters and not typos, so the evidence is plausibility only.

**CMT01 moss (UKESM b53, four cells that had LAI > 10).** Moss PFT LAI / moss C (g m-2) / cell VEGC (g m-2):

| cell | current (cap 0, 0.003753) | cap 1 only | cfall 0.0125 only | cap 1 + cfall 0.0125 |
|---|---|---|---|---|
| x=212 | 3.31 / 123 / 158 | 5.19 / 192 / 260 | 5.23 / 192 / 337 | 1.99 / 73 / 107 |
| x=226 | 13.65 / 505 / 1120 | 8.88 / 329 / 458 | 4.52 / 166 / 264 | 4.99 / 183 / 299 |
| x=241 | 13.26 / 491 / 1013 | 9.61 / 356 / 616 | 1.64 / 60 / 88 | 1.57 / 58 / 84 |
| x=259 | 13.09 / 485 / 916 | 9.62 / 357 / 759 | 6.90 / 253 / 446 | 5.61 / 206 / 358 |

Cell LAI sum with cap + cfall: 2.2, 5.4, 1.7, 6.1 (current: 3.5, 14.8, 15.2, 14.4). The cfall change does most of the work; the cap alone leaves moss LAI at about 9.6. Moss turnover pulls the whole cell down: at x=241 GPP falls from 172 to 25 g C m-2 yr-1 and VEGC from 1013 to 84. Flag for Calibration-expert: these four cells were the worst moss-overgrown cells, and the ecosystem there becomes much less productive. Carbon closes (vegetation residual median ≤ 4e-5 g C m-2 yr-1).

**CMT65 aspen (MIROC b10, three cells, sla fixed).** Last-20-year means of the full spin:

| cfall(0) | cell | PFT0 LAI | restart leaf C | VEGC | GPP | NPP |
|---|---|---|---|---|---|---|
| 0.001729 (current) | x=0 / 1 / 2 | 3.38 / 3.37 / 3.38 | 166 / 164 / 164 | 1992 / 2158 / 2177 | 875 / 937 / 945 | 121 / 128 / 128 |
| 0.064 (HPC-bot proposal; first commit a5c3833a) | x=0 / 1 / 2 | 2.62 / 2.59 / **0.95** | 127 / 123 / **42** | 1738 / 1870 / **182** | 897 / 948 / **198** | 203 / 207 / **87** |
| **0.040 (chosen)** | x=0 / 1 / 2 | 2.84 / 2.82 / 2.81 | 139 / 138 / 138 | 1872 / 2020 / 2032 | 911 / 966 / 973 | 179 / 182 / 184 |

- **With 0.064, one of three cells (x=2) loses its canopy slowly**: VEGC 1922 (year 1000) → 668 (year 1500) → 170 (end of sp), GPP 961 → 169 and still falling at the end of the spin. It is a gradual drift from about eq year 1300, not a step, so it is not a fire. The other two cells are stable. HPC-bot's batch 62 test has one CMT65 cell with LAI 4.06 → 1.25 and vegC −67% (774 → 255), the same collapsed state.
- **With 0.040 all three cells stay stable** (LAI 2.8, GPP 911–973). The three cells differ only in input forcing.
- **Decision: Elchin chose 0.040 for the TIPMIP respin on 2026-12-16.** In the three-cell CMT65 comparison (MIROC batch 10), 0.040 is stable in all 3 cells (PFT0 LAI ~2.8, NPP 179–184 g C m-2 yr-1), while 0.064 collapses 1 of 3 (VEGC 1922 → 170). The run parameter dir made by config/tipmip/apply_tipmip_param_fixes.py uses 0.040. parameters/cmt_calparbgc.txt in the repo still has the earlier 0.064 from a5c3833a; the script output is authoritative for the respin. The collapse of cell x=2 means 0.064 may put some CMT65 cells in a non-equilibrium state at the end of the spin (the cause is not diagnosed; N limitation is a guess). The CMT65 cells are 33 per ESM.
- Carbon closes in all three runs (vegetation residual median ≤ 9e-5, ecosystem residual median ≤ 3e-4 g C m-2 yr-1).

**Respin lists** (both ESMs share the same domain; glacier and nan_soilT cells removed): respin/respin_MIROC.csv has 892 cells in 86 batches, and respin/respin_UKESM.csv has 967 cells in 89 batches (including all 100 b110 cells). cfall adds no cells beyond the CMT01 (802) and CMT65 (33) cells already listed for the cap and sla fixes. The reason column carries cmt65_cfall0_fix and cmt01_moss_cfall0_fix. HPC-bot's batch-62 test showed the switches also change other CMTs (03, 06, 50, 90) and recommended a full respin. The lists are the minimum.

**Test note.** The first two CMT01 runs (F01_cfall_cap and F01_cfall_nocap) lost cells 226 and 259 with "NetCDF: HDF error". The cause was Calibration-expert reading the output files while the run was writing them; it is not a model failure. Cells 212 and 241 of those runs are intact; 226 and 259 were rerun as single-cell runs (F01c_*).

**Our Rm>GPP cap versus HPC-bot's rmgpp_leafc_cap** (read from their patch laifix_code_and_params.patch and the report laifix_test.md):
- Both apply to all PFTs in the Rm>GPP branch, not only nonvascular ones. Ours is switched by nonvasc_leafc_cap = 1 together with the moss-branch cap. HPC-bot's is a separate switch, rmgpp_leafc_cap.
- Same arithmetic: when innpp[leaf] > dleafc, set it to dleafc and rg = dleafc × frg. dleafc is already floored at 0, so ours (helper capLeafNpp with a dleafc ≥ 0 guard) and theirs give the same result. Theirs sits after the loop and ours inside it, behind the existing leaf C > 0 test; when leaf C is 0, innpp is 0 in both.
- To get the same behaviour as HPC-bot's test (nonvasc_leafc_cap = 1 and rmgpp_leafc_cap = 1) on this branch, set only nonvasc_leafc_cap = 1. The key rmgpp_leafc_cap does not exist on this branch.
- Other differences: front_null_guard defaults to 1 here and to 0 in HPC-bot's build; their build has no unit tests.
