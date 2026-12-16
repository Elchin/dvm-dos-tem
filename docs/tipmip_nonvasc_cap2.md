# TIPMIP: nonvasc_leafc_cap = 2 (fixed-ceiling cap for all-leaf PFTs)

Branch tipmip-cmt50-thin-org-nanfix, on top of 304b47b5 (front_order_guard). Local only, not pushed.
Switch: model_settings.nonvasc_leafc_cap in {0, 1, 2}. Default 0 (off, legacy). 1 is byte-identical to before. 2 is new.

## The bug in value 1

An "all-leaf" PFT has cpartw + cpartr = 0 (moss, lichen, a few vascular PFTs such as CMT20 PFT5), so every gram of
growth goes to leaves. nonvasc_leafc_cap = 1 limited their leaf growth to dleafc = maxleafc * fleaf - leafc
(Vegetation_Bgc.cpp, all-leaf branch), with maxleafc = static_lai_max * ffoliage / sla.

* ffoliage = 1 / (1 + kfoliage * exp(cov * vegc)) depends on the PFT's own biomass, so the ceiling shrinks as the
  PFT grows and approaches 0 as vegc rises. A small perturbation therefore pushes leaf C above the ceiling,
  dleafc goes negative, growth stops, and litterfall then drives the PFT to extinction. fleaf = 0 when LAI <= 0
  (Vegetation.cpp:356), so extinction is absorbing.
* The Rm > GPP path (path b, capLeafNpp at dleafc) is harmless. On CMT20 it kept moss, lichen and PFT5 at cap-off
  values; path (a) alone reproduced the collapse (LAI 3 -> 0.36, soil C 104k -> 84k g/m2).

## The fix (value 2)

For an all-leaf PFT, leaf NPP = min((GPP - Rm)/(1 + frg), max(0, static_lai_max/sla - leafC)). The ceiling
static_lai_max/sla is a fixed property of the PFT; it never shrinks with biomass. The PFT can regrow from a trace,
and runaway is still capped (the original purpose: runaway moss LAI). Rg = frg * NPP. Path (b) is as in value 1.

* include/Vegetation_Bgc.h:57 allLeafCapNpp() (pure helper, unit-tested).
* src/Vegetation_Bgc.cpp:503 all-leaf branch uses it when nonvasc_leafc_cap == 2; :455 path (b) accepts 1 or 2.
* src/ModelData.cpp: valid_int(0..2), FATAL for other values. include/ModelData.h:266 documents it.
* Value 1 and 0 code paths are unchanged.

Note: for moss with a large static_lai_max (CMT01 moss: 9.71) the ceiling is high, so LAI may rise further than under
value 1. Values are the parameter set's, not touched here. Vascular all-leaf PFTs (CMT20 PFT5, CMT70 PFT3, CMT07 PFT5)
are also covered because the branch does not test nonvasculartype.

## Tests

tests/unit/test_tipmip_diag.cpp, 4 new cases: value-2 parsing and validation (0/1/2 accepted, 3 FATAL; defaults test
updated); allLeafCapNpp values (room, zero room, bad sla/maxlai); an all-leaf PFT started from a trace regrows under
value 2 and a runaway is capped at the ceiling; the value-1 helper is unchanged. Result: 617 cases pass; the 8 known-xfail
assertions fail as at baseline; tipmip_diag suite 16/16.

## Verification runs (calib-elchin, MIROC inputs, n=1 cell per run, -p 100 -e 2000 -s 200 -t 0, respin parameters)

All runs used front_null_guard=1, swe_cap_mm=0, and front_order_guard=1 unless stated.

### 1. CMT20, MIROC b34, 57.75N 124.25W (end of sp)

| run | feather moss / lichen / PFT5 vegC (g/m2) | LAI (same PFTs) | soil C (g/m2) |
|---|---|---|---|
| cap 0 | 52 / 322 / 33 | 1.07 / 1.96 / 0.77 | 103,829 |
| cap 1 | 0 / 0 / 0 (extinct) | 0 | 84,004 |
| cap 2 | 55 / 295 / 33 | 1.13 / 1.80 / 0.78 | 103,805 |

Moss, lichen and PFT5 persist, soil C is within 0.03% of cap off, and no runaway. A second CMT20 cell (62.25N 125.75W)
gives soil C 79.8k (cap 0), 59.1k (cap 1), 76.1k (cap 2).

![CMT20](figures/tipmip_nonvasc_cap2/cmt20_cap0_1_2.png)

### 2. One cell for each CMT in the respin domain (cap 1 vs cap 2, with cap 0 where run)

Parameter scan (params/parameters_respin_cfall040, cpartl > 0 and cpartw + cpartr = 0): CMT 0-7, 12-15, 20, 21, 31, 32, 44, 50-52,
55-57, 60, 61, 66, 67, 69, 70, 73-76, 82, 90, 92, 93 have at least one all-leaf PFT (CMT01 PFT3 moss, CMT51 PFT1/2,
CMT75 PFT1/2 named in the brief). The ones that occur in the 15,065-cell mask are below.

Result per CMT (single cell, end of sp, soil C cap 2 vs cap 1):

| CMT | cell | result | soil C 1 -> 2 (g/m2) |
|---|---|---|---|
| 01 | 62.25N 140.75W | differs slightly | 83.5k -> 83.5k |
| 02 | 61.75N 135.25W | differs | 31.0k -> 31.3k (+0.9%) |
| 03 | 52.25N 57.75E | identical | 9.2k |
| 04 | 62.25N 161.25W | differs, lichen/feather moss persist (0 -> 19/7 g/m2) | 46.7k -> 43.7k (-6.5%) |
| 05 | 62.25N 164.25W | differs slightly | 27.2k |
| 06 | 63.25N 115.25W | differs | 252.9k -> 241.9k (-4.4%) |
| 20 | 62.25N 125.75W | differs, 3 PFTs extinct -> persist | 59.1k -> 76.1k (+28.8%) |
| 20 | 57.75N 124.25W | differs (above) | 84.0k -> 103.8k (+23.6%) |
| 21 | 57.75N 62.25E | differs | 39.5k -> 39.8k |
| 31 | 52.25N 85.25E | differs slightly | 247.7k -> 247.5k |
| 50 | 62.25N 118.75W | differs, moss 73 -> 36 g/m2 | 116.6k -> 108.3k (-7.1%) |
| 51 | 61.75N 104.75W | differs, lichen 0 -> 21 | 104.3k -> 108.9k (+4.4%) |
| 55 | 61.75N 118.25W | identical (all-leaf PFTs ~0) | 244.0k |
| 57 | 69.25N 74.75W | identical | 20.9k |
| 60 | 52.25N 83.75E | differs | 78.3k -> 76.0k (-2.9%) |
| 66 | 61.75N 109.75W | differs | 1.19k -> 1.31k |
| 67 | 62.25N 150.25W | differs | 24.1k -> 24.2k |
| 69 | 62.25N 131.25W | differs | 6.03k -> 6.08k |
| 73, 74, 76, 82, 90 | one cell each | identical | |
| 75 | 66.75N 52.75W | differs, lichen 103 -> 1 g/m2 | 48.7k -> 43.6k (-10.6%) |
| 92 | 69.25N 31.75W | differs very slightly | 45.58k -> 45.56k |
| 65, 71 | 3 + 3 cells | identical (no all-leaf PFT) | |
| 07, 70 | no input on the VM | not tested | |

Cap 2 ends within 1% of cap 0 in soil C for CMT01, 21, 31, 66, 69, 92 and the first CMT20 cell, and within 5% in the
second CMT20 cell. It is not close to cap 0 in CMT04, 50, 51, 67 or 75 (cap 0 itself moves strongly there, e.g. the CMT50
moss runaway, CMT04 soil C 18.5k at cap 0).
Soil C differences up to about 10% are not only the cap itself: these cells have oscillating vegetation (wildfire,
regrowth), and a change in the moss trajectory shifts vegetation, litter and insulation. Treat single-cell
percentages as indicative.

![timeseries](figures/tipmip_nonvasc_cap2/allleaf_timeseries_eq.png)

Reading of the time series (eq stage, 2000 yr):
* CMT50: cap 0 shows the runaway (moss LAI 14 at year 50, then collapse to 0 after year 500); cap 1 holds the moss at
  a constant 73 g/m2; cap 2 holds it at about LAI 1.3 with no runaway and no extinction.
* CMT75: cap 1 oscillates with period ~10 yr (sphagnum and lichen going to ~0 and back). Cap 2 is a smooth plateau
  (lichen 175 g/m2) and then declines slowly after year ~500, the same as cap 0 does. This decline is not caused by
  the cap; with cap 2 the lichen and sphagnum end at ~0 in sp, the same as cap 0 (soil C 43.6k vs 45.0k).
* CMT06: all three trajectories are noisy; cap 2 gives lower moss than cap 0 and 1.

### 3. Bit-identity of cap 2 against cap 1

Byte compare of all restart files and run_status.nc (total_runtime excluded):

* front_order_guard = 0: 6 of 6 cell pairs identical (CMT65 x2, CMT71 x2, CMT03, CMT73).
* front_order_guard = 1: 14 of 14 identical (CMT65 x3, CMT71 x3, and one cell each of CMT03, 55, 57, 73, 74, 76, 82, 90).
* cap = 1 with the new binary against the 304b47b5 binary (same settings, front_order_guard = 1): 4 of 4 identical
  (CMT20 57.75N 124.25W, CMT50, CMT75, CMT03).
* Cap 2 differs from cap 1 only in cells where an all-leaf PFT reaches the old cap (16 CMTs in the tested cells above).

![soilC](figures/tipmip_nonvasc_cap2/soilc_cap2_vs_cap1.png)

## Which cells change (15,065-cell mask per ESM; same counts for MIROC and UKESM; see handoff/affected_cells_cap2.csv)

| class | CMT | cells per ESM |
|---|---|---|
| changed in the tested cell | 01, 02, 04, 05, 06, 20, 21, 31, 50, 51, 60, 66, 67, 69, 75, 92 | 5,288 |
| all-leaf PFT present, identical in the tested cell (may still change elsewhere) | 03, 55, 57, 73, 74, 76, 82, 90 | 5,020 |
| all-leaf PFT present, not testable (no input on the VM) | 07, 70 | 1,858 |
| no all-leaf PFT, byte-identical guaranteed | 65, 71 | 2,899 |

All 188 batches per ESM contain at least one possibly-affected cell (150 batches contain a cell of a CMT that changed
in the tested cell). Respinning only "affected batches" therefore means essentially all batches.

front_order_guard (304b47b5) is not bit-identical where it fires: 11 of 20 non-NaN test cells differ (soil C -6.8%..+4.7%).
A partial respin would mix physics, so respin the whole domain with both switches on.

## Config

config.tipmip_fixes_cap2.js: model_settings front_order_guard 1, nonvasc_leafc_cap 2 (front_null_guard 1, swe_cap_mm unchanged).
