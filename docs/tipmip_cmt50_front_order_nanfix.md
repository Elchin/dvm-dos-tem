# TIPMIP CMT50 NaN soil C: unsorted freeze/thaw fronts after an organic-layer thickness change

Branch tipmip-cmt50-thin-org-nanfix, based on b5cef232 (= a5c3833a code, the TIPMIP fixes respin build). TEM-dev, 2026-12-16.
Requested by Elchin via HPC-bot. Local commit only, not pushed.

## Problem

The fixes respin (a5c3833a, CMT65 cfall(0) 0.040, 15,065-cell mask) finished with run_status 100 everywhere, but 18 CMT50 cells have NaN
rawc/soma/sompr/somcr in the restarts: MIROC sp 15, MIROC eq 7, UKESM sp 3. The NaN is always in soil layer 1 at 0.5 mm, and in 5 cells it
spreads to layers 1-17 and into TSsoil/TSrock. The earlier batch 187/172 NaN soil T cells (masked) looked the same.

## Reproduction (calib-elchin, ~/tem-dev/cmt50_nanfix/)

Single-cell full spins (-p 100 -e 2000 -s 200 -t 0), b5cef232 built from this worktree, parameters made with
config/tipmip/apply_tipmip_param_fixes.py from parameters_tipmip_reburn (no forb option), model_settings as in config.tipmip_fixes.js
(nonvasc_leafc_cap 1, front_null_guard 1, swe_cap_mm 0), with the same TIPMIP batch inputs as the cluster.
The respin NaN cells reproduce exactly:

| cell | respin (HPC-bot scan) | b5cef232 on the VM |
|---|---|---|
| MIROC 53.75N 67.25W (b16) | NaN in eq, clean in sp | NaN layer 1 (dz 0.5 mm) in eq, clean in sp |
| MIROC 61.25N 137.25W (b61) | NaN in sp | NaN layer 1 (dz 0.5 mm) in sp |
| MIROC 61.25N 136.75W (b61) | NaN in sp | NaN layer 1 (dz 0.5 mm) in sp |

## Root cause

Found with a trap build (FE_INVALID trap on the BGC/dimension code, per-step finiteness checks, front dump; not committed).
In 53.75N 67.25W the first non-finite value appears at eq year 1832, January, in updateMonthly_DIMgrd, and the front deque at that moment is:

    [0] z=0.2241 freezing   [1] z=0.1304 thawing   [2] z=0.5396 freezing ...

so it is **not sorted by depth**. The chain is:

1. **src/Ground.cpp:2146-2149, Ground::adjustFrontsAfterThickchange()**, called from Ground::getOslThickness5Carbon() (Ground.cpp:2686) when
   updateOslThickness5Carbon() resets an organic layer's thickness from its C each January. It moves every front at or below the **top** of
   that layer by the whole thickness change. When the layer shrinks by more than the distance from its top to a front inside it, the front is
   moved above the layer top and past the fronts above it.
2. getLayerFrozenstatusByFronts() (Ground.cpp:2208-2227) assumes sorted fronts; with this deque it gives frozenfrac = 1.42-1.47 for the layers
   that are re-divided next.
3. splitOneSoilLayer() (Ground.cpp:1874-1887) splits liquid water by (1 - frozenfrac) x dz, which is negative, so one fibric layer gets
   liq = -83 mm.
4. The next thermal step gives NaN temperatures in the snow, moss and upper fibric layers (the "spread into soil T" pattern), and
   Soil_Bgc::deltac() turns NaN soil T into NaN decomposition, so NaN SOM.
5. The NaN-C fibric layer then gets the minimum thickness out of the C-to-thickness relation, which is where the 0.5 mm layer 1 comes from.
   The 0.5 mm layer is a symptom, not the cause, and the thin layer does not involve a 0/0 in Soil_Bgc.

The unsorted-front state is common: it happened in 11 of the 20 non-NaN test cells too (1-4 times per spin), and in the two Yukon cells 31
and 37 times. Most of the time the deque gets re-sorted before it does visible harm, so only some cells end with NaN.

## Fix: model_settings.front_order_guard (0/1, code default 0 = legacy)

- adjustFrontsAfterThickchange() gets the layer's old thickness (from getOslThickness5Carbon and, for moss_dyn, setMossThickness). If the
  legacy shift would leave the deque out of depth order, the fronts inside the shrinking layer are compressed with it
  (z' = top + (z - top) x newdz/olddz) and fronts below it move by the change. Otherwise the legacy shift is used unchanged.
- getLayerFrozenstatusByFronts() limits frozenfrac to [0, 1] (no change for values already in range).
- Ground::front_order_fixes counts the repaired shifts; the per-stage summary prints "front_order_guard summary: ... front_reorder_fixes=N" to
  stderr when N > 0.
- No physics or parameter change otherwise, and no parameter/config file is touched. To use it, set "front_order_guard": 1 in model_settings
  (the TIPMIP config needs this key added; config/tipmip/config.tipmip_fixes.js is not edited in place on this branch).

The guard is default-off like the other new switches. Making it default-on (like front_null_guard) needs Elchin's OK.

**Update 2026-12-16:** Elchin approved default on. The code default is now 1 on branch tipmip-front-order-default-on (see tipmip_front_order_default_on.md); set 0 for legacy.

## Tests

tests/unit/test_tipmip_diag.cpp, 5 new cases (unit suite: 613 cases pass; the 8 failing assertions are the known xfail ones, same as b5cef232):
- defaults: off, read from model_settings, invalid value is FATAL;
- guard off: a 0.10 -> 0.05 m shrink moves a front 1 cm below the layer top to above the front above it (legacy values, deque unsorted);
- guard on: the same shift compresses the in-layer fronts, fronts above unchanged, below moved, deque sorted, one fix counted;
- guard on: small shrink, growth and callers without the old thickness are bit-identical to the legacy shift;
- frozenfrac from the unsorted TIPMIP-like deque is 1.65 with the guard off and 1.0 with it on; sorted fronts give the same value both ways.

## Results (single-cell full spins: 23 cells base + guard on, 3 guard-off/default runs, 1 transient; every run n = 1)

**NaN cells, guard on:** all three cells finite through eq and sp; 53.75N 67.25W also through 20 transient years (restart-tr and monthly
SOC/TLAYER/VEGC/LAYERDZ outputs have no NaN or Inf).

![NaN cells soil C profiles](figures/tipmip_cmt50_nanfix/nan_cells_soilc_profile.png)

**Guard off = b5cef232:** front_order_guard 0 (two cells) and the key absent (one cell) give restart-pr/eq/sp and run_status byte-identical
to b5cef232 (raw compare, mask_and_scale off, total_runtime excluded).

**Guard on, 20 non-NaN cells (15 MIROC b10/b16, 5 UKESM b8/b53):** 9 are byte-identical to b5cef232; these are exactly the cells where the
guard never fired. The 11 cells where it fired differ (end-of-sp soil C -6.8% to +4.7%, median |change| 1.7%), because their fronts were unsorted at
least once with the legacy code. **The guard therefore changes non-NaN cells; it is not bit-identical in normal cells.**

![soil C base vs guard](figures/tipmip_cmt50_nanfix/soilc_base_vs_guard.png)

## Not tested

- The UKESM NaN cells (b10/b12/b14) and four of the five spread cells: their batch inputs are not on the VM. The mechanism is the same (the
  trap run shows the NaN soil T spreading through the upper column after the negative-water split).
- HPC-bot's full domain. Because the guard fires in about half the CMT50-region cells, a respin with it should cover the whole domain, not only
  the affected batches.
