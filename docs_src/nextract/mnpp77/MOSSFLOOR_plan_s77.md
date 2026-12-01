# MOSSFLOOR plan (section 77): a default-off moss thickness floor. No code written, 0 core-h.

## 0. Finding that changes the plan: the floor already exists as a config key
`model_settings.moss_min_thick` (m, default 0.001, accepted range (0, 0.05]) is the `dmin` of `moss_dyn` modes 1 and 2. The 0.1 cm "floor" that the section 76 default run (U2D) sat on is this default. Setting `moss_dyn 2` with `moss_min_thick 0.01` (and `moss_dmax` >= 0.01) already gives `thickness = max(C/(bulkden*cfrac*1000), 1 cm)`: a thermal-only floor, default-off in the sense that `moss_dyn` itself defaults to 0. So the **baseline floor needs no model code**, only (i) tests that prove the acceptance property, (ii) documentation of the semantics, (iii) optional small code if the expert's "per CMT" or "range" wishes need it (section 4).

## 1. Where the floor lives (wt HEAD `b26f624d`; line numbers verified by grep on the worktree)
| what | file : lines |
|---|---|
| default `dmin = 0.001` (Params struct) | `include/MossDyn.h:33` |
| key `moss_min_thick` parsed | `include/MossDyn.h:145` |
| range check `0 < dmin <= 0.05` (FATAL otherwise); `dmax >= dmin` check | `include/MossDyn.h:153`, `154` |
| mode 1 (regrowth) clamp `fmin(dmax, fmax(dmin, d))` | `include/MossDyn.h:191-195` (`regrow_thick`) |
| mode 2 (C-coupled) clamp `d = C/(bulkden*1000*cfrac)` then the same clamp | `include/MossDyn.h:198-201` (`carbon_thick`) |
| dmax default by drainage class (0.04 upland, 0.06 lowland); `if dmax < dmin then dmax = dmin` | `include/MossDyn.h:125-126`; `src/Cohort.cpp:2077-2078` |
| mode 2 sums live C of the nonvascular PFTs, falls back to the legacy 1 cm with a warning if none | `src/Cohort.cpp:2085-2100` |
| yearly application, January only (`currmind == 0`) | `src/Cohort.cpp:2057-2058`; after fire `:1954`; after a slump `:3033` |
| the layer update itself: `Ground::setMossThickness(d)` scales liquid/ice (or keeps water mass when thickening under `moss_water_scheme 1`), moves the fronts, recomputes z and horizons | `src/Ground.cpp:268-293` |
| why the layer can never be removed: `fstmossl` dereferenced without guards | `docs/moss_dyn_worknotes.md:23` (`Soil_Bgc.cpp:508`, `Soil_Env.cpp:966/1046`) |
| legacy mode 0: fixed 1 cm (`initdmossthick`), no call | `src/Cohort.cpp:2057` (mode != 0 test), `src/Ground.cpp` init |
Static thermal and water properties of the layer: `SoilLayer`/`MossLayer` (bulk density 20 kg m-3, porosity 0.936, tcsolid 0.412, vhcsolid 2.5e6; `moss_tc_scheme`, `moss_water_scheme` as set in the config).

## 2. Design choices
1. **Floor on thickness only, never on C (recommended).** `setMossThickness` touches only `dz`, `liq`, `ice`, fronts, z and horizons; no carbon or nitrogen variable is read or written, and moss C lives in the vegetation PFT pools (`bd[ip].m_vegs.c`), so a thickness floor creates no C and no N by construction. A floor on C would create carbon from nothing (or need a source), so it is rejected. This matches the expert baseline: "thermal-only, never create moss C or N".
2. **Semantics to document:** thickness above the live-C value is "senescent/brown moss and unconsumed upper duff", with the existing moss layer thermal and water properties (bulk density 20, porosity 0.936, conductivity scheme 2, water scheme 1). It is not live moss: do not score it as biomass.
3. **Water bookkeeping.** Thickening under `moss_water_scheme 1` keeps the water mass (the new moss is dry); thinning removes water (booked in `moss_dz_water_mm`, `tk_wrm`). With a floor, the thickness is constant when C is below the floor value, so after the first January there is no change at all (the `fabs(ddz) < 1e-12` early return at `Ground.cpp:274`). A floor equal to the initial thickness (1 cm) therefore changes nothing in the water budget.
4. **Layer structure and the layer gate.** The moss layer is one layer, always present; its thickness only shifts the z of the layers below it. Fibric and humic thicknesses come from the soil C (Yi et al.) and do not change, so the layer count cannot change because of the floor. The layer gate (layer count switches in the last 100 eq yr, section 74 table) must still be tested because a thermal shift can move the frozen fronts.
5. **Per-CMT or global.** `moss_min_thick` is global in `model_settings`; one run is one CMT, so per-CMT use is a per-config value (`CMT06` 0.01, tussock and feather moss CMTs larger). A true per-CMT parameter would be a code change (a new column in the CMT parameter file); not needed for the baseline. The 0.05 m ceiling and `dmax` default (0.04 upland, 0.06 lowland) bind for black spruce feather moss (CALM U19 Pearl Creek: living moss averages about 5 cm, 2-10 cm); a ceiling raise to 0.10 m is the one small code change worth proposing, default-off by definition.
6. **What the floor is not.** It is not a fix for the moss C fall under `moss_dyn 2` (below): at floor >= 1 cm the thin-moss state cannot occur at this site, but the C-dependence of moss GPP/Rm that makes the C pool sensitive remains.

## 3. Why C falls under moss_dyn 2 (from existing output, 0 core-h; `moss77diag.py`, `fig147`)
Sites U0 (fixed 1 cm), U2D (`moss_dyn 2` defaults: 0.1 cm), U22 (fixed 2 cm), wt build, sp40 from the F1 restart (transient).
- **It is a fast drop to a plateau, not a continuing fall (erratum to section 76):** feather moss C 12.5 -> 6.4 (year 2) -> 4.5 (year 7) -> 4.0-4.6 (years 10-40); total moss C about 5.6-6 gC at the plateau. U0 stays 12.7-13.5, U22 12.4-13.4.
- **Not vascular competition.** Vascular LAI (4 PFT sum) and vascular GPP are the same in U0 and U2D: LAI 1.59 vs 1.53 (y10-12), 0.82 vs 0.72 (y20-22), 1.71 vs 1.68 (y38-40); vascular GPP 193.0 vs 193.4, 52.5 vs 52.0, 197.5 vs 197.1.
- **Growth environment of the thin layer differs.** JJA moss-layer temperature 6.4-6.9 C vs 5.6-6.1 C (+0.7 to +0.9 K); JJA liquid water pinned at 0.047 m3 m-3 vs 0.09-0.18 (U0) and 0.12-0.21 (U22). RM/GPP of feather moss 0.56 vs 0.54.
- **What the code says (section 76 reading):** `getGPP` and `Rm` use air temperature (`getTempFactor4GPP(ta,...)`, `raq10 = q10^(tair/10)`), not the moss layer temperature, and there is no moss-water term in GPP. So the warmer, drier thin layer cannot lower moss GPP through those terms directly; the route from layer thickness to moss C is **not isolated** by this output. The GPP drop (x0.38 at y10-12) is larger than the C-dependent `ffoliage` alone predicts (x0.69 from C 12.7 -> 4.6), so some other term differs; candidates to check with one diagnostic run: the moss snow-burial/interception terms (S2), `thawpct`, `fpar` for the moss PFT, evaporation of the moss surface water. Conclusion available now: growth-environment feedback of the thin moss layer, not vascular competition; mechanism unresolved.
- **Why the floor matters little at wet sedge but more elsewhere (expert):** at CMT06 wet sedge live moss C (17-21 gC) gives 0.15-0.19 cm, so any floor at 1 cm just reproduces the fixed 1 cm. For tussock and feather-moss/black-spruce CMTs live moss C is larger (the 112.5 gC cm-1 factor puts 2-5 cm at 225-560 gC), so there the C-derived thickness exceeds a 1-2 cm floor and mode 2 adds real dynamics; the floor only protects the low-C years and post-disturbance regrowth.

## 4. Possible code changes (none done; all default-off, each separately optional)
| # | change | why | size |
|---|---|---|---|
| F1 | none: use `moss_min_thick` 0.01 | baseline | 0 |
| F2 | raise the range check ceiling 0.05 -> 0.10 m (`MossDyn.h:153`) | black spruce / feather moss CMTs | 1 line + 1 unit case |
| F3 | per-CMT floor from the parameter file (new column) | one config for many CMTs | about 30 lines, plus parameter-file reader and a default of "use the config key" |
| F4 | a `moss_floor_is_brown` output (thickness minus C-derived thickness) | document the extra depth as non-live in the output | about 10 lines + output_spec row |

## 5. Tests (new, none run)
Unit (`tests/unit/test_moss_dyn.cpp`, add 3 cases): (1) `carbon_thick` with dmin 0.01: C = 0 / 10 / 112.5 / 200 gC gives 1 / 1 / 1 / 1.78 cm; (2) floor equals the initial thickness: `updateMossThickness` is a no-op (`setMossThickness` returns 0 and does not touch water, fronts or z); (3) a floor never changes any C or N pool (column state before/after `setMossThickness` identical in carbon and nitrogen variables). Integration (acceptance, from the expert): with `moss_dyn 2`, `moss_min_thick 0.01`, `moss_dmax 0.06` and live C below 112.5 gC, ALD, T5 layers and moss water of the sp40 run must equal the fixed-1 cm scheme: expected **bit-identical** (all C-thickness values clamp to exactly 0.01 and the initial moss thickness is 0.01, so `setMossThickness` returns at `Ground.cpp:274`); tolerance if not bitwise: ALD +/- 0.5 cm, layer T +/- 0.02 K, moss C +/- 1 %. Also: floor 2 cm vs U22 (fixed 2 cm: min = dmax = 0.02): must be identical.

## 6. Run plan and core-h estimate (not run; needs the stage-1 build of REGPLAN, `binWT76`-class wt build with `moss_dyn`)
Each sp40 run on the wt build is 11-12 s = 0.0033 core-h (measured, section 76).
| run | what | core-h |
|---|---|---|
| M1 | U0 reference (exists: reuse `N2_T_MNPP_U0`) | 0 |
| M2 | floor 1 cm: `moss_dyn 2`, `moss_min_thick 0.01`, `moss_dmax 0.06`, F1 restart, sp40 | 0.0033 |
| M3 | floor 2 cm vs U22 (reuse) | 0.0033 |
| M4 | tussock-type test: CMT with larger moss C (needs a restart; if only a spin-up exists, pr+eq 0.05) | 0.02-0.06 |
| M5 | diagnostic for the C fall: U2D rerun with the moss GPP terms (ffoliage, fpar, ftemp, thawpct, snow-burial flag) written daily; needs the diag output (a code change), so only after approval | 0.01 |
| Total | M2 + M3 + M4 + M5 | **0.04-0.08; recommended cap 0.10** |
