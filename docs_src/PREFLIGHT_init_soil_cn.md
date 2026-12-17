# Pre-flight check: initial soil C:N (`initsoln` vs the initial C pools)

Status: **applied on branch feat/init-cn-apply (section 6), not pushed.** (Sections 1-5 describe the state before the change.) This note and the checker
`scripts/util/check_init_soil_cn.py` were added on the local branch `feat/init-cn-check`
(from `feat/hg-nextract` cad760e7). Cost: 0 core-h for the checker; 0.24 core-h for the section 6.3 sanity runs.

## 1. The issue

`Soil_Bgc::initializeState` (`src/Soil_Bgc.cpp`, ~1910-1957) sets, for every soil layer,

    ORGN[il] = initsoln * C[il] / (initshlwc + initdeepc + initminec)

so every layer (moss, fibric, humic and mineral) starts at **one uniform C:N**

    start C:N = (initshlwc + initdeepc + initminec) / initsoln

with all four values read from `parameters/cmt_bgcsoil.txt`. If an initial C pool is raised and
`initsoln` is not, the same N is spread over more C and the start C:N rises. Because the ORGN
turnover time is of order 10^4 yr (about 11,700 yr in the CMT06 runs, §68-§70), the start N is not
forgotten during a normal equilibrium run: it is effectively part of the equilibrium definition.
In the CMT06 runs a start C:N of 84 gives deep organic C:N of about 53 at eq end (target band
25-45), and raising `initsoln` 2206 -> 3500 lowered it to 42 (§69).

Note: under `deep_carbon 0` `initMslayerCarbon` only fills the column to 2 m, under `deep_carbon 1`
to `deepc_minec_maxdepth` (5 m). The per-layer start C:N is the same either way (both C and N are
scaled by the same layer C), but the total N placed in the column differs.

## 2. Provenance (read-only `git log` / `git show`, all objects local)

| commit | date | author | what changed |
|---|---|---|---|
| 842155d1 | 2026-01-30 | Ben Maglio | CMT06 set to the CMT05 tussock init numbers (3079 / 7703 / 43404 / 2206, C:N 24.6), replacing CMT06's own 3358 / 8401 / 44252 / 2698 (C:N 20.8). This is why CMT06 "carries the tussock C numbers". |
| b8f142f6 | 2026-01-17 | Helene Genet | Code only (`src/Soil_Bgc.cpp`): `initMslayerCarbon` fills mineral C down to 5 m instead of 2 m; ORGN redistribution weighted by layer depth. Message: "Increasing MINEC initial value accordingly". No parameter file was changed in this commit. |
| e8ed90e7 | 2026-02-20 | Ben Maglio | CMT75 (then "Igarka Bog - bonanza fen calib") 158 / 56300 / 71636 / 7135, C:N 17.9. |
| **99cb5928** | 2026-05-10 | Ben Maglio | "adding CMT6 and 31 recalibrated for deepc". `initminec` raised in six blocks, `initsoln` unchanged in all six (table 3). |
| fd0616d8, 80754ce6 | 2026-05-10 | Ben Maglio | CMT32 Boreal Fen added with 158 / 56300 / **215000** / 7135: the C:N 17.9 fen block with `initminec` raised and `initsoln` kept, C:N 38.0. |
| e9cb2cc6, b09d5844 | 2026-07 | Helene Genet, Ruth Rutter | Circumpolar CMTs (70-93) replaced the bog/fen copies in 75 / 92 / 93; these are now C:N 20-29 and no longer affected. |
| fd0e8096 | 2026-11-11 | fork merge | Merge of upstream `regional_wetland_deepc` into the fork; brought the 99cb5928 values into this branch (CMT06 C:N 20.8 -> 84.2 relative to the fork's first parent). |

`git log --full-history -- parameters/cmt_bgcsoil.txt` was walked commit by commit with the
checker's parser (`docs_src/nextract/initcheck/history_init_cn.py`, output
`data/history_init_changes.csv`).

## 3. Affected CMTs (proposed `initsoln`, NOT applied)

Reading A ("N follows C", the Calibration-expert's view, §70): keep the deliberate deep-C pools and
rescale `initsoln` so the start C:N returns to the value before the C change,
`initsoln_new = (initshlwc + initdeepc + initminec) / C:N_before`.

| CMT | name | changed in | initminec before -> now | initsoln (now) | start C:N before -> now | proposed initsoln (reading A) | alternative |
|---|---|---|---|---|---|---|---|
| 06 | Wet sedge tundra | 99cb5928 | 43404 -> 175000 | 2206 | 24.56 -> **84.22** | **7564** (C:N 24.56) | 8949 for CMT06's own pre-842155d1 C:N 20.76 (mixes CMT05 C with CMT06 N; better changed together with the C lines) |
| 55 | Arctic Fen (Imnavait) | 99cb5928 | 43404 -> 175000 | 2206 | 24.56 -> **84.22** | **7564** | identical block to CMT06 |
| 31 | Boreal Bog | 99cb5928 | 61545.5 -> 200000 | 4138 | 22.81 -> **56.26** | **10209** (C:N 22.81) | bog peat C:N may legitimately be higher: needs the calibrator's confirmation |
| 61 | Scotty Creek Bog | 99cb5928 | 61545.5 -> 200000 | 4138 | 22.81 -> **56.26** | **10209** | copy of CMT31 |
| 32 | Boreal Fen | fd0616d8 / 80754ce6 | (71636 in the source fen block) -> 215000 | 7135 | 17.95 -> 38.05 (passes the 40 limit) | 15121 if it should keep the source block's 17.95 | watch item: below the flag limit, same pattern |
| 75, 92 | Igarka, Abisko bogs | 99cb5928, then replaced in e9cb2cc6 / b09d5844 | | | 56.26 at the time, now 20.3 / 21.8 | none (no longer affected) | |
| 00 | Bare ground | legacy (2015) | | 363 | 43.5 | none (bare ground, no vegetation) | allow in the strict check |

All other CMTs sit at 13-30 (fig. INITCHECK and `data/check_report.txt`). Under reading C
("not deliberate") the C pools would revert to 43404 / 61545.5 with `initsoln` as it is; that is a
carbon change and is not proposed here.

## 4. Pre-pan-Arctic checklist item

- [ ] **Initial soil C:N.** `python scripts/util/check_init_soil_cn.py --strict --allow 0` exits 0 on
      the parameter set used for the pan-Arctic runs, or every flagged CMT is listed with `--allow`
      and a written reason confirmed by its calibrator.
- [ ] For every CMT whose `initshlwc`, `initdeepc` or `initminec` changed since its last calibration,
      `initsoln` was rescaled in the same commit (or the commit says why not). Compare with
      `--ref-rev <commit before the change>`.
- [ ] CMT06, 55, 31, 61 (and the watch item 32): the decision of Ben Maglio and Helene Genet (section 5)
      is recorded here, and the chosen `initsoln` is in the parameter file, with the eq runs redone
      for the affected CMTs.
- [ ] The start state (initial N) is documented as part of the equilibrium definition for each
      CMT (ORGN timescale ~10^4 yr).

## 5. Open question for Ben Maglio and Helene Genet

> In 99cb5928 ("adding CMT6 and 31 recalibrated for deepc") `initminec` went 43404 -> 175000
> (CMT06, CMT55) and 61545.5 -> 200000 (CMT31, CMT61, and the then bog copies 75/92), and CMT32 was
> added with 215000, while `initsoln` stayed at 2206 / 4138 / 7135. Since
> `Soil_Bgc::initializeState` gives every layer C:N = (shlwc+deepc+minec)/initsoln, the start C:N
> went 24.6 -> 84 (CMT06/55) and 22.8 -> 56 (CMT31/61). Was keeping `initsoln` deliberate (a high
> start C:N wanted for the deep column), or should `initsoln` follow C (about 7564 for CMT06/55,
> 10209 for CMT31/61)? And should CMT06 keep the CMT05 tussock init block from 842155d1, or get its
> own C and N init lines together?

This question has not been sent; it is for Elchin to decide whether and how to raise it.

## 6. Checker

`scripts/util/check_init_soil_cn.py` (read-only, Python 2.7/3, standard library only).

    python scripts/util/check_init_soil_cn.py                       # table for the work tree
    python scripts/util/check_init_soil_cn.py --ref-rev 99cb5928^   # + C:N before and restoring initsoln
    python scripts/util/check_init_soil_cn.py --strict --allow 0    # test: exit 1 if flagged
    python scripts/util/check_init_soil_cn.py --rev <rev> --cmts 6 31 --csv
    python -m doctest scripts/util/check_init_soil_cn.py            # parser self-test

Range defaults 8-40 (`--min-cn`, `--max-cn`); the reasoning is in the script docstring. Exit codes:
0 ok, 1 flagged with `--strict`, 2 parse failure.

## 7. Proposed CI hook (NOT enabled)

A cheap job that needs no build or data, e.g. `.github/workflows/param_checks.yml`:

```yaml
name: Parameter sanity checks
on:
  pull_request:
    paths: [ 'parameters/cmt_bgcsoil.txt', 'scripts/util/check_init_soil_cn.py' ]
jobs:
  init-soil-cn:
    runs-on: ubuntu-22.04
    steps:
      - uses: actions/checkout@v4
      - run: python3 -m doctest scripts/util/check_init_soil_cn.py
      - run: python3 scripts/util/check_init_soil_cn.py --strict --allow 0
```

It would fail today (CMT06/31/55/61), so it should only be enabled once section 5 is decided, or
first with the four CMTs in `--allow` as a ratchet that blocks new cases. Alternatively the same
command can go into `tests/regression` as a pre-run step.


## 6. Applied change (branch `feat/init-cn-apply`, not pushed)

Approved by Elchin Jafarov, 2026-12-16 20:26 ET ("go with new proposed values, do not email, make sure backed by
literature"). Reading A of section 3 was adopted: the deliberate deep-C pools stay, `initsoln` is rescaled.
Only `parameters/cmt_bgcsoil.txt` changed (the `initsoln` line of four blocks; C pools and every other file untouched).
No email was sent. Nothing pushed. Production branch `v5q-gpp-fleaf2` untouched.

| CMT | commit | initsoln before -> after | start C:N before -> after |
|---|---|---|---|
| 06 Wet sedge tundra | bcf2a731 | 2206 -> **7564** | 84.2 -> **24.6** |
| 31 Boreal Bog | bcf2a731 | 4138 -> **10209** | 56.3 -> **22.8** |
| 55 Arctic Fen (identical copy of the CMT06 block) | c966af46 | 2206 -> 7564 | 84.2 -> 24.6 |
| 61 Scotty Creek Bog (identical copy of the CMT31 block) | c966af46 | 4138 -> 10209 | 56.3 -> 22.8 |
| 32 Boreal Fen | - | 7135 (unchanged) | 38.0 (unchanged, passes the 40 limit) |

The CMT55/61 copies are a separate commit so they can be dropped on their own; the strict check needs them (or `--allow 55 61`).
Checker: `python scripts/util/check_init_soil_cn.py --strict --ref-rev 99cb5928^ --allow 0` -> 39 CMTs, **0 flagged, exit 0**
(after commit bcf2a731 alone: 2 flagged, CMT55 and 61, exit 1). Without `--allow 0` CMT00 (43.5, legacy bare ground) is still flagged.

### 6.1 CMT32 left unchanged
The change proposed for CMT32 (15121) would restore the C:N 17.9 of the source fen block. The literature below puts fen and bog peat
below 50 cm at 20-30 (Wang et al. 2015; Loisel et al. 2014 mode 25), so 17.9 is below, and the present 38.0 above, that band; neither
is clearly better, and 38.0 passes the check. The start value is C-mass weighted over a column that is 79 % mineral C, so no published
single number applies. CMT32 stays a watch item for its calibrator.

### 6.2 Literature support (all quantities read from the papers' text or abstract this session; DOIs resolved)
Whole-profile start C:N here is C-mass weighted and 94 % (CMT06) / 86 % (CMT31) of the column C is the mineral pool, so mineral and deep
organic C:N dominate; surface horizons are higher.

| Source | Setting | Measured C:N / N | Use here |
|---|---|---|---|
| Wu, Chen, Jelinski, O'Connor, Kling & Cardenas (2026), Arctic Science, doi:10.1139/as-2025-0082 | 234 active-layer samples, Toolik / Arctic Foothills, Alaska | all samples 22.7; acrotelm 37, catotelm 17.2, mineral-catotelm 14.6, mineral 23.5; **sedge vegetation 37.1**, tussock 19.3, heath 23.3; stock 40.3 kg C m-2 / 3.12 kg N m-2 (ratio 12.9) | CMT06 (wet sedge, Imnavait/Toolik): 24.6 is inside; 84.2 is far outside |
| Harden, Koven, Ping et al. (2012), Geophys. Res. Lett. 39, L15704, doi:10.1029/2012GL051958 (C:N 22-27 for Turbels as quoted by Wu et al. 2026; abstract: 436 PgC with 29 PgN newly thawed by 2100, ratio 15) | Gelisols to 3 m, northern circumpolar | Turbels 22-27 (second-hand); 15 for thawed stock | CMT06, CMT31 (permafrost column) |
| Post, Pastor, Zinke & Stangenberger (1985), Nature 317, 613-616, doi:10.1038/317613a0 (values second-hand, quoted by Wu et al. 2026) | Global soil N, tundra | moist tundra 18.3, wet tundra 18.4 | CMT06 lower bound |
| Wang, Moore & Talbot (2015), Global Biogeochem. Cycles 29, 113-121, doi:10.1002/2014GB005000 | > 400 peat profiles, Ontario bogs, fens, swamps | vegetation and litter > 40; **22-29 below 50 cm**; about 18 Pg N in northern peatlands | CMT31 (bog), CMT32 (fen) |
| Loisel et al. (2014), The Holocene 24, 1028-1042, doi:10.1177/0959683614538073 (accepted-manuscript text; check the final for the exact numbers) | 268 peat records, 215 sites, north of 45 N | C/N 12-217, mean 55 +/- 33, mode 25 (non-Sphagnum); Sphagnum highest; 45 used for the N pool (about 9.7 Gt N) | CMT31 surface peat higher, deep peat about 25 |
| Weintraub & Schimel (2003), Ecosystems 6, 129-143, doi:10.1007/s10021-002-0124-6 | tussock, shrub and wet meadow soils, Toolik | context only; no C:N extracted | none |
| Hobbie & Gough (2002), Oecologia 131, 453-462, doi:10.1007/s00442-002-0892-x; Mack et al. (2004), Nature 431, 440-443, doi:10.1038/nature02887; Ping et al. (2008), Nature Geosci. 1, 615-619, doi:10.1038/ngeo284 | Toolik / North Slope soils | opened; no C:N number extracted (Mack et al. only note a low deep-soil C:N qualitatively) | context only, **unverified as numeric support** |

Comparison with the implied start C:N:

- **CMT06**: 24.6 (new) vs measured 17-37 by horizon, 22.7 all samples, 22-27 Turbels; the old 84.2 is more than twice the highest measured
  value (sedge acrotelm 37).
- **CMT31**: 22.8 (new) vs 22-29 deep peat (Wang et al.), mineral 15-24; the old 56.3 sits only in the range of surface Sphagnum peat
  (Loisel mean 55), which is a few cm of a 5 m column, not a whole-profile mean. A uniform start cannot reproduce the surface-high /
  deep-low gradient; the model develops it itself (section 6.3).
- Not found: a published measurement for CMT31 as such (the CMT is a generic boreal bog with Sphagnum, evergreen shrub, sedge and deciduous
  shrub PFTs, and its block is the CMT61 Scotty Creek copy); the Ontario peat data of Wang et al. is the nearest numeric support. Genet's
  and Maglio's own measured values for the 99cb5928 recalibration were not available, so this is literature plausibility, not a replacement for their confirmation.

### 6.3 Sanity runs (n = 1, new output dirs, 4 cores, 0.24 core-h)
`~/tem-dev/initcheck/sanity_20261216/{C06,C31}_{old,new}`: binary `hg_t2/bins/binP29CNN` (md5 31830e91...), the section 62 F1 / section 69 config (pr 100 + eq 1000, one cell),
parameters = the INIT_P1 site copy with the four init lines set as in this branch. CMT31 runs use the Toolik cell with its vegetation class forced to 31
(tundra climate, boreal bog parameters; norg file has no CMT31 block) and are only a start-N / C:N check, not a bog calibration.

| run | initsoln | ORGN start (eq y0), g N m-2 | C:N eq y0 | C:N yrs 0-9 | C:N top 5 layers yrs 0-9 | C:N yrs 990-999 (column / top 5) | soil C y0 -> end |
|---|---|---|---|---|---|---|---|
| CMT06 old | 2206 | 2207 | 83.9 | 83.0 | 83.0 | 49.4 / 61.2 | 185194 -> 115416 |
| CMT06 new | 7564 | 7565 | 24.5 | 24.2 | 24.6 | 15.7 / 32.0 | 185064 -> 119995 |
| CMT31 old | 4138 | 4139 | 52.5 | 42.7 | 53.3 | 25.5 / 26.9 | 217199 -> 120865 |
| CMT31 new | 10209 | 10209 | 21.2 | 17.3 | 22.0 | 11.3 / 19.7 | 216810 -> 121934 |

Read-out: the start N is the intended 7565 / 10209 g N m-2 and the start C:N is 24.5 / 21.2 (not 84 / 52). The old CMT06 arm reproduces the section 69 eq end (column 49, deep layers 45-53).
**Caveat for Elchin:** in every arm the soil C pool falls by 35-45 % during eq (about 185 -> 118 kg C m-2, the 5 m `initminec` is not an equilibrium value
for this model and climate) while organic N is conserved, so with the new N the end-of-eq C:N of the deep mineral layers is 10-14 (CMT31 new 10.3, CMT06 new 13.9),
below the measured mineral 15-24, while the top three layers end at 35-41 (inside the 37 acrotelm / >40 litter values). That is what section 69 predicted for an N-rich start (end = f(start));
it points at the initial C pools (the 99cb5928 deep `initminec`), not at the new initsoln. Eq must be redone for CMT06/55/31/61 before any run that depends on their start state.
Figure: `docs_src/figures_hg_t2/hg_t2_fig_initsoln_apply_before_after.png`; data `docs_src/nextract/initcheck/data/initsoln_sanity.json`; script `mkfig_initsoln_apply.py`.

![initsoln before/after](figures_hg_t2/hg_t2_fig_initsoln_apply_before_after.png)
