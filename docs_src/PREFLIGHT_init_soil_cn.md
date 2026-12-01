# Pre-flight check: initial soil C:N (`initsoln` vs the initial C pools)

Status: **open, nothing applied.** No parameter has been edited. This note and the checker
`scripts/util/check_init_soil_cn.py` were added on the local branch `feat/init-cn-check`
(from `feat/hg-nextract` cad760e7). Cost: 0 core-h, no model runs.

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
