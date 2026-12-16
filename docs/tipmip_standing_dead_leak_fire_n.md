# TIPMIP: standing-dead to woody-debris leak (standing_dead_leak_fix) and yearly fire N outputs

Branch tipmip-standing-dead-leak, based on 304b47b5 (tipmip-cmt50-thin-org-nanfix: front_order_guard). TEM-dev, 2026-12-16.
Both changes were approved by Elchin on 2026-12-16 (W2 decisions: "Yes, default-off switch with tests, on the TIPMIP branch" and
"Yes, fix or add them" for the fire N outputs). This is a local commit only and is not pushed. It is meant to be stacked on the moss/lichen
cap fix branch later.

## A. Standing-dead leak

### What Calibration-expert saw
closure_w2b.py on the W2 moss runs (calib-elchin-2 ~/tem-dev/moss_w2) gives exit 3 (MODEL_LEAK) for 51 of 69 members. After a fire, woody
debris (DWDC) keeps getting the monthly standing-dead fall after DEADC has reached 0, until the next fire. In fire cells this creates
2-63 gC m-2 yr-1 (median about 7% of GPP). The created C only feeds DWDC and its respiration (RHDWD, RECO). It does not reach SOM.

### Where it is
At 304b47b5 it is in src/Vegetation_Bgc.cpp:318-349, the legacy (fire_c_bookkeep_fix 0) branch of Vegetation_Bgc::prepareIntegration():

- The branch sets bd->m_v2soi.d2wdebrisc/d2wdebrisn only while mthsdist < 108 and deadc0 > 0 (l.318-342).
- The else branch at l.343-349 (mthsdist >= 108) zeroes DEADC/DEADN but does **not** reset m_v2soi.d2wdebrisc/n.
- So the last fall of the 9-year window (deadc0/108 per month, which is non-zero whenever DEADC is still > 0 in month 107, the normal case)
  stays in m_v2soi.
- Soil_Bgc::prepareIntegration() (Soil_Bgc.cpp:1819-1822) copies it to Soil_Bgc::d2wdebrisc/n every month, and deltastate() adds it to
  WDEBRISC (l.2569) and WDEBRISN (l.2881-2883). The result is C and N with no source until the next fire resets deadc0.

A second, smaller N issue is on the DWD side (Soil_Bgc.cpp:2881). WDEBRISN gets the fall only when WDEBRISC > 0 at the start of the month.
In the first fall month after a fire that burned all DWD (fire_dwd_combust_frac 1 in TIPMIP) the C is added but the N is dropped.

The existing fire_c_bookkeep_fix (WORK_NOTES_fire_balance.md) already includes this reset (its item i). It also changes the restart fire
state and the burn emissions, which the TIPMIP config does not want (it runs fire_c_bookkeep_fix 0). The new switch carries only the
leak fix.

### Fix: model_settings.standing_dead_leak_fix (0/1, code default 0 = legacy, bit-identical)
With 1 (and fire_c_bookkeep_fix 0):

- The fall to woody debris is set **every month**: fc = min(deadc0/108, DEADC) and fn = min(deadn0/108, DEADN) inside the window, else 0.
  It is never more than the pool, and it is 0 once the pool is empty.
- At the end of the window (mthsdist >= 108), what is left in DEADC/DEADN falls to DWD instead of being deleted. In practice this is only
  round-off, or a pool whose deadc0 is unknown.
- Soil_Bgc: the N fall enters WDEBRISN also when WDEBRISC is 0 at the start of the month.
- Inside the window the amounts are exactly the legacy ones (a unit test checks this month by month).
- With fire_c_bookkeep_fix 1 the bookkeeping branch is used and the switch has no effect on the vegetation side.
- The key is parsed in ModelData (integers 0/1 only, anything else FATAL) and passed to Vegetation_Bgc and Soil_Bgc in Cohort.

Config change needed to use it: add "standing_dead_leak_fix": 1 to model_settings of the TIPMIP config (a copy). No config or parameter
file is edited on this branch.

## B. Fire N outputs (BURNVEG2AIRN = 0)

**Cause.** Accumulation is fine: WildFire sets fd->fire_v2a.orgn = comb_vegn - reta_vegn (WildFire.cpp:446) and the monthly record
year_fd[m] holds it. The problem is the *yearly* NetCDF output (Runner.cpp at 304b47b5):

- BURNVEG2AIRN (l.1710), BURNVEG2DEADC/N (l.1736, 1762), BURNVEG2SOILABVC/N (l.1788, 1814), BURNVEG2SOILBLWC/N (l.1840, 1866) and ROLB
  (l.6041) wrote cohort.fd->....
- cohort.fd is cleared at the end of every month (Cohort.cpp:1741-1742, year_fd[midx] = *fd; fd->clear()), so the yearly value was always 0.
- BURNVEG2AIRC, BURNSOIL2AIRC/N, BURNAIR2SOILN and BURNTHICK already summed year_fd over the 12 months, which is why they were right.
- The monthly outputs (year_fd[month]) were already right.

**Fix.** A helper fire_year_sum(year_fd, field) in FireData.h sums the 12 monthly records in month order, the same order as the
BURNVEG2AIRC loop. The 8 yearly outputs above now use it. Only these output files change; no model state changes, so this needs no switch.
The W2 spec writes the BURN* variables yearly, so they now carry the real values. In the TIPMIP production spec
(output_spec_tipmip_monthly_fire.csv) BURNVEG2AIRN and the other N fire fluxes have no Yearly/Monthly flag at all, so to get them there
the spec copy needs "m" on BURNVEG2AIRN, BURNVEG2DEADN, BURNVEG2SOILABVN and BURNVEG2SOILBLWN. That is a config change, not made here.

## Tests

tests/unit/test_standing_dead_leak.cpp has 8 new cases:

- switch defaults 0 in ModelData, Vegetation_Bgc and Soil_Bgc; 0/1 accepted; 2, -1, 0.5 and "1" are FATAL;
- the legacy leak is reproduced: 60 months after the window, 60 x d0/108 of C and N still flow from an empty pool;
- switch on:
  - the window amounts are identical to legacy;
  - the fall is never more than the pool;
  - DEADC + fall is conserved every month, and C and N are conserved over 168 months;
  - the fall is 0 after the window;
- a pool smaller than the schedule falls once, then nothing;
- the remainder at mthsdist >= 108 falls (legacy deletes it);
- switch on with fire_c_bookkeep_fix 1 gives the same result as fire_c_bookkeep_fix 1 alone;
- DWD N: with WDEBRISC = 0 the N fall reaches WDEBRISN with the switch on (legacy drops it); with DWD present both paths are identical;
- yearly fire fluxes: the Cohort monthly cycle (year_fd[m] = fd; fd.clear()) leaves fd at 0 in a fire year, while fire_year_sum returns the
  fire-month values of all 8 fields and equals the existing BURNVEG2AIRC loop.

Full unit suite: **621 test cases, all pass** (613 before + 8 new). The 8 failing assertions are the known xfail ones, the same as at
304b47b5.

## Model runs (calib-elchin ~/tem-dev/standing_dead_fix, every run n = 1)

Runs are full single-cell spins (-p 100 -e 2000 -s 200 -t 40) with the TIPMIP MIROC batch inputs and parameters_respin_cfall040.
model_settings are as in the TIPMIP fixes config (nonvasc_leafc_cap 1, front_null_guard 1, swe_cap_mm 0, fire_c_bookkeep_fix 0). Fire is
only on in tr, from the explicit WIEMIP fire file, with Reburn. The output spec is the W2 transient set with all BURN* variables yearly.

Cells:

| cell | CMT | tr fires | standing dead? |
|---|---|---|---|
| b16 53.75N 93.25W | 69 | year 6 | yes |
| b34 57.75N 112.75W | 69 | year 23 | yes |
| b16 53.75N 96.75W | 31 | years 2 and 31 | no |
| b16 53.75N 102.25W | 55 | years 11 and 31 | no |
| b16 53.75N 94.25W | 69 | no fire | - |
| b34 57.75N 157.25W | 05 | none burned in the 40 tr years | - |

Binaries: 304b47b5 (base) and this branch (switch 0, switch 1, and the key absent for one cell).

### Byte-identity, switch 0
Raw byte compare of every variable in every output file (70 files, 406 variables per run: restart-pr/eq/sp/tr, run_status and all
yearly/monthly/daily outputs; total_runtime excluded):

- **Base vs switch 0:** identical in all 6 cells, except the yearly fire outputs fixed in B. Those are BURNVEG2AIRN and
  BURNVEG2SOILABVC/N and BURNVEG2SOILBLWC/N in the 4 burned cells, plus BURNVEG2DEADC/N in the 2 cells with standing dead. All restarts and
  all state and flux outputs are byte-identical, so the output fix does not touch state.
- Switch 0 vs key absent (b16 96.75W): identical.

### Switch 1
- Cells without standing dead, and the no-fire cells: byte-identical to switch 0.
- The two cells with standing dead differ only in DWDC, DWDN, RHDWD, RECO and restart-tr (in restart-tr only the variables wdebrisc and wdebrisn).
- **SOC, VEGC, DEADC, N pools and every other output are byte-identical**, so soil C change = 0. This confirms the leaked C never reached SOM.

**Carbon closure.** For fire-free tr years, residual = d(SOC + VEGC + DEADC + DWDC) + RECO - GPP (+ = C created). These are the same
terms as closure_w2b.py, which gives the same raw residuals.

| cell | switch 0: mean / max residual (g C m-2 yr-1) | C created over tr | switch 1: mean / max abs residual |
|---|---|---|---|
| b16 53.75N 93.25W (CMT69, fire yr 6) | 40.2 / 62.5 | 1527 g | 0.00001 / 0.0006 |
| b34 57.75N 112.75W (CMT69, fire yr 23) | 1.95 / 10.0 | 74 g | 0.0001 / 0.0012 |
| b16 53.75N 96.75W (CMT31) | -0.0015 / 0.017 (no leak) | 0 | same (identical) |
| b16 53.75N 102.25W (CMT55) | -0.003 / 0.024 (no leak) | 0 | same (identical) |

- In the year-6 cell the leak is 62.5 g/yr from year 16 on (window end) to the end of the run, about 23% of GPP in those years.
- closure_w2b.py on these runs gives exit 3 with switch 0 (C_leak_total 1465 g and 64 g), the same signature as W2.
- With switch 1 its *raw* residual closes (mean 1e-5, max 0.0006 g). Its verdict line then says ACCOUNTING_FAIL, because it still subtracts
  a leak it infers from the DEADC series. **closure_w2b needs to skip the leak attribution for runs with standing_dead_leak_fix 1.**

**Woody debris and fluxes, switch 1 minus switch 0:**

| cell | end-of-tr DWDC | RHDWD over 40 yr | RECO over 40 yr |
|---|---|---|---|
| CMT69 year-6 cell | 185.5 -> 0.0 g m-2 (peak 175 at the end of the fall) | 1905 -> 563 g | -1342 g |
| CMT69 year-23 cell | 55.2 -> 8.8 g m-2 | - | -28 g |

![standing dead and DWD](figures/tipmip_standing_dead_leak/dwd_pools.png)

![closure residual](figures/tipmip_standing_dead_leak/closure_residual.png)

**N.** No N inputs or losses in this setup (NINPUT = NLOST = 0).

- Fire-free N residuals are small either way: mean -0.08 gN/yr with switch 0 and -0.13 with switch 1 in the year-6 cell.
- Switch 1 makes the residual slightly more negative. The DWD respiration N loss (Soil_Bgc.cpp:2883, fixed by the existing
  dwd_n_leak_fix) is no longer masked by the leaked N.
- An extra run in the year-6 cell with switch 1 + dwd_n_leak_fix 1 + deadroot_n_route_fix 1 (existing switches) closes N exactly: 0.000
  in fire-free years and 0.00 in the fire year, with C still closed. So the remaining N gaps are those two known legacy terms, not this
  branch.

**Fire N outputs.** BURNVEG2AIRN was 0 in every fire year with 304b47b5. Now:

| cell | fire year | BURNVEG2AIRN (g N m-2) | fire-year N residual (g N m-2) |
|---|---|---|---|
| CMT69 year-6 cell | 6 | 7.40 | -10.09 -> -2.68 |
| CMT69 year-23 cell | 23 | 5.61 | -6.91 -> -1.29 |
| CMT31 cell | 2 / 31 | 0.06 / 1.47 | -0.07 / -4.14 -> -0.01 / -2.67 |
| CMT55 cell | 11 / 31 | 0.57 / 0.86 | -0.79 / -1.63 -> -0.21 / -0.76 |

The remaining fire-year N residual equals BURNVEG2SOILBLWN in each case (e.g. 2.68 gN). That is the fire-killed root N, which legacy routes
to SOMCR (a C pool), so it leaves the N budget. deadroot_n_route_fix 1 closes it, as the extra run shows.

![fire N output](figures/tipmip_standing_dead_leak/fire_n_output.png)

## Notes and not done
- Vegetation_Bgc::d2wdebrisc/d2wdebrisn (the class members used in deltastate(): del_vegs.deadc = d2wdebrisc) are never assigned in this
  code. The closure shows DEADC does not drift in these runs, so they are effectively 0. They are left untouched to keep switch 0
  bit-identical.
- Not run: HPC-bot's domain, or the W2 moss members themselves (W2 is Calibration-expert's job on calib-elchin-2). The runs above are 6
  cells, 40 transient years.
- Run tools, the output spec copy, the analysis JSON and logs are on calib-elchin in ~/tem-dev/standing_dead_fix (tools/run_cell.py,
  tools/cmp_runs.py, tools/analyze.py, outspec_sdl_yearly.csv, analysis.json, cmp_results.json).
