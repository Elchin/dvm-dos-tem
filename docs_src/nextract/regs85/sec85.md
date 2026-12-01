# §85 RMODE, EQ, HAND (Elchin approved, widget t304s2524; local only, nothing adopted, nothing pushed)

Branch feat/hg-nextract, VM calib-elchin. Times ET. Rules kept: vm.sh only, no rm in any form (mv to `_aside/`), no push, no adoption, repo `parameters/` never edited (everything in new site dirs / copies), n <= 75, <= 4 cores, -j1/-j2, no output or restart overwritten.
Ledger (core-h = sum WALL/3600 over `out/N2_T_R85_*.time`): **RMODE 0.0111 / 0.03, EQ 0.1170 / 0.12, HAND 0.0017 (nominal 0: seconds of CSV analysis on existing output + gate85 test), total 0.1298.**
Calibration-expert guidance (parent steering 2:11 PM ET) is followed: BNF cut only through `bnf_asym`, deposition unchanged, `bnf_avln_cap` off, net_raw primary, scoring rule written as a PROPOSED pre-registration, missing DON/ORGN loss logged as a structural limitation, restart reading order climate index -> snow state -> running means/memory.

## Summary
* **RMODE (item 1).** `n_rescale_mode` (0 = legacy, 1 = limit immobilising layers by their own AVLN, never scale positive layers) implemented default-off in `include/RescaleMode.h` + `Soil_Bgc::deltan` + `ModelData` parse. 30 unit cases / 2265 assertions pass. Identity-off: key absent and explicit 0 byte-identical to binR83b (17 of 18 files; the 18th, `run_status.nc`, differs only in the wall-clock `total_runtime` field). No scored runs.
* **EQ (item 2).** Full F1 eq rebuild from scratch (pr100 + eq500, then +1310 = 1810 yr) with `bnf_asym` 0.6 -> 0.15. **The rebuild does not close the gate and does not fix net min:** gain/NINPUT rises 0.218 -> 0.334, ORGN drift +0.545 -> +0.220 %/100 yr (N passes), soil C drift -0.497 -> -0.621 (C now FAILS), NPP falls 123 -> 101 (-18 %), AVLN 0.381 -> 0.118. Net min (L1-5) raw 0.056 / post 0.066 against 0.42 (baseline 0.096 / 0.100). Do not read this as convergence.
* **HAND (item 3).** Code reading plus the existing daily CSVs: the climate index and the file hand-over are ruled out; the state that differs is first visible on day 59 as a constant 0.24 per mille offset in radiation-driven snow sublimation. The first physical divergence is NOT pinned to a variable; ranked candidates, a 0.005 core-h decisive experiment and a fix proposal are below (nothing implemented).
* **Closure (item 4).** `src/init/gate85.py` reports gain, gain/NINPUT, accumulation vs gain and the closure residual next to the drift gate for every arm. Reporting rule proposed below.

## 1. RMODE: `n_rescale_mode` (cap 0.03, used 0.0111)

Design (as proposed in sec84 section RESC):
* New header `include/RescaleMode.h`: `namespace resc { inline int mode; parse(...) }`, same pattern as `WinterNmin.h`. No `ModelData.h` layout change, so only `Soil_Bgc.cpp` and `ModelData.cpp` recompile. `ModelData(Json)` always assigns `resc::mode`, so an absent key resets it to 0. The value must be integer 0 or 1 (strict: 2, -1, 0.5, true and "1" are FATAL).
* Mode 1 in `Soil_Bgc::deltan`, right after the `dg_*` diagnostic line: `totnetnmin = limitImmobilisation(netnmin, tmp_sois.avln, numsl, n_extract_tau)`. Layers with net < 0 get `-limitedExtraction(-net, avln_i, tau)`; layers with net >= 0 are untouched. The legacy `rescaleNetNmin` call is skipped. The leaching cap `avlnlost <= RHS` is kept; below 0 it is set to 0. Mode 1 does not need `n_extract_limiter` (F1 runs have it 0 because `n_org_uptake 1` forbids it).
* Mode 0 executes exactly the legacy code path.
* Caveat found in the unit fixture: `getNimmob` makes demand proportional to a layer's own AVLN, so the own-AVLN limit rarely binds in the real model (a layer with AVLN 0.001 has raw net about +5e-6). It binds in the fixture (raw net about -16, cap A/tau = 2). The dominant legacy effect was the AVLN-budget rescale (RESC: 13-24 % of layer-months altered), which mode 1 removes. Consequence: mode 1 will mostly let immobilisation through at the raw value.

Tests (`tests/unit/test_n_rescale_mode.cpp`, 7 cases; run together with the 23 earlier winter_nmin/Soil_Bgc cases = 30 cases / 2265 assertions, all pass): identity-off (key absent or 0 parses to 0; mode 0 reproduces the legacy rescale in four fixture cases); mode 1 has no column rescale and limits immobilising layers by their own AVLN, layers with net >= 0 untouched; mode 1 equals mode 0 when the legacy check does not trigger and nothing is limited; an immobilising layer cannot demand more than AVLN / tau (net = -A/tau = -2.0, tau 1 gives -0.4); ORGN + AVLN conserved over the column (d(ORGN) + d(AVLN) = -leached N); the `limitImmobilisation` helper is pure; strict validation (integer 0 or 1 only).

Identity-off (4-year `tr`, 4 sites): A = binR83b, B = binR85 key absent, C = binR85 `n_rescale_mode` 0, D = binR85 mode 1.
| pair | result |
|---|---|
| B vs A, C vs A | 17 of 18 output files byte-identical; `run_status.nc` differs only in wall-clock `total_runtime` (whole seconds, 0 vs 1), not model output |
| D (mode 1) | exit 0, differs in 16 files (smoke only, not scored) |

Build: binR85 md5 `5c0273eff136ea69d6e6efd10501a935`.

## 2. EQ: F1 eq rebuild with total N input 0.15 (cap 0.12, used 0.1170)

Exactly what changed (site copies `N2_T_R85_E_A` / `E_B`, copied from `N2_T_R81_S_FA`; repo `parameters/` untouched):
| key | F1 baseline | rebuild |
|---|---|---|
| `bnf_asym` (model_settings) | 0.6 | **0.15** |
| `bnf_scheme`, `bnf_const` | 3, 0.0 | unchanged |
| `bnf_avln_cap` | absent | absent (off) |
| deposition | 0 | unchanged (0) |
| `bageq_diag` | 0 | 1 (output only) |
| `output_nc_eq` | as written | only (lean spec), `restart_from` "" (A) |
| `n_rescale_mode` | n/a | absent (legacy) |
Measured: BNF = NINPUT = 0.1500 exactly, deposition 0.

Protocol (no scored restart reuse, outputs never overwritten): segment A = `-p 100 -e 500` from scratch with binR81 (124.34 s, 0.0346 core-h); segment B = `TEM_EQ_FROM_RESTART=1 -e 1310` from a copy of A's `restart-eq.nc` (md5 `050b22da...`) plus the nstarve sidecar, exit 0, 286.09 s; total eq 1810 yr. Baseline probe `N2_T_R85_E_BL` (F1 eq +25 yr from a copy of the S_FA restart, `bageq_diag` 1, binR81, years 5-24 scored, 5.18 s) supplies the baseline raw net min, which did not exist for the eq stage. `an85e.py` 5.08 s.

Gate = an82f/an84b gate (L1 layer-count test; L2 last 100-yr window |soil C drift| <= 0.5 and |soil N drift| <= 0.5 %/100 yr; drift = OLS slope x 100 / mean) plus closure columns. Baseline = F1SPIN chain (R78_FA 1000 + S_FA 500 + F 310 yr).

| window (eq yr) | quantity | baseline | rebuild |
|---|---|---|---|
| 1711-1810 | NINPUT | 0.6000 | **0.1500** |
| | NLOST | 0.4691 | 0.0999 |
| | gain = NINPUT - NLOST | 0.1309 | 0.0501 |
| | gain / NINPUT | 0.218 | **0.334** |
| | ORGN drift %/100 yr | +0.545 | +0.220 |
| | soil N drift (ORGN + AVLN) | +0.545 | +0.220 |
| | soil C drift | -0.497 | **-0.621** |
| | AVLN | 0.381 | 0.118 |
| | VEGNTOT | 6.976 | 5.758 |
| | NPP | 123.2 | 101.2 |
| | closure residual mean / max abs | -3e-6 / 2.5e-4 | 5e-6 / 2.5e-4 |
| | L1 | pass | pass |
| | L2 C (<= 0.5) | pass (marginal) | **FAIL** |
| | L2 N (<= 0.5) | FAIL | pass |
| | **gate** | FAIL | **FAIL** |
| 901-1000 | gain / NINPUT, ORGN drift, soil C drift | 0.191, +0.497, -2.038 | 0.304, +0.208, -2.087 |
| 1401-1500 | gain / NINPUT, ORGN drift, soil C drift | 0.213, +0.549, -0.855 | 0.327, +0.224, -0.991 |
| 1-100 / 101-200 | gain / NINPUT | 0.203 / 0.180 | 0.273 / 0.260 |
| all windows | gate | FAIL | FAIL |

The N budget closes every year in both chains (closure residual max 2.5e-4 g N m-2 yr-1, numerical only).

Net min (g N m-2 yr-1; **net_raw is the primary legacy figure, post-rescale beside it**; L1-5 means il < 5):
| run | years scored | L1-5 raw | L1-5 post | all layers raw / post | layer-month classes (down / flipped / same / up / zeroed) |
|---|---|---|---|---|---|
| rebuild (E_B stage yr 1210-1309) | 100 | **0.0562** | 0.0660 | 0.0554 / 0.0663 | 295 / 78 / 1740 / 23 / 61 (all 61 zeroings Oct-Dec); shoulder months 51 of 1058 changed |
| baseline probe (BL, yr 5-24 after yr 1500) | 20 | **0.0958** | 0.1002 | 0.0960 / 0.1007 | 53 / 15 / 368 / 5 / 6 |
| target (not changed) | | 0.42 | | | |
Both are far below 0.42. Net min fell by 41 % with the lower input (raw 0.096 -> 0.056): less BNF means less AVLN and less mineralisation, so the input lever pushes the target further away. The winter months (Jan-Apr, Nov-Dec) are zero in both.

Interpretation (as recorded, not a claim of convergence): the loss follows AVLN, not the input (NLOST 0.47 -> 0.10 when the input falls 75 %), so the fraction lost is nearly constant (0.78 -> 0.67 of input); gain/NINPUT rises and the C drift worsens as NPP falls 18 % and still adjusts (NPP 126 in yr 1-100 -> 101 in yr 1711-1810: not yet in equilibrium). The window gate cannot distinguish "converged" from "slow", which is why the closure reporting below was added.

Figures 166 (`hg_t2_fig166_r85_bnf015_rebuild.png`): N input and N lost, ORGN change, gate and closure bars, monthly net min raw / post. Data: `data/an85e.json`, `data/an85g.json`.

## 2b. PROPOSED pre-registration of the scoring rule (for Elchin to lock BEFORE any result is scored)

PROPOSED (not locked, no result scored under it):
1. Legacy runs (`n_rescale_mode` 0, the existing rescale): score **net_raw** (pre-rescale) L1-5 net N mineralisation, with net_post printed beside it.
2. `n_rescale_mode` 1 runs: score the model output (net, which equals post) directly, with net_raw printed beside it.
3. Target stays **0.42** g N m-2 yr-1 (L1-5, annual), measured over a 100-yr stage window of an eq run that passes the L1 test; the rebuild windows above are not scored under it.
4. Every scored run must also show the gate + closure block (section 4) and the actual NINPUT, BNF and deposition.
5. Known structural limitation, logged, no model change: DON/ORGN loss is missing (leaching and gaseous loss act on AVLN only), and the winter and thaw-season release has no microbial-biomass N pool. These bound what an N-input change can do.

## 3. HAND: eq -> sp restart hand-over (code reading, nominal 0; seconds of CSV analysis disclosed)

Reading order as instructed.

**(1) Climate-year index / cycle offset: ruled out.** `Runner::run_years` (src/Runner.cpp 65-95) uses `prepare_daily_driving_data(iy % 30, stage)` for sp and `iy` for eq/pr, with `iy` starting at 0 in both the in-process and the restart path. Data: energy/water/moss CSVs of the §83 union sp200 from the restart vs X3's in-process sp: all forcing columns (rain, snow, doy) are identical for days 0-58; the first water difference is on day 59.

**(2) Snow state and thermal bookkeeping.**
* The in-process path ALSO goes through the restart file (TEM.cpp 812-833: `update_from_ncfile`, `verify_logical_values`, `set_state_from_restartdata`), so the file hand-over itself is not the difference. What differs is state that `set_state_from_restartdata` does not overwrite: leftover Cohort/EnvData/Ground/Soil_Env members, accumulators and statics, which are constructor defaults in a fresh process.
* `Ground::set_state_from_restartdata` rebuilds all layers; snow: dz, age and rho from the file; `Snow_Env` sets tem and ice only (liq 0, frozen 1); `snow.extramass` forced to 0 although `snwextramass` is written; LIQsnow is written but ignored.
* **Artifact, not physics:** the in-process row 0 differs from the fresh run only in `bsnow` (0 vs -6962458.4) and `rsnow` (0 vs 409475.9) of the energy CSV: `Soil_Env::set_state_from_restartdata` sets `enth_init_pending`/`enth_have_last` but does not reset the diagnostic bookkeeping accumulators `enth_bk_snow/water/layer/fire`. These are outputs only.

**(3) Running means and memory.** The restart carries `eetmx`, `unnormleaf`, `unnormleafmx`, `growingttime`, `topt`, `foliagemx` and the four 10-year queues (`eetmxA`, `unnormleafmxA`, `growingttimeA`, `toptA`); write and read order are consistent (index 0 newest; queue rebuilt in the same order; MISSING_D skipped). Monthly phenology (`Vegetation::phenology`) takes the CURRENT month's `ed->m_v2a.tran` as `eet`; LAI for the next month comes from `updateLai` (static LAI table or `sla * leaf C`), and the March daily snow radiation uses `swthfl = swdown * exp(-er * LAI)` and `fpcsum` from those. The BNF previous-year memory (`bnf_have_prev`, `bnf_prev_*`, `magic_puddle`, `puddle_ice`) exists in the union restart (written since §81) but not in X3's.

**Where it first shows (existing output, figure 167):**
* Water, day 59 (Mar 1; the day after a 15.0 mm snowfall on day 58): `snw_sublim` 0.07609207 vs 0.07611019, then `W_snow` / `swe` 115.922096209 vs 115.922078088. **From day 59 on, the sublimation ratio is exactly constant, 0.9997619 (1 - 2.38e-4), for all 22 checked days (59-80)**, so it is a multiplicative factor on the radiation term, not a snow-layer temperature effect (`getAlbedoVis` is 0.9 for tem < -10 and linear above, and tem changes daily). `getSublimation = rn * 0.6 * 86400 / (LHVAP + LHFUS)` with `rn = insw * (1 - albedo)` and `insw = swthfl * fpcsum + nirr * (1 - fpcsum)`: the factor is therefore in `swthfl` or `fpcsum` (LAI), or in the albedo through a first-layer property after the fresh snow, not in forcing.
* Energy day 60: `h0` -1137705055 vs -1137705048 (plus `h1`, `gtop`, `res`); moss day 60: `tem` -8.11677073 vs -8.11677076. `veg_tran`, `veg_evap`, `veg_sublim` are identical at day 59 (they may all be zero in March, so this does not rule LAI out).
* End of sp (200 yr): 31 of 63 restart variables differ (9 snow/soil thermal and water, 6 soil C and N pools, 6 vegetation state, 10 phenology/running memory). These are the consequence of a trajectory difference, not independent causes. The union restart additionally has 6 variables X3 lacks.

**Ranked candidates (the parent's order):**
1. Climate index: ruled out (data and code).
2. Snow state: restored layer properties after the Mar 1 snowfall (top layer age/density/albedo path) and the leftover non-restart Snow_Env/Ground members. Supported by the timing (the day after a snowfall); the constant ratio argues against a pure temperature or layer-count effect.
3. Running means and memory: LAI / `fpcsum` for the next month (set at the Feb DIMveg step from leaf C after the Jan BGC step) and the Jan phenology step, which depend on `m_v2a.tran` (EnvData monthly accumulator, a constructor default 0 in a fresh process but the previous Dec value in-process) and on the 10-year queues. The Mar 1 month boundary fits this.
Not pinned down: no variable was read at the point of divergence (no monthly LAI output exists in the stage-1 outputs).

**Proposal (not implemented).**
* Decisive experiment, about 0.005 core-h: union binary in-process `-p 100 -e 30 -s 1` vs a fresh process from the same restart with `-s 1`; a default-off debug env (e.g. `STAGE_DUMP=1`) in `Snow_Env::updateDailySurfFlux` and `Cohort::updateMonthly_DIMveg` dumping, on days 55-62 and at each month boundary of year 1: `swthfl`, `fpcsum`, LAI, leaf C, `unnormleaf`, `fleaf`, `m_v2a.tran`, top-layer tem/albedo/age/rho, and the `enth_bk_*` accumulators. Compare `restart-sp` after one year.
* Fix: add the identified leftover state to the restart (optional variable, written always, read only if present: the §81 `bnf_prev` / `magic_puddle` pattern) and/or reset the non-restart accumulators (`enth_bk_*`, EnvData monthly `m_*` fields) at stage start in `set_state_from_restartdata`.
* Tests: extend `test_restart_carry.cpp` and add an integration check that in-process eq -> sp equals a fresh start from the file for 1 yr (days 0-80 byte-identical daily CSVs).
* Until then, comparisons that start from a restart file stay valid (bit-identical build to build, §84); only the absolute trajectory differs from an in-process continuation.

Figure 167 (`hg_t2_fig167_r85_handover.png`): |W_snow difference| by day, per-mille sublimation difference by day (0 until day 58, constant -0.24 from day 59), end-of-sp differing restart variables by class. Data: `data/an85h.json`.

## 4. Gate reporting with N-budget closure (all arms from now on)

`src/gate85.py LABEL=SITE1+SITE2+... [--win A B] [--json OUT]` prints, per window (default last 100 yr), next to the drift gate:
* gain = mean(NINPUT - NLOST) and **gain / NINPUT**;
* accumulation dS/dt from the pools (S = ORGN + AVLN + VEGNTOT), which must equal the gain within the residual;
* closure residual res(t) = dS - (NINPUT - NLOST): mean and max |res|;
* PROPOSED labels: "closed" if |mean res| <= 1e-4 and max |res| <= 1e-3 g N m-2 yr-1 (bookkeeping closure only); turnover "converged" only if gain/NINPUT <= 0.05 (N output within 5 % of N input). A pool drift below 0.5 %/100 yr can hide gain/NINPUT of 0.2-0.3; the closure block makes this visible.
Check (0.5 s): F1SPIN gain/in 0.218, closed, drift FAIL, turnover not converged; BNF 0.15 gain/in 0.334, closed, drift FAIL, turnover not converged (matches an85e). Reporting rule proposed: every gate table in a section carries NINPUT, NLOST, gain, gain/NINPUT, accumulation, residual mean/max next to the soil C and N drift, L1 and the final status.

## Core-h

| item | cap | used | note |
|---|---|---|---|
| RMODE | 0.03 | 0.0111 | compile (2 files), 4 test compiles (v1-v4), identity-off 4 sites |
| EQ | 0.12 | 0.1170 | pr100+eq500 0.0346, +1310 0.0795, BL probe 0.0014, an85e 0.0014, checks |
| HAND | nominal 0 | 0.0017 | 3 CSV analysis passes (~4.6 s), an85h 1.4 s, gate85 0.5 s |
| total | | 0.1298 | |

## Slips (disclosed)
* `test_n_rescale_mode.cpp` compiled four times (v1 const-method error, v2 premise error: demand scales with AVLN, v3/v4 fixture and conservation fixes); the extra seconds are booked in RMODE (kept as `_aside/test_n_rescale_mode_v1.cpp`).
* The first commit (0ddb8952) carried a stale v2 of  (the wt copy had not been synced from the build dir b85, where v4 passed 30 / 2265); corrected in the follow-up commit (wt now byte-equal to b85, md5 0bb839e9...; the other four source files were already identical).
* HAND used 0.0017 core-h of analysis against a nominal 0; the `chkA` quick check (0.24 s) is booked in EQ.
* The baseline net min for the eq stage did not exist (no bageq in F1 eq); the 25-yr BL probe (0.0014 core-h run, about 0.002 with prep) was added inside the EQ cap, and it is a 20-yr window after yr 1500, not the same years as the rebuild window.
* `put81.sh` appends a trailing newline per chunk, so chunk md5s differ from the sources (installed files are verified by md5 after concatenation).
* The §83/§84 slips stand as recorded.

## Decisions for Elchin
1. **Lock the scoring pre-registration** (section 2b) before any result is scored; the legacy-run rule is net_raw primary.
2. **Adopt/lock `n_rescale_mode` 1 for a scored run?** A scored mode-1 eq rebuild costs about 0.07 core-h (with legacy `bnf_asym` 0.6 and with 0.15). Expect only a modest change: the own-AVLN limit rarely binds; the legacy AVLN-budget rescale is what mode 1 removes.
3. **N-input lever.** `bnf_asym` 0.15 fits the 0.10-0.25 prior but does not close the gate (C fails), cuts NPP by 18 %, and lowers net min (0.056 raw against 0.42). Decide whether to keep pursuing the input lever or move to the structural options (microbial-biomass N pool, DON/ORGN loss) before more eq rebuilds.
4. **Approve the decisive hand-over experiment** (about 0.005 core-h, debug env in `Snow_Env::updateDailySurfFlux` / `updateMonthly_DIMveg`) and then the proposed restart fix.
5. **Adopt gain/NINPUT plus the closure residual beside drift** in every gate report (gate85.py).
