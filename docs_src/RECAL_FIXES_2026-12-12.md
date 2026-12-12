# Recalibration code fixes (2026-12-12): tran_fpc_legacy and the below-root N exit

Branch feat/recal-fixes, off production d72bf3c4 (v5q-gpp-fleaf2). Local commit only, not pushed.
Approved by Elchin Jafarov on 2026-12-12 at 11:16 ET (plan v1.1 + D1-D17, D4: default-off 28167031 switch; D5: leaching fixes on plus a default-off below-root exit with closure gates).
Both options are **new config switches, default off, bit-identical to d72bf3c4 when off** (shown below).

## 1. tran_fpc_legacy (commit 28167031 behind a switch)

model_settings.tran_fpc_legacy (integer 0/1, default 0; anything else is FATAL).

- 0 = current production (d72bf3c4): after Vegetation_Env::updateWaterBalance, per-PFT transpiration is multiplied by fpc, and the soil uptake weights (CLM3 eq. 7.81/7.82) use the plain sum of tran over PFTs with vegcov > 0.
- 1 = transpiration as before commit 28167031 ("Water fix 4/4"), i.e. as in master c0fa75cb: no tran *= fpc, and eq. 7.81/7.82 weights use tran*fpc.

Code: src/Cohort.cpp (three guarded spots), parsing in src/ModelData.cpp, declaration in include/ModelData.h.
Interaction: the older et_fpc_once_fix (S1, Vegetation_Env, default 0) is independent and unchanged.

## 2. Below-root N exit (n_belowroot_exit)

Problem (batch13_cause_NOTES, 2026-12-12): with the N-conserving fixes (n_rootless_fix 2, n_som_move_fix 1, n_nonvasc_extract 1) and fnloss = 0 in every CMT, the model has no N exit. AVLN that is mineralised below the roots (deep_carbon burial, rootless layers) builds up, and drainage leaching cannot reach it because it sits below the drainage zone (n_leach_fix 1 + n_leach_curn_fix 1 + fnloss 0.1 removed only 0.01-0.26 g N/m2/yr).

Design (Soil_Bgc::belowRootNExit, called once per month by Cohort::updateMonthly_Bgc right after the soil integration, soilbgc.afterIntegration()):

    dN_i = AVLN_i * fbelow_i * (1 - frozenfrac_i) * (1 - exp(-k/12))

- fbelow_i = fraction of soil layer i below zcut = max(zroot, draindepth); zroot = bottom of the deepest layer with frootfrac > 0 for any PFT with vegcov > 0 (0 if nothing is rooted); draindepth = the drainage depth that n_leach_fix leaching uses. So the exit never competes with plant uptake or with drainage leaching.
- (1 - frozenfrac_i): frozen water holds its N; fully frozen layers lose nothing.
- k [1/yr] = model_settings.n_belowroot_rate (default 0.1, range [0, 100]) or a per-CMT override model_settings.n_belowroot_rate_cmt, e.g. {"65": 0.5}. The per-CMT values are meant for calibration (k is a free parameter; it is not in the parameter files, so parameters/ is untouched).
- Mass-conserving: the same amount is taken from bd->m_sois.avln and the layer avln, added to bd->m_soi2l.avlnlost (so it is part of **NLOST** and of the N budget and closure), and reported separately in m_soi2l.avlnlost_brx / y_soi2l.avlnlost_brx as the new output **NLOSTBR** (g N/m2/time, monthly or yearly; it is part of NLOST, do not add the two).
- Lumped sink for deep losses the model does not resolve (lateral and deep subsurface DIN export, denitrification of deep nitrate). There is no published source for the lumped form; it is a calibration choice. It uses a first-order loss like TEM/CENTURY-type N loss terms.
- Off (0, default): belowRootNExit() is never called and avlnlost_brx stays 0, so the run is bit-identical.

**Output spec:** I did not edit config/output_spec.csv (standing rule: no in-place edits to config/). To write NLOSTBR, add this row to a copy of the spec:

    NLOSTBR,Below-root AVLN exit (n_belowroot_exit; part of NLOST),g/m2/time,,M,invalid,invalid,invalid,invalid,double,

Adding this row to the repo's config/output_spec.csv needs Elchin's OK.

## 3. Tests

**Unit tests** (tests/unit/test_recal_fixes.cpp, 4 new cases): defaults off; validation (0/1 integers only, rate in [0,100], per-CMT map keys must be CMT numbers, otherwise FATAL); belowRootExitLayers geometry (partial layer at zcut, frozen and partly frozen layers, negative AVLN, fraction clamp, nothing below the column); 12 monthly steps compound to exp(-k) and the pool plus the exported N equals the starting pool.
make unittest: 596/596 test cases pass. The 8 failed assertions are the existing known xfail/may_fail cases (climate svp, Richards, seb, stefan_water); none are new.

**System tests**: batch_13 cells x=0 and x=41 (CMT71), x=34 (CMT20), x=78 (CMT65) and x=79 (CMT3). Inputs are ~/tem-dev/wiemip_prod_default_diag_20261212/inputs5 with -p 10 -e 30 -s 10 -t 20 (70 years) and a copy of the repo parameters/. Fire and wetland are off. The output spec has 34 variables, monthly and by layer, in eq, sp and tr. Run with 10 jobs × 1 core. Harness: recal_fixes_20261212/mk_tests.py, cmp.py and ana.py.

| comparison | result |
|---|---|
| d72bf3c4 binary vs new binary, default config.js, keys absent | **bit-identical**: 110 NetCDF files incl. restarts, 414 variables. The only difference is NLOSTBR, which d72bf3c4 cannot fill: fill values vs 0. |
| same, keys given explicitly as 0 (tran_fpc_legacy 0, n_belowroot_exit 0, n_belowroot_rate 0.3) | **bit-identical** (same exception) |
| d72bf3c4 vs new, config_science_carbon.js | **bit-identical** (same exception) |
| diagnostic revert build (d72bf3c4 with 28167031 reverted) vs new binary with tran_fpc_legacy 1 | **bit-identical** (same exception) |

Last 10 tr years (2001-2020 forcing years of the test run). GPP and EET are in g C or mm per year; AVLN is the end-of-run value in g N/m2:

| run | GPP x0/x41/x34/x78/x79 | EET x0/x41/x34/x78/x79 | AVLN end | NLOSTBR |
|---|---|---|---|---|
| off (= d72bf3c4) | 348 / 376 / 473 / 820 / 740 | 267 / 252 / 268 / 298 / 236 | 0.4 / 0.6 / 17.1 / 37.3 / 2.6 | 0 |
| tran_fpc_legacy 1 | 351 / 387 / 517 / 838 / 746 | 408 / 369 / 375 / 315 / 277 | 0.4 / 0.6 / 14.6 / 37.4 / 2.7 | 0 |
| n_belowroot_exit 1, k 0.1 | 349 / 373 / 473 / 820 / 728 | 267 / 252 / 268 / 298 / 236 | 0.4 / 0.6 / 17.1 / **19.3** / 2.7 | 0.002 / 0.020 / 0 / 0.27 / 0.007 |
| exit, deep_carbon 0, CMT65 k 0.5 | 577 / 644 / 473 / 820 / 841 | 262 / 251 / 268 / 298 / 238 | 0.8 / 1.1 / 1.5 / 30.4 / 3.7 | 0.001 / 0.007 / 0 / 0.47 / 0.008 |
| both switches on | 350 / 390 / 517 / 838 / 745 | 408 / 369 / 375 / 315 / 277 | 0.4 / 0.6 / 14.6 / 19.3 / 2.8 | 0.002 / 0.019 / 0 / 0.29 / 0.007 |

- tran_fpc_legacy 1 restores the master EET basis: x0 EET goes from 267 to 408 mm (the 75-year eq tests gave 424 vs master 421). GPP rises by 1-9%.
- The exit acts where AVLN sits below the roots and drainage zone. At x78 (CMT65), AVLN goes from 37 to 19 g N/m2, mostly at 0.7-1.6 m (fig 3). At x41, 17 g N/m2 leaves during the eq AVLN build-up (fig 2). It does nothing at x34: in this short run that AVLN sits at 0.11-0.19 m, inside the rooted zone.
- **Closure, every run, every cell, eq, sp and tr:** yearly N residual d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT - NLOST) has max |res| ≤ 2.0e-4 g N/m2/yr (float output round-off; the same as d72bf3c4's 1.96e-4). The C residual d(SOC+VEGC+DEADC+DWDC) + (RECO - GPP) has max |res| ≤ 3.1e-3 g C/m2/yr, unchanged from d72bf3c4.

![tran_fpc_legacy](recal_fixes_20261212/fig1_tran_fpc_legacy_EET_GPP.png)
![below-root exit: AVLN and cumulative NLOSTBR](recal_fixes_20261212/fig2_belowroot_exit_AVLN.png)
![AVLN profile at end of tr](recal_fixes_20261212/fig3_AVLN_profile_end_tr.png)

## 4. Campaign pin
The campaign pin is this commit (see git log on feat/recal-fixes). With both switches off it reproduces d72bf3c4 bit for bit, so the "current production uncalibrated" baseline runs use it with the switches off.

## 5. Not done / open
- 70-year tests only. The exit's long-run (e2000) effect and the k values per CMT are left to calibration.
- The exit does not touch rootless layers that lie inside the drainage zone (they are left to leaching, which needs fnloss > 0 with n_leach_fix 1). If calibration shows N piling up there, an option to cut at the rooting depth only is a small follow-up.
- (resolved, update 2026-12-12 11:55 ET) The NLOSTBR row is now in config/output_spec.csv, see the update below.

## 6. Update (2026-12-12, after Elchin approved the repo-file edit)
- config/output_spec.csv now has the row NLOSTBR (g/m2/time, units as NLOST; yearly and monthly columns left blank = off by default, like every other optional variable). To write it, set the Monthly or Yearly column to m / y in your spec copy, as before. The row is inert with n_belowroot_exit 0 (the output then holds 0).
- No code changed, so the binary is unchanged (the output spec is read at run time; no rebuild needed). Check: a 70-year test run (pr10 eq30 sp10 tr20, batch_13 cells) of the pinned binary with the repo spec (GPP, AVLN, NLOST, NLOSTBR set monthly) ran normally and gave GPP, AVLN, NLOST, NLOSTBR identical to the earlier switches-off run.
- The campaign pin is the commit that contains this update; see CAMPAIGN_PIN.txt (binary built from f4f66d4b, same source).
