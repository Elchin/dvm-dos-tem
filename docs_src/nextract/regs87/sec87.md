# Section 87: A0 DON calibration, bnf_* restart warning, B1 on hold, Stage B plan

Approved by Elchin (widget t309s2554, Tue 2026-12-01, about 3:26 PM ET); Calibration-expert guidance relayed at 3:27 PM ET is folded in. Standing rules kept: vm.sh only, no rm anywhere (replaced file copied to `_aside/`), no push, no adoption, no in-place parameter edits (all runs on copies), n <= 75, <= 4 cores (two parallel runs), -j1, no overwrite of outputs or restarts.

| item | what | core-h | cap |
|---|---|---|---|
| 1 | A0: DON calibration (3 probes, 2 arms of 300 yr, analysis) | **0.0374** | 0.04 |
| 2 | bnf_* restart warning (build, unit test, identity runs) | **0.0074** | 0.01 |
| 3 | B1 on hold (record) | 0 | |
| 4 | PLAN_stageB_s87.md | 0 | 0 |
| extra | mode-1 score breakdown (existing output, 1.3 s) | 0.0001 | 0 (nominal) |
| | total | 0.0449 | |

## 1. Item 1: A0, the existing `n_don_leach` calibrated on 300-yr eq continuations

Setup: sites `N2_T_R87_A_{P,Q,R,L,H}`, all copies of `N2_T_R86_M_A` (params, norg, config; spec.csv + a DONLOST row), `restart_from` = a copy of the §86 mode-1 F1 eq restart (md5 b84a93ada93ef906a7e385393d197263), `TEM_EQ_FROM_RESTART=1 -p 0 -e N`, binR85, `n_rescale_mode` 1, `bnf_asym` 0.6 as written, `n_don_leach` 1, `n_don_sol` per arm; everything else as written. Scored window = continuation years 201-300 (the last 100 yr); net min from the bageq stage years 200-299, locked rule (mode 1: output, net_raw beside).

Bracketing (3 probes, 0.0016 core-h): DONLOST = sol x (ORGN/liq) x flux is linear in sol at a fixed state. Probes from the restart: sol 0.005 (4 yr) DON 0.007-0.011; sol 0.022 (12 yr) mean 0.051, yrs 5-12 0.055; sol 0.055 (12 yr) mean 0.128, yrs 5-12 0.139: DON/sol 2.0 (4-yr probe, still rising) and 2.5 (yrs 5-12 of both 12-yr probes). Chosen: sol 0.020 for the observed target and 0.048 for the closure bound. **No budget was left to re-bracket** (the two arms took 127.7 s of the 144 s cap), and the DON drifts with the state, so both arms undershoot their target.

| | arm L (observed-matched) | arm H (closure bound only) | no-DON reference (§86 M, eq y901-1000) |
|---|---|---|---|
| `n_don_sol` | **0.020** | **0.048** | 0 (off) |
| DON target / achieved, y201-300 | 0.048 / **0.0434** (-10 %) | 0.12 / **0.0956** (-20 %) | |
| DON y1-100 / 101-200 / 201-300 | 0.0443 / 0.0441 / 0.0434 | 0.1090 / 0.1064 / 0.0956 | |
| AVLN leaching (NLOST - DONLOST) | **0.4730** | **0.4697** | 0.4799 |
| NLOST total | 0.5164 | 0.5653 | 0.4799 |
| NINPUT | 0.600 | 0.600 | 0.600 |
| gain / NINPUT | **0.139** | **0.058** | 0.200 |
| ORGN drift %/100 yr | +0.370 | +0.159 | +0.513 |
| soil N drift %/100 yr | +0.370 | +0.159 | +0.514 |
| **N gate (soil N <= 0.5)** | **PASS** | **PASS** | FAIL (by 0.014) |
| soil C drift %/100 yr | -1.220 | -1.252 | -2.024 (see note) |
| soil C gate | FAIL | FAIL | FAIL |
| AVLN, g N m-2 | 0.383 | 0.376 | 0.381 |
| NPP, g C m-2 yr-1 | 124.6 | 122.2 | 124.2 |
| VEGNTOT | 7.128 | 6.942 | 7.261 |
| net min L1-5, **output (locked rule)** / net_raw | **0.0999** / 0.0483 | **0.0918** / 0.0468 | 0.1161 / 0.0559 |
| closure (res mean / max) | -1.3e-05 / 2.2e-04, closed | -5.1e-06 / 2.5e-04, closed | -4.9e-07 / 2.1e-04, closed |

Reading (arms from `data/dataN87_a0.json`, fig 170):
1. **The N gate passes in both arms**, at DON 0.043 (L) and 0.096 (H). The ORGN drift falls from +0.51 to +0.37 and +0.16 %/100 yr, gain/NINPUT from 0.20 to 0.14 and 0.058 (converged threshold 0.05 not reached by either, H is close). Closure stays closed.
2. **AVLN leaching is unchanged** (0.470-0.473 vs 0.480): DON adds a loss on top of it (NLOST 0.516 / 0.565). Consistent with the Calibration expert's view that the problem is the DIN leaching inflated together with BNF, not a missing DON term. NINPUT 0.6 is unchanged.
3. **NPP and AVLN barely move** (NPP 124.6 / 122.2 vs 124.2; AVLN 0.383 / 0.376 vs 0.381), VEGNTOT falls 4 % (H). In 300 yr the NPP decline seen at DONLOST 0.17-0.24 in §32.5 is not seen at 0.04-0.10.
4. **The soil C drift is not an effect of DON.** It is -1.22 / -1.25 in y201-300 against -2.02 at eq y901-1000 simply because the run continues to equilibrate (the arms agree to 0.03 in all three windows: -1.71/-1.71, -1.43/-1.45, -1.22/-1.25). **No no-DON continuation was run** (63 s, 0.018 core-h, outside the cap), so the comparison with the reference is across 300 yr of time trend. The soil C gate still fails.
5. **Net min under the locked rule: 0.100 and 0.092 against 0.1161 at the reference, and 0.42.** The fall is confounded (different eq years, no control): DON removes only ORGN and leaves AVLN untouched, so a direct effect is not expected, and I do not claim one. 0.42 is not approached.
6. **Whether 0.048 is the right target.** It is the Kuparuk **River** annual DON export, 48 kg km-2 yr-1 (Hydrol. Process. doi:10.1002/hyp.6920), **verified at abstract level this session**, and is a basin export, not a soil-column loss; the paper's full text and area normalisation were not read (`LITREV_verify_s87.md`). The same abstract gives TDN 52 and DON/TDN 0.92. The §86 text had mixed it up with the Townsend-Small et al. 2010 paper (a different DOI); corrected in the addendum.
7. **Does `n_don_leach` remove matching DOC? No.** The code subtracts the DON from the ORGN layers only (`del_sois.orgn[il] -= don_nd[il]`, Soil_Bgc.cpp ~2880); no C pool, no DOC flux, no C budget term changes, so the soil C gate and the C closure are independent of it and the SOM C:N rises slowly. **Decision (no code now): add a DOC counterpart at DOM C:N about 40 ([CE]).** What it would do (arithmetic from these arms, soil C = MINEC + SHLWC + DEEPC, mean 113,030 g C m-2 in y201-300): DOC = 40 x DON = 1.7 (L) / 3.8 (H) g C m-2 yr-1, which makes the soil C drift more negative by 0.15 / 0.34 points of %/100 yr if taken from the SOM pools (the SOM-pool variant in the §86 plan), and by nothing if taken from the decomposition stream (the decomposition-stream variant, as in Hg DOC step 2). The only arctic C:N I can verify is **25 by mass** (Townsend-Small Table 2, flux-weighted, May-July 2006; at C:N 25 the numbers become 1.1 / 2.4 g C and 0.10 / 0.21 points); the 40 is the expert's value (Imnavait soil water 50-57 molar is a search excerpt).
8. Slip-level honesty about the targets: both arms missed their DON target (-10 %, -20 %) because the budget allowed no re-bracketing and DON depends on the evolving state; the sol values are what was run. A rerun would use sol about 0.022 (L) and about 0.060 (H).

Files: `src/{ledgerR87.py,bk87.sh,prepA87.py,runA87.sh,an87.py,figR87.py}`, `data/dataN87_a0.json`; fig 170.

## 2. Item 2: default-on warning for a restart that lacks the bnf_* memory (log only)

Change (3 files, no behaviour change): `include/BnfRestartWarn.h` (new, header only: `bnfwarn::restart_message(fname, present[4])` and `bnfwarn::first_time(fname)`), `src/RestartData.cpp` (`read_px_bnf_vars` records which of the four variables exist and, if any is missing, logs one `warn` per file; the read path and `has_bnf_state` are unchanged), `tests/unit/test_bnf_restart_warn.cpp` (new, 4 cases). The message says which variables are missing, that the BNF memory is not restored, that with `bnf_scheme > 0` the first year starts with an empty memory so the run is not identical to a chained run (section 86 item 1), and that it is irrelevant when `bnf_scheme` is 0. It is placed in RestartData (not Soil_Bgc) to keep the rebuild inside the cap; as a consequence it also appears for `bnf_scheme` 0 runs from an old restart, which the text says.

Tests (b87 build tree; only RestartData.cpp, the new test and the link were rebuilt; compile flags as the repo's, no -O):
- Unit: new suite `bnf_restart_warn` (4 cases: "message is empty when all four BNF memory variables are present"; "message names exactly the missing variables, the file and the section 86 reason"; "one warning per file name"; "reading an old restart (no bnf vars) is unchanged ... a new file reads as before") plus the existing `restart_carry` suite: **9 cases, 187 assertions, all pass**. The full unit suite was not rerun (cost).
- **Identity** binR85 (before) vs binR87 (after), same inputs: (a) in-process pr10 + eq12 + sp1 with eq and sp netCDF outputs on: **40 output files compared, 39 byte-identical**; the one that differs is `run_status.nc`, whose only different value is the elapsed-seconds counter (6 vs 7 s); run.log differs only in the site path and the Total Seconds line; (b) a fresh sp from a restart without the four variables (the §86 B3 copy): **20/20 files byte-identical**, and the warning appears once in the binR87 run.log and not in binR85's. Outputs are byte-identical.
- Build: binR87 md5 05b10e157420e70eec2decb5629c7091 (`bins/binR87`); RestartData.cpp 4.68 s, test compile 5.24 s, link 0.72 s + 1.37 s, unit run 0.48 s; identity runs 4 x about 1-6 s. Total 0.0074 of 0.01 core-h.

Files: `src/{patchW87.py,buildW87.sh,runW87.sh,BnfRestartWarn.h,test_bnf_restart_warn.cpp}`; the same header, test and the RestartData.cpp change are in the commit (the pre-change file is in `_aside/RestartData.cpp.pre_s87`).

## 3. Item 3: the microbial biomass N pool (B1 of the §86 plan) is ON HOLD

Recorded on Elchin's instruction (t309s2554). Nothing of it is coded or run; the §86 plan (`PLAN_structuralN_s86.md`) stays as written and is not part of the Stage B plan. (Do not confuse it with block B1 of the Stage B plan, which is the BNF / fnloss block.)

## 4. Item 4: Stage B plan (0 core-h, no runs): `PLAN_stageB_s87.md`

Summary (details, ranges, targets, costs and decisions in the file):
- **Targets fixed in advance:** net min 0.42 under the locked rule (pass 0.38-0.46); inputs 0.10-0.20; DON-dominated export (DON/TDN >= 0.9, verified only at abstract level); NPP / GPP unchanged from X3's targets; AVLN at matched depth (definition pending, D-B1); soil C / N drift <= 0.5 on converged runs only; winter RECO when `winter_nmin` is on. **Hard gates:** closure, N residual, L1, soil C on converged runs, no T5 / ALD change beyond the REVIEW band. Ranking by |net min - 0.42| among runs that pass the gates.
- **Blocks, each starting from the previous block's best restart:** B1 BNF 0.10-0.25 with an `fnloss` factor 0.1-1 (log-uniform); B2 substrate C:N and initial soil N; B3 `micbnup` and `kn2` x0.5-2; B4 organic uptake share (range from verified studies only: not yet set); B5 `rhmoistfrozen` 0.10-0.25 with `winter_nmin` 2 and `rh_frozen_mode` 1.
- **Search:** LHS of 25 per block, 60-yr continuations from a common restart, scored on deltas; confirm the top 3 per block as 2000+ yr eq runs.
- **Cost (measured 0.21 s per eq year):** screen 25 x 60 yr = 0.101 core-h per block; confirm 3 x pr100 + eq2000 = 0.375; blocks 0.48-0.60 core-h each; **about 2.5 core-h in total** (about 1.1 with one confirm per block).
- **Soil C gate:** never claimed by screens; a run is "converged" only when the last two 100-yr windows pass both drift limits and gain/NINPUT <= 0.05; at tau 576-681 yr that needs about 2000 yr; unconverged runs are reported with an extrapolation labelled an estimate.
- Facts from this section feeding it: A0 (existing DON passes the N gate, leaves AVLN leaching and net min unchanged to first order) and the breakdown below.

## 5. Extra: why the mode-1 score (0.116) is about 2 x net_raw (0.056)

From the existing §86 bageq output (eq y900-999, L1-5; `data/dataN87_x.json`, fig 171). **It is the per-layer AVLN limiter of immobilisation, not a budget-limit rescale** (the legacy column rescale does not exist in mode 1).
- 195 of the layer-months are net immobilising in the raw formula (raw sum -0.0572 g N m-2 yr-1); in the output they sum to +0.0029: the limiter caps immobilisation at the layer's own AVLN, 101 of them turn positive, 2 stay negative but change, the other 92 are unchanged. The layer-months with raw > 0 sum 0.1131 raw and 0.1131 output (+0.00006).
- So the whole +0.0602 difference sits in the raw-negative layer-months. It is concentrated: **layer index 3 (raw -0.0188 -> +0.0413) and month index 6, July (raw -0.0344 -> +0.0257)**; the other layers and months are unchanged to 4 digits.
- The scored 0.116 is therefore essentially raw mineralisation (0.113 in raw-positive months) plus a small net from the immobilising months; the doubling over net_raw says the model's mid-profile layer is immobilisation-demand-limited by AVLN in July, which is where B3 (`micbnup`, `kn2`) acts. The locked rule is unchanged; this is reported beside the score.

## Decisions for Elchin
1. **A0 follow-up:** (a) rerun with re-bracketed sol (about 0.022 and 0.060) to hit 0.048 and 0.12 (0.036 core-h)? (b) add the no-DON control continuation (0.018 core-h) to separate DON from the time trend in net min and soil C?
2. **DOC counterpart:** add a DOC loss at DOM C:N about 40 ([CE]) or the verified 25? From the SOM pools (soil C gate worsens by 0.15-0.34 points) or via the Hg DOC step (no effect on the soil C gate, couples to Hg switches)? No code change was made.
3. **Warning:** accept the RestartData placement (also warns for bnf_scheme 0 from old restarts), or spend about 0.01 core-h more to move it to Soil_Bgc and gate on `bnf_scheme > 0`?
4. **Stage B:** approve the plan as costed (about 2.5 core-h in five blocks, stop and report after each)? Decisions D-B1 to D-B8 in the plan, in particular the AVLN definition (D-B1), the B1 sampling (D-B2) and the convergence length (D-B7).

## Slips
1. **0.048 attribution:** in the §86 literature review I attributed the Kuparuk annual export and the DOC:DON values to the wrong paper (two DOIs mixed up) and labelled the number as a search excerpt; it is now verified at abstract level (Hydrol. Process. 10.1002/hyp.6920) and the mix-up is corrected in `LITREV_verify_s87.md`. The §86 plan and sec86 numbers that used 0.048 stand (the value is right; the citation and the DOC:DON basis were not).
2. **A0 targets missed** (-10 % / -20 %): no budget to re-bracket (section 1, point 8).
3. **§86 analysis booking (possible small under-count):** the §86 analysis of the mode-1 rebuild is booked as 2.52 s (`N2_T_R86_M_an.time`); while working in §87 I had noted that its real run time may have been longer (an earlier note said about 4.6 s); I did not re-measure it. Effect at most about 0.001 core-h on the 0.0648 of the 0.08 cap. §87 bookings are made with `bk87.sh`, which refuses to overwrite.
4. The search tool's synthesis converted Petrone's DON yields by a wrong factor of 10 (2.6-3.3 kg km-2 instead of 26-33); caught by reading the table text it returned.
5. A stray file named `rm` exists in the box work dir `nloss/src85/` (from an earlier section, not investigated, not touched).
