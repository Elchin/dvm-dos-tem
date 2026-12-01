# §84 V4CTL, KEEP, BAPC, RESC (Elchin approved, widget t303s2515; local only, nothing adopted, nothing pushed)

Branch feat/hg-nextract, VM calib-elchin. Times ET. Rules kept: vm.sh only, no rm in any form, fresh dirs, params/restarts from copies, n <= 75, <= 4 cores, X3 and ~/cal-cmt06 read-only (bin_v4 executed in place, nothing written there).
Ledger (core-h = sum WALL/3600 over `out/N2_T_R84_*.time`): **V4CTL 0.0134 / 0.015, BAPC 0.0184 / 0.03, RESC 0.0003 (nominal 0, analysis of existing output only).** No code change in §84.

## 1. V4CTL: bin_v4 sp200 control (hard cap 0.015, used 0.0134)

Fresh site `N2_T_R84_V_SP` (copy of the §83 site: X3 stage-1 config, params, spec, copy of X3's end-of-eq restart, md5 ecba0242... equal to X3's). `~/cal-cmt06/bin_v4/dvmdostem_v4_43c28e8f` (43c28e8f, md5 7b850dc1...) run in place read-only: `-p 0 -e 0 -s 200 -t 0 -n 0`, timeout 52 s, wall 47.50 s, exit 0 (0.0132 + 0.0001 scoring). Script `an84v.py`, data `an84v.json`, fig 164a.

| comparison | restart-sp.nc variables identical | daily CSVs (energy, water, moss) |
|---|---|---|
| bin_v4 vs union binR81 (§83 run, same restart file) | **63 / 63** (the union adds only the 6 bnf/puddle variables) | **byte-identical** (all three) |
| bin_v4 vs X3 in-process sp | 32 / 63 | differ at the same places as the union: energy line 1 byte 98, water line 60, moss line 61 (day counter removed) |
| union vs X3 in-process sp (§83) | 32 / 63 | same |

**Conclusion: the build is not the cause.** From the same restart file the union build (all section 78-81 changes, default off) and bin_v4 are bit-identical over 200 sp years, and both differ from X3's in-process sp in the same 31 variables and from the same first days. What differs is the **eq -> sp hand-over through restart-eq.nc versus in-process continuation**: some state that the in-process transition carries is not (or not identically) in the restart file, or the sp stage initialises something differently when started from a file. Consequences:
* Build-to-build comparisons that start from a restart file remain valid (and were bit-identical here); a sp/tr run from an eq restart is a different trajectory than X3's in-process one, so absolute X3 numbers are reproduced only from X3's end-of-sp restart (section 81), not from its end-of-eq restart.
* Not identified: which state. The cheap next step is code reading (0 core-h) of the stage transition vs the restart fields (candidates: previous-year memories, daily thermal/Richards state, day counter / init flags, the first-day energy row differs at a late column); a decisive in-process whole-chain test is about 0.068 core-h and is no longer needed to exonerate the build.

## 2. KEEP: decision recorded (no code change)

Elchin approved keeping the v1.1 bypass of the legacy AVLN rescale for the frozen winter-N term (term added after the budget check, immobilisation limited by the layer's own AVLN with `limitedExtraction`) and the header-switch design (`include/WinterNmin.h`: process-wide `winn::mode`, `winn::nimmob_mode`, set only by `ModelData(Json)`). Calibration-expert guidance for the notes (all notes only): keep v1; **no frozen-demand parameter is added**; **drop `winter_nimmob_mode 1` (max release) from the candidates** (the key stays in the code, default 0, as built); the missing thaw-season release (spring flush) is structural, there is no microbial-biomass N pool, and is logged as a known limitation. **Correction to §83:** the §83 comment that the smoke winter net (+0.004 g N m-2 per Jan-Apr) was "10x below the §82 illustration" is not a valid comparison: the smoke is a 4-yr Jan-Apr transient from an sp restart, the §82 figure is an Oct-May estimate for L1-5; they are not comparable and neither is a target. The scored comparison (`winter_nmin 1 + rh_frozen_mode 1` vs `0`) still needs full eq rebuilds and is not approved.

## 3. BAPC: `bnf_avln_cap` 2, mechanical check of the feedback (cap 0.03, used 0.0184)

Framing (calibration expert): a mechanical check only. The expert prior for total N inputs is 0.10-0.25 g N m-2 yr-1 (centre 0.15; Shaver 2014 BNF about 0.08-0.13) against the model's 0.60; lowering BNF to that range needs a full eq rebuild and is **not approved**, so the cap result is not a calibration candidate. Fresh site `N2_T_R84_B_CAP2` (copy of the F1 A extension config with only `bnf_avln_cap 2` added; every other key as written), eq +310 yr from a copy of the **same** §81 extended restart as the F1SPIN baseline (eq year 1500), `binR81`, `TEM_EQ_FROM_RESTART=1`, wall 65.77 s, exit 0. Script `an84b.py`, data `an84b.json`, fig 164b-c. Per-year N closure holds in the extension (max |res| 2.1e-4).

| window (eq yr 1711-1810) | baseline (F1SPIN) | cap 2 |
|---|---|---|
| N input (BNF; deposition 0) | 0.6000 | **0.5235** (-13 %) |
| N lost | 0.4691 | 0.4033 (-14 %) |
| gain (input - loss) | 0.1309 | **0.1203** |
| gain / input | 22 % | 23 % |
| AVLN (annual mean) | 0.381 | 0.337 |
| ORGN drift %/100 yr | 0.545 | 0.499 |
| soil N drift (ORGN + AVLN) | +0.545 | +0.499 |
| soil C drift | -0.497 | -0.523 |
| MINEC drift | -0.541 | -0.565 |
| L1 (layer counts) | pass | pass |
| L2 C (<= 0.5) / L2 N (<= 0.5) | pass (0.497) / FAIL (0.545) | FAIL (0.523) / pass (0.499) |
| gate | FAIL | **FAIL** |

* **The L2 N gate passes only at the threshold (0.499 vs 0.5) and the C gate then fails (0.523): the gate does not pass overall.** The two drifts trade places; nothing converged. The gain fell only from 0.131 to 0.120, so the budget is no closer to closing (gain/input 23 %).
* The feedback is weak, and my §83 arithmetic was wrong. §83 estimated BNF about 0.48 with cap 2 (factor 1 - 0.40/2). Measured: BNF 0.5235 (factor 0.87). Reasons: (a) BNF is weighted to the growing-season months, when AVLN is depleted below its annual mean (the effective AVLN at the BNF months is about 0.26, not 0.34-0.40); (b) the loss is proportional to AVLN, so it fell by about the same fraction as the input (the leaching exit follows the input down). A cap near 2 g N m-2 is far above the F1 AVLN (0.3-0.4), so the linear taper is mostly inactive.
* Soil C drift got slightly worse (-0.497 -> -0.523); the cause was not examined (possibly lower N supply).
* Not run (needs a full eq rebuild, not approved): BNF in the expert range 0.10-0.25. In this model the loss at the present AVLN is 0.47, so a rebuilt eq with 0.15 input would settle at a much lower AVLN and a different (N-limited) state; the F1 calibration would change with it.

## 4. RESC: the legacy AVLN rescale in `Soil_Bgc::deltan` (code reading + existing output, 0.0003 core-h analysis against nominal 0)

**What the code does** (src/Soil_Bgc.cpp, deltan, `avlnflg == 1`): with `totdzavln` = AVLN of the drainage zone (layers above `draindepth`, weighted), `totnextract` = root N extraction of all rooted layers, `totnetnmin` = column sum of layer netnmin, `input` = BNF + deposition of the month:
1. `RHS = totdzavln - totnextract + totnetnmin + input`; if the leaching `avlnlost > RHS` it is capped at RHS (a legitimate cap on leaching).
2. If that makes `avlnlost < 0` (i.e. **RHS < 0**): `avlnlost = 0`, `nminadj = totnextract - input - totdzavln`, `nscale = nminadj / totnetnmin`, and **every layer's netnmin is multiplied by nscale** (`rescaleNetNmin`; guard `n_netnmin_rescale_guard 1` only skips a negative nscale; default 0). `totnetnmin == 0` returns 1.
Because RHS < 0 is equivalent to `totnetnmin < nminadj`, the cases are:
* (a) `totnetnmin > 0`: nscale > 1, mineralisation is **inflated** until it covers the uptake not met by the drainage-zone AVLN;
* (b) `totnetnmin < 0`, `nminadj < 0`: 0 < nscale < 1, **net immobilisation is scaled down** to what drainage-zone AVLN minus uptake allows (all layers, positive ones too);
* (c) `totnetnmin < 0`, `nminadj > 0`: nscale < 0, **sign flipped** (unless the guard is on);
* (d) `nminadj = 0`: drainage zone empty (frozen or freeze-up), no uptake and no input (BNF is weighted by last year's monthly NPP, so it is 0 in cold months) and `totnetnmin < 0`: **nscale = 0, the whole column's netnmin is zeroed**, positive layers included. A net-positive column passes untouched (RHS >= 0). This is the mechanism that zeroed the frozen winter term in the §83 smoke.
The yardstick is wrong in two ways: it counts only drainage-zone AVLN while uptake draws from every rooted layer, and one column-wide factor is applied to layers that mineralise as well as to those that immobilise. The rescale is an ORGN <-> AVLN transfer, so N is conserved; it changes the value of net mineralisation, not the budget.

**How often, from existing output** (`an84r.py`, `an84r2.py`; `bageq_layer.csv`: net_raw = getNetmin as returned, net_post = what is integrated = the NETNMIN output; 8 arms, windows of 19-22 yr: R80 sp yr 20-38, R81 tr yr 84-105; layer-months with |net_raw| > 1e-9; fig 165):

| arm | layer-months with flux | changed | zeroed | down | up | flipped | column-months changed | annual column net, raw -> post (g N m-2 yr-1) |
|---|---|---|---|---|---|---|---|---|
| F1 A sp | 820 | 13.2 % | 4 | 76 | 17 | 11 | 28 / 239 | 0.100 -> 0.103 |
| F1 A tr | 661 | 13.6 % | 46 | 31 | 12 | 1 | 23 / 149 | 0.106 -> 0.110 |
| F1 B sp | 817 | 15.1 % | 88 | 33 | 2 | 0 | 59 / 243 | **-0.016 -> +0.073** |
| F1 B tr | 728 | 15.1 % | 63 | 36 | 11 | 0 | 37 / 152 | **-0.009 -> +0.085** |
| INITA sp | 945 | 23.9 % | 33 | 119 | 56 | 18 | 56 / 237 | 0.184 -> 0.206 |
| INITA tr | 705 | 21.6 % | 31 | 75 | 36 | 10 | 34 / 148 | 0.208 -> 0.222 |
| B6 A sp | 810 | 17.4 % | 11 | 92 | 21 | 17 | 35 / 236 | 0.062 -> 0.070 |
| B6 A tr | 1168 | 18.8 % | 43 | 128 | 30 | 18 | 38 / 164 | 0.136 -> 0.150 |

* Timing in the production arm F1 A: none in May (0 of 35-40 layer-months), almost none in Jun and Aug-Sep; **July** (the uptake peak: 91 of 168 layer-months in sp, 39 of 118 in tr, mostly scaled down) and **freeze-up Oct-Dec** (tr: 34 of 67 layer-months zeroed in Oct, 12 of 34 zeroed in Nov-Dec; sp: 2 zeroed in Oct, 2 in Dec). Shoulder months (Apr, May, Sep, Oct): 4 of 331 changed in sp, 34 of 284 in tr (all Oct). In the F1 B arms 56 of 72 (sp) and 45 of 71 (tr) October layer-months are zeroed (F1 B sp October column net -0.052 raw against +0.0002 after; Nov -0.024 and Dec -0.012 raw against about 0).
* **Effect on net-min scoring: it does not suppress net mineralisation; it inflates the reported net.** Sign decomposition (`an84r2.json`, whole column, g N m-2 yr-1): immobilisation relieved +0.0025 to +0.0049 (F1 A), +0.089 to +0.096 (F1 B), +0.017 to +0.023 (INITA), +0.007 to +0.016 (B6); mineralisation removed only 0.0002-0.003 (<= 1.5 % of net); mineralisation added <= 0.0008. So the NETNMIN output of F1 A is 2.6-3.5 % above the raw net, INITA 7-12 % and B6 10-12 % above, and F1 B changes sign (-0.016/-0.009 -> +0.073/+0.085). Any score of NETNMIN (including the section 80 BAND comparison to the 0.42 bag figure, which used net_raw for the A arms) therefore depends on the rescale; the output NETNMIN is the post value. The calibration-expert suspicion that the rescale suppressed net mineralisation all along is **not supported** by these 8 arms (it does the opposite); what suppresses winter and thaw-season net N is the thaw/frozen gating and the missing microbial-biomass N pool, not this rescale (inference from code and output; not instrumented). Limits: windows of 19-22 yr, diagnostic-on arms only, tr and sp regimes differ (F1 A Oct zeroing is frequent in tr, rare in sp).

**Proposed default-off fix (not implemented): `n_rescale_mode`** (0 legacy, default, bit-identical; 1 per-layer limit):
* mode 1 keeps the leaching cap of step 1 (avlnlost <= max(0, RHS)) but never touches netnmin by a column factor;
* immobilising layers (netnmin_i < 0) are limited by their **own** AVLN with the existing G1 helper, `net_i = -limitedExtraction(-net_i, avln_i, n_extract_tau)` (the same limiter v1.1 uses for the frozen term), so AVLN cannot go negative;
* positive layers are never scaled (no cases a, c, d), the uptake shortfall stays with the existing G1 extraction limiter; N conserved per layer (pure ORGN <-> AVLN);
* tests: identity-off (key absent/0), the five cases above as unit tests, per-layer conservation, and a bageq smoke (net_post = net_raw except limited immobilisation); scoring needs full eq rebuilds (about 0.09 core-h per 1500-yr eq at the measured 0.215 s/yr, per arm), so it is a decision, not a free check. With mode 1 the v1.1 bypass becomes redundant for the negative part.

## Decisions for Elchin
1. Approve (or not) implementing `n_rescale_mode` (default off; unit tests and the identity-off check are small; a scored comparison needs full eq rebuilds).
2. BNF/N input: the expert prior 0.10-0.25 (centre 0.15) against 0.60 needs a full eq rebuild of F1; not approved. The `bnf_avln_cap` taper at 2 is not a substitute (gain -8 %, gate still fails).
3. N convergence criterion: gain/input stays 22-23 %; the drift gate fails at C or N depending on the arm; report both.
4. Stage hand-over: approve 0 core-h code reading of the eq -> sp transition vs the restart fields to find the missing state.

## Slips
* §83 arithmetic for the cap (BNF about 0.48) was wrong (measured 0.5235; cause above); the §83 "10x below the §82 illustration" comment was not a valid comparison (corrected above).
* RESC analysis cost 0.0003 core-h against nominal 0 (two passes: the first gave class counts, the second the sign decomposition).
* I pulled `an84r2.json` with one line cut off (invalid JSON), moved the bad copy to `_aside` and re-pulled it.
* No rm of any kind was used in §84.
