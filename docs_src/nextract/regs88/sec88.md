# Section 88: Stage B decisions (PREREG, provisional), B1 block (BNF x fnloss), A0 rerun with a no-DON control

Approved by Elchin (widget t310s2565, Tue 2026-12-01, about 3:49 PM ET); Calibration-expert guidance relayed at 3:51 PM ET is folded in (marked [CE]); **every target below that Elchin has not approved is PROVISIONAL.** Standing rules kept: vm.sh only, no rm, no push, no adoption, no in-place parameter edits (all runs on copies; `fnloss` edited in a params copy inside each site), n <= 75, <= 4 cores (at most 4 processes at once), -j1, no overwrite of outputs or restarts (the booking scripts refuse to overwrite). Binary binR85 (the §86 build) for every run; no code change in §88.

| item | what | core-h | cap |
|---|---|---|---|
| 1 | PREREG_stageB_s88.md (literature and arithmetic, no runs) | 0 | 0 |
| 2 | B1: 25-sample screen (+ control K), 3 confirms (pr100 + eq2000), analysis | **0.4984** (screen 0.0876, control 0.0035, confirms 0.4015, prep and analysis 0.0058) | 0.6 |
| 3 | A0 rerun: sol 0.022 and 0.060 + no-DON control, 300 yr each | **0.0544** | 0.055 |
| | total | 0.5528 | |

## 1. Item 1: PREREG_stageB_s88.md (proposed values, sources marked)
Summary (all in the file with provenance marks; none is approved):
- **AVLN at matched depth:** L1-5 (il < 5), g N m-2 and ug N per g soil (model CMT06 bulk densities). Target: seasonal extractable NH4 + NO3 of Toolik moist acidic tussock soil, **2-24 ug N g-1** (FEMS Microbiol. Ecol. 59:428, 0.5 M **K2SO4** not KCl, abstract-level read; no verified KCl value and no annual mean found). Model F1 control: L1-5 AVLN **0.344 g N m-2 = 6.1 ug N g-1**, in the range, but **89 % sits in the 1-cm live-moss layer (1,520 ug N g-1); layers 1-4 hold 0.7 ug N g-1** (flag; not scored, [CE]).
- **B4 organic uptake share:** **0.2-0.6** proposed. 0.6 comes from the only verified number (Chapin, Moilanen & Kielland 1993: amino acids at least 60 % of the N absorbed by field-collected *Eriophorum vaginatum* roots, single species); **0.2 is not from a verified source**. Schimel & Chapin 1996 and McKane et al. 2002 verified qualitatively (organic N taken up at least as fast as NH4+; no community percentage found). The model's current share must be measured (NUPTAKEORG) before B4.
- **GPP/NPP band [CE]:** within +-10 % of the same-window reference pass, 10-20 % REVIEW, > 20 % fail; GPP >= 33 and LAI >= 0.10. The "X3 fl0.03 over the same window" reference was **not available**; B1 uses the K control continuation (same restart) and, for the confirms, the same-stage F1 run (see below). Flagged as an approval item.
- **Winter RECO bracket (B5):** Oct-Apr model RHSOM **6.3-8.9 g C m-2 month-1** (rhmoistfrozen 0.16-0.24; Pedron x ABCFlux, §82), wide un-excluded 0.02-0.45; **Natali comparability** (soil CO2 flux Oct-Apr: 98 g C m-2 permafrost domain = 14.0 per month, 64 RECCAP tundra + northern boreal = 9.1 per month, in-situ 24-41 = 3.4-5.9 per month; text re-read this session): ABCFlux RECO 16.2 per month is ecosystem respiration and sits 1.2x / 1.8x above those, the Pedron-based RHSOM sits between the in-situ and the RECCAP values: consistent ordering, definitions differ.

## 2. Item 2: Stage B block B1 (BNF x fnloss), provisional targets
**Set-up.** Sites `N2_T_R88_B_*` (copies of `N2_T_R86_M_A`: mode 1, bnf_scheme 3, norg on; nothing in place). Per sample: `bnf_asym` uniform 0.10-0.25 and an `fnloss` **factor** log-uniform 0.005-1 on the as-written CMT06 value 0.01 (absolute 5e-5 to 0.01; **the expert's "fnloss log-uniform 0.005-1" is read as the factor, as in the plan: decision D1**), **`n_don_leach` 1 with `n_don_sol` 0.022 in all runs** [CE; item 3 confirmed the realised DON 0.0463 vs 0.048 at this value], LHS seed 880 (table written before the runs, `data/b1_lhs88.json`), selection rule and gates written before the screen (`data/b1_prereg88.json`). Screen: 60-yr eq continuation from a copy of the §86 F1 restart (`TEM_EQ_FROM_RESTART`), window continuation yr 41-60, bageq yr 40-59; control K = the same restart with bnf 0.6, factor 1, DON on. Confirm: top 3 as fresh pr100 + eq2000 builds (482 s each, 3 in parallel), window the last 100 eq yr.

**Screen results (25 samples, window yr 41-60; control K first).** Closure closed in all 26.

| tag | bnf_asym | fnloss factor | NINPUT | NLOST | DON | DIN | gain | AVLN col | NPP | GPP | ALD m | net min out | flag (targets met of 5) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| K | 0.600 | 1.0000 | 0.600 | 0.526 | 0.0527 | 0.4736 | 0.074 | 0.391 | 129.3 | 271.7 | 0.699 | 0.1091 |  |
| S01 | 0.135 | 0.0567 | 0.135 | 0.076 | 0.0508 | 0.0256 | 0.059 | 0.266 | 127.8 | 268.2 | 0.724 | 0.1074 | n=2 |
| S02 | 0.138 | 0.3784 | 0.138 | 0.127 | 0.0527 | 0.0744 | 0.010 | 0.174 | 124.7 | 261.7 | 0.710 | 0.1060 | n=2 |
| S03 | 0.240 | 0.0947 | 0.240 | 0.141 | 0.0504 | 0.0908 | 0.099 | 0.475 | 130.4 | 274.8 | 0.697 | 0.1096 | n=1 |
| S04 | 0.160 | 0.1044 | 0.160 | 0.095 | 0.0489 | 0.0461 | 0.065 | 0.266 | 128.4 | 269.4 | 0.705 | 0.1067 | n=2 |
| S05 | 0.163 | 0.8929 | 0.163 | 0.165 | 0.0493 | 0.1157 | -0.002 | 0.149 | 123.9 | 259.3 | 0.669 | 0.1055 | n=2 |
| S06 | 0.236 | 0.0197 | 0.236 | 0.120 | 0.0479 | 0.0718 | 0.116 | 1.377 | 130.2 | 274.1 | 0.628 | 0.1026 | ALD fail n=1 |
| S07 | 0.185 | 0.0155 | 0.185 | 0.074 | 0.0495 | 0.0248 | 0.111 | 0.687 | 130.8 | 273.2 | 0.654 | 0.1068 | n=2 |
| S08 | 0.173 | 0.5613 | 0.173 | 0.160 | 0.0480 | 0.1119 | 0.014 | 0.186 | 124.4 | 261.2 | 0.703 | 0.1055 | n=2 |
| S09 | 0.198 | 0.6693 | 0.198 | 0.178 | 0.0499 | 0.1281 | 0.020 | 0.195 | 126.3 | 264.7 | 0.729 | 0.1044 | n=2 |
| S10 | 0.212 | 0.0353 | 0.212 | 0.100 | 0.0498 | 0.0505 | 0.111 | 0.650 | 131.3 | 274.9 | 0.716 | 0.1031 | n=1 |
| S11 | 0.110 | 0.0076 | 0.110 | 0.050 | 0.0469 | 0.0036 | 0.060 | 0.254 | 128.1 | 268.0 | 0.669 | 0.1091 | top3 n=4 |
| S12 | 0.116 | 0.0474 | 0.116 | 0.069 | 0.0504 | 0.0189 | 0.047 | 0.227 | 126.7 | 266.5 | 0.666 | 0.1083 | top3 n=4 |
| S13 | 0.184 | 0.0093 | 0.184 | 0.069 | 0.0480 | 0.0215 | 0.114 | 0.911 | 130.9 | 274.9 | 0.635 | 0.1045 | ALD fail n=3 |
| S14 | 0.193 | 0.4523 | 0.193 | 0.170 | 0.0499 | 0.1203 | 0.023 | 0.214 | 125.1 | 262.2 | 0.671 | 0.1089 | n=2 |
| S15 | 0.217 | 0.0095 | 0.217 | 0.084 | 0.0491 | 0.0350 | 0.133 | 1.441 | 132.2 | 276.6 | 0.675 | 0.0996 | n=1 |
| S16 | 0.144 | 0.0755 | 0.144 | 0.082 | 0.0487 | 0.0335 | 0.061 | 0.268 | 128.0 | 269.3 | 0.699 | 0.1088 | n=2 |
| S17 | 0.204 | 0.0057 | 0.204 | 0.066 | 0.0458 | 0.0200 | 0.138 | 1.422 | 131.9 | 277.8 | 0.699 | 0.0993 | n=3 |
| S18 | 0.129 | 0.0140 | 0.129 | 0.056 | 0.0473 | 0.0085 | 0.073 | 0.305 | 128.8 | 269.7 | 0.668 | 0.1071 | n=4 |
| S19 | 0.150 | 0.2205 | 0.150 | 0.118 | 0.0498 | 0.0686 | 0.031 | 0.211 | 125.7 | 264.2 | 0.658 | 0.1079 | n=2 |
| S20 | 0.169 | 0.1408 | 0.169 | 0.113 | 0.0507 | 0.0625 | 0.056 | 0.268 | 128.2 | 268.6 | 0.682 | 0.1102 | n=2 |
| S21 | 0.101 | 0.0231 | 0.101 | 0.060 | 0.0527 | 0.0077 | 0.040 | 0.223 | 126.4 | 266.1 | 0.703 | 0.1073 | top3 n=4 |
| S22 | 0.119 | 0.1680 | 0.119 | 0.091 | 0.0493 | 0.0416 | 0.028 | 0.188 | 126.0 | 263.6 | 0.695 | 0.1070 | n=2 |
| S23 | 0.227 | 0.2733 | 0.227 | 0.167 | 0.0511 | 0.1159 | 0.060 | 0.279 | 128.2 | 269.5 | 0.722 | 0.1070 | n=1 |
| S24 | 0.244 | 0.0291 | 0.244 | 0.126 | 0.0488 | 0.0775 | 0.118 | 1.059 | 131.5 | 275.7 | 0.668 | 0.1028 | n=1 |
| S25 | 0.222 | 0.2840 | 0.222 | 0.172 | 0.0533 | 0.1183 | 0.050 | 0.267 | 126.4 | 267.3 | 0.690 | 0.1085 | n=0 |

Findings of the screen:
1. **Net min is flat: 0.0993-0.1102 in all 25 (K 0.1091); none is within 0.30 of 0.42.** Neither input nor leaching moves it in 60 yr; it is not a lever of this block.
2. **DIN export falls with fnloss as intended** (0.0036-0.0256 at factor <= 0.05; K 0.474); DON stays 0.046-0.053 (target 0.048 met in all). Five samples have DIN <= 0.02 (S11, S12, S17, S18, S21).
3. **GPP and NPP stay within +-10 % of K in all 25** (NPP/K 0.958-1.022, GPP/K 0.955-1.023); LAI 0.95-1.02; GPP >= 33 and LAI >= 0.10 hold. **ALD gate (within 5 cm of K) fails for S06 (-7.1 cm) and S13 (-6.4 cm)** (S07 -4.5 REVIEW); the 20-yr ALD means are quantised at layer edges (0.51/0.61/0.75 m), so this may be noise, but the rule is applied as written.
4. **Low fnloss at fixed input piles up AVLN in 60 yr** (S06 1.38, S15 1.44, S17 1.42, S24 1.06 g N m-2 vs 0.39): with the first-order estimate (DIN leaching proportional to AVLN) the equilibrium AVLN is 1.4-11 g N m-2 for factors <= 0.03 (0.8 at 0.047) when input exceeds the DON + DIN loss (red crosses in fig 173). Reported, not scored.
5. **Layer 3 July limiter:** in every sample (and K) all 20 July months of layer 3 have raw net min < 0 (raw -0.048 to -0.061) and the output is +0.0025-0.0029: **the limiter binds in 20 of 20 years in all 26 runs**.
6. **Ranking (as pre-registered):** the targets met out of five (DON, DIN, total export, inputs, net min) are at most 4 (S11, S12, S18, S21); ties broken by |net min - 0.42|, whose spread is only 0.0001-0.001, i.e. noise. **Top 3: S11 (bnf 0.110, factor 0.0076), S12 (0.116, 0.0474), S21 (0.101, 0.0231); S18 (0.129, 0.0140) is 4th by 0.0002 in net min.** The rule and the near-tie are stated, not adjusted.

**Confirm results (fresh pr100 + eq2000, last 100 eq yr = y1901-2000; PROVISIONAL targets).**

| | S11 | S12 | S21 | F1 reference (M_A, y901-1000, BNF 0.6, no DON) |
|---|---|---|---|---|
| bnf_asym / fnloss factor (absolute) | 0.110 / 0.0076 (7.6e-5) | 0.116 / 0.0474 (4.7e-4) | 0.101 / 0.0231 (2.3e-4) | 0.6 / 1 (0.01) |
| NINPUT (target 0.10-0.20) | **0.110** | **0.116** | **0.101** | 0.600 |
| DON (target 0.048) | 0.0358 (-25 %) | 0.0351 (-27 %) | 0.0341 (-29 %) | 0 |
| DIN export (target <= 0.02) | **0.0026** | **0.0141** | **0.0058** | 0.480 |
| total export NLOST (target 0.05-0.07) | 0.0384 | 0.0492 | 0.0400 | 0.480 |
| **gain = NINPUT - NLOST** (report, not tuned) | **0.0717 (65 % of input)** | **0.0670 (58 %)** | **0.0607 (60 %)** | 0.120 (20 %) |
| closure (res mean / max) | -5e-7 / 2.5e-4, closed | closed | closed | closed |
| net min L1-5, output (locked rule) / net_raw (target 0.42) | **0.0693** / 0.0459 | 0.0666 / 0.0435 | 0.0641 / 0.0437 | 0.1161 / 0.0559 |
| AVLN L1-5, g N m-2 / ug N g-1 (field range 2-24; report only) | 0.144 / 2.62 | 0.129 / 2.36 | 0.110 / 2.01 | 0.344-0.347 / 6.1 (K, A0 control) |
| AVLN column / moss layer / layers 1-4 | 0.189 / 0.122 / 0.022 | 0.176 / 0.109 / 0.021 | 0.155 / 0.091 / 0.019 | 0.381 (column) |
| NPP y1901-2000 (same-stage y901-1000 vs F1 124.2) | 106.3 (119.8: -3.5 %) | 104.7 (118.3: -4.8 %) | 103.7 (117.1: -5.7 %) | 124.2 |
| GPP y1901-2000 / LAI | 238.9 / 0.966 | 236.2 / 0.956 | 230.6 / 0.915 | not output |
| ALD, m (K 0.699) | 0.684 | 0.697 | 0.701 | |
| soil C drift, last two 100-yr windows | -0.513 / **-0.455** | -0.526 / **-0.448** | -0.525 / **-0.462** | -2.02 (y901-1000) |
| soil N drift, last window | +0.317 | +0.292 | +0.270 | +0.514 |
| soil C gate (converged = last two windows <= 0.5) | **not converged** (one window passes) | not converged | not converged | fail |
| implied DOC = 40 x DON, g C m-2 yr-1 / extra soil C drift | 1.43 / -0.13 points | 1.40 / -0.13 | 1.36 / -0.13 | |
| layer 3 July limiter (yrs 1900-1999): raw < 0 in / raw -> output | 89 of 100 / -0.0215 -> +0.0019 | 91 / -0.0213 -> +0.0018 | 84 / -0.0186 -> +0.0018 | 20 of 20 / -0.060 -> +0.003 (K) |

Reading (all PROVISIONAL):
1. **Inputs and DIN export targets are met in all three; total export and DON are not (DON 25-29 % short; total 0.038-0.049); net min is 0.064-0.069, below the F1 reference 0.116 (not closer to 0.42).** At the screen the five targets counted 4; at eq2000 the count is 2 (inputs, DIN).
2. **A gain of 0.061-0.072 g N m-2 yr-1 (58-65 % of input) remains**, with closure closed (max residual 2.5e-4): the model accumulates N in ORGN (+0.27-0.32 %/100 yr, inside the +-0.5 gate, but gain/NINPUT 0.58-0.65 against a converged 0.05). With inputs 0.10-0.12 and losses 0.04-0.05 the budget only balances if about 0.06-0.07 g N m-2 yr-1 leave by a route the model does not have: **gaseous loss (denitrification) is logged as a candidate structural gap [CE]**, alternatively inputs near 0.05 (below the expert's band) or a larger DON. Not tuned away.
3. **NPP/GPP:** at the same stage (eq y901-1000) NPP is 3.5-5.7 % below the F1 run (pass, <= 10 %); by y1901-2000 it has slid to 103.7-106.3 (-14 to -17 % against F1 y901-1000: REVIEW 10-20 %, not fail), in step with the falling AVLN (0.39 -> 0.16-0.19) and VEGNTOT (7.26 -> 5.8-6.0). **No 2000-yr no-change control was run** (it would cost 0.134 core-h against 0.102 left of the cap), so how much of the slide is the low input and how much the 1000-yr time trend is **not separated**; the A0 control shows NPP flat (126) over the first 300 yr from y1000. GPP >= 33 and LAI >= 0.10 hold (GPP 231-239, LAI 0.92-0.97). ALD within 5 cm of K.
4. **AVLN (report-only):** 2.0-2.6 ug N g-1 over L1-5, at the **low end** of the field range 2-24 (the August value 2.0 is NO3 only), layers 1-4 0.35-0.40 ug N g-1 (below it); 83-85 % of L1-5 AVLN is still in the moss layer (450-610 ug N g-1). The F1 control's 6.1 was mid-range; the lower-input state is at the bottom.
5. **Soil C:** each confirm passes the soil C gate in the last window only (-0.455, -0.448, -0.462; the previous window -0.51 to -0.53), so by the converged rule (two windows) **none is converged**; the window-to-window ratio is 0.88, so the next window (est.) is about -0.40 and two passing windows would be reached near 2100 yr (an estimate). The soil C drift effect of the DOC that would go with the DON is -0.13 points (DOC-with-DON stays out of B1 as a later default-off option [CE]).
6. **Layer 3 July limiter after B1:** still binding (84-91 raw-negative of 100 years in eq y1900-1999; 20 of 20 in the screen), but the amount it removes shrinks from -0.060 to -0.019/-0.022 g N m-2 yr-1 as AVLN falls; the output is capped at +0.002 whichever way. The score is therefore not a fit of net min to 0.42 by this block.
7. **B1 stops here (no B2).**

Files: `src/{prepB88.py,runB88.sh,anB88.py,rankB88.py,avln88.py,figR88.py}`, `data/{b1_lhs88.json,b1_prereg88.json,dataN88_b1_screen.json,dataN88_b1_rank.json,dataN88_b1_confirm.json,dataN88_b1_confirm_samestage.json,dataN88_avln_*.json}`, `b1_screen_table.md`; figs 173-174.

## 3. Item 3: A0 rerun at sol 0.022 and 0.060 with a no-DON control (300 yr each, from the §86 F1 eq restart; binR85; mode 1; BNF 0.6)

| window y201-300 | control (n_don_leach off) | sol 0.022 | sol 0.060 |
|---|---|---|---|
| **realised DON** (target 0.048 / 0.12) | 0 | **0.0463 (-3.5 %)** | **0.1189 (-0.9 %)**; y1-100 0.132, y101-200 0.126 |
| AVLN leaching | 0.4768 | 0.4716 | 0.4684 |
| NLOST | 0.4768 | 0.5179 | 0.5873 |
| gain/NINPUT | 0.205 | 0.137 | 0.021 |
| ORGN = soil N drift, %/100 yr (gate 0.5) | +0.520 (FAIL) | +0.356 (pass) | +0.069 (pass) |
| soil C drift, %/100 yr; **difference from control** | -1.194 | -1.227; **-0.033** | -1.289; **-0.095** |
| (differences y1-100 / y101-200) | | +0.006 / -0.008 | -0.032 / -0.041 |
| AVLN, g N m-2 / **difference** | 0.396 | 0.382 / -0.014 | 0.378 / -0.018 |
| NPP / **difference** | 126.3 | 124.3 / **-2.0 (-1.6 %)** | 120.8 / **-5.5 (-4.4 %)** |
| VEGNTOT | 7.219 | 7.123 | 6.812 |
| **net min L1-5, output (locked rule) / difference** | 0.1054 | 0.0994 / **-0.0060** | 0.0888 / **-0.0166** |
| net_raw / difference | 0.0479 | 0.0480 / +0.0001 | 0.0467 / -0.0013 |
| closure | closed | closed | closed |

Reading: (a) **the calibration now lands**: 0.0463 vs 0.048 (-3.5 %) and 0.1189 vs 0.12 (-0.9 %); at the §87 sol 0.020 / 0.048 the DON was 0.0434 / 0.0956. (b) With the **same-years control the DON effect is isolated**: soil C drift is worse by 0.033 / 0.095 points (DON removes no C; the cost comes from the lower NPP and litter), NPP -1.6 % / -4.4 %, net min output -0.006 / -0.017 (net_raw essentially unchanged: the output change is the limiter share, 0.0575 -> 0.0514 -> 0.0421), AVLN -0.014 / -0.018; leaching of DIN is unchanged to 1.5 %. (c) The §87 reading that the net min fall was confounded is confirmed: the same-year control gives 0.1054 where the §87 reference gave 0.1161. (d) The DON-calibrated arm 0.022 passes the soil N gate (control fails it by 0.020) and leaves gain/NINPUT 0.137; 0.060 leaves 0.021, near the converged 0.05. (e) The implied DOC (DON x 40) would be 1.85 / 4.76 g C m-2 yr-1 = a further -0.16 / -0.42 points of soil C drift (soil C 113,000 g C m-2) on top of the above, if added; not coded.
Files: `src/{prepA88.py,runA88.sh,an88.py,bk88.sh,ledgerR88.py}`, `data/dataN88_a0.json`; fig 172.

## Decisions for Elchin
1. **Approve or change the provisional values in PREREG_stageB_s88.md** (AVLN L1-5 with the 2-24 ug N g-1 range; B4 0.2-0.6 with provenance; GPP/NPP reference = the F1 same-stage run instead of "X3 fl0.03 over the same window"; winter bracket 6.3-8.9 g C m-2 month-1).
2. **fnloss reading:** the factor 0.005-1 on 0.01 was used (absolute 5e-5-0.01). If absolute 0.005-1 was meant, the as-written 0.01 is inside and the range is very different.
3. **The gain (0.06-0.07, 58-65 % of input) after B1:** log denitrification (gaseous loss) as the candidate structural gap and choose between (a) a default-off gaseous-loss term, (b) allowing inputs below 0.10 (0.05-0.06 balances the budget), (c) a larger DON (sol about 0.030 to reach 0.048 at eq2000, a linear estimate), or (d) accept the gain.
4. **Net min is not a lever of B1** (0.064-0.069 at eq2000, 0.116 before): go to B2 only after deciding whether the soil C gate needs the 2100+ yr run for the winner(s).
5. **A 2000-yr no-change control** (0.134 core-h) to separate the input effect from the 1000-yr time trend in NPP, GPP and AVLN: run it?
6. **The ALD gate** (5 cm) failed two screen samples that may be quantisation noise: keep the rule or loosen it?

## Slips
1. B1 core-h 0.4984 of 0.6 and A0 0.0544 of 0.055 are close to the caps; no cap was exceeded.
2. **No same-length control for the confirms** (see 3 above): the NPP/GPP gate was judged against the same-stage F1 run and against K, which are different stages.
3. The pre-registered ranking was fixed before the screen but, at 60 yr, it picks samples whose AVLN will pile up (est.); the three confirms all ended with a large gain, which the screen's gain column (0.04-0.07) already hinted at. The near-tie of S18 and S21 (0.0002 in net min) was settled by the rule, not by judgement.
4. A shell command of mine (a 20-s sleep) was interrupted by the parent early in the session; nothing was lost (checked the A0 runs afterwards).
5. The §86 analysis booking remark from §87 stands unchanged (not re-measured).
