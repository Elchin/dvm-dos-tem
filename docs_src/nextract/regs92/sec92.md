## Section 92: safety-net diagnostic (T1 r=0.3 + T2), 2000-yr r screen with the LOCKED amended rule, fnloss_over_factor pre-screen (local, nothing adopted)

Approved by Elchin on 2026-12-01 at 18:11 ET (t314s2610), with steering at 18:13 ET. Runs on calib-elchin with binR91 (md5 79c7f3ea…, unchanged), each started from a **copy** of the CK restart (N2_T_R89_C_K, restart md5 6cb576da…).
- New sites: sites2/N2_T_R92_{D_D1, D_D0, F_F10, F_F03, F_F01, L_R01, L_R03, L_T2}.
- No code changes, no parameter edits, no rm.
- The only spec additions are output rows: NUPTAKEST/LAB/ORG per PFT yearly, plus monthly LAI in D runs only.
- The rules were written to `src/rules92_predefined.md` at 18:14 ET, before any run.

### Core-h (1-core runs; .time files under out/N2_T_R92_*)

| item | cap | used | detail |
|---|---|---|---|
| 1 diagnostic | 0.01 | 0.0059 booked (about 0.007 with 4 unbooked sub-second queries) | D1 75 yr 18.35 s, D0 2 yr 0.58 s, analysis 2.19 s |
| 3 fnloss pre-screen | 0.06 | 0.0599 | 3 × 300 yr = 206.3 s; analysis 6.77 s plus a 2.58 s failed analysis call (my path typo); 0.003 arm dropped for the cap |
| 2 2000-yr screen | 0.45 | 0.4309 | R01 499.5, R03 505.4, T2 518.0 s (timeout was 520 s); analysis 28.2 s; T1 r=0.3+T2 dropped for the cap |

### Item 1: what triggers the T1 r=0.3+T2 safety-net events (75 yr, D1; report only)

The 114 give-ups match the first 75 yr of the §91 300-yr R03T2 run exactly (deterministic). They fall in 68 of 75 years. The safety net delivers 0.067 g N/m²/yr, which is large next to the 0.10 g N/m²/yr gain.

All 114 are `negative_pool` on **AVLN**:

| month / layer | n | layer type | in T2 pool | t0 at give-up |
|---|---|---|---|---|
| Jun L2 | 62 | fibric | yes (pool = L1–L3) | 0.50–0.95 |
| Jul L3 | 16 | humic | yes | 0.86–1.0 |
| Aug L4 | 3 | mineral | no | 0.87–0.92 |
| Aug L6 | 33 | mineral (thaw front) | no | ≈1.0 |

- **The trigger variable is the root N extraction request.** At every event, `rtnextract` = 0.95 × month-start AVLN, with a median ratio of 0.950. This is the CK `n_uptake_shared_cap 3` per-layer budget.
- **The extraction request is a constant flux for the whole month.** CK runs with `n_extract_limiter` off, so `Soil_Bgc::deltastate` subtracts `rtnextract` without feedback from the current AVLN.
- **The layer's own net min is positive at every event.** The new sinks are AVLN-proportional: the T2 pooled draw for pool members, and T1 percolation out of the layer. Together with the constant 95 % budget, they empty the layer before the month ends. RKF45 then rejects down to dt_min (9.5e-7) and gives up.
- **So the cause is the interaction between the month-start extraction budget and the new sinks, not the pooled transfer alone.**
  - Only 38 of 114 events have any bageq forgiveness (net_post ≠ net_raw), so the L3 bageq limiter is not the trigger.
  - The pooled transfer is the extra sink in the 78 pool-member events.
  - In the 36 mineral events (L4, L6), outside the pool, the extra sink is T1 percolation out. This applies with T2 on: T1 alone gave 0–1 events in 300 yr and T2 alone gave 0.
  - Why T2 moves the L6 thaw-front state into this regime was not resolved. A per-term trace would need code instrumentation, which was not done (report only).
- **LAI question: no.** In year 1, GPP and NPP differ in **June** (D1−D0 +0.034 and +0.028 g C/m²), and so does VEGC.
  - LAI is identical through June. It first differs in July (month 6), and the difference grows in August (−0.025).
  - Water and energy first differ on day 181, which is 1 July.
  - Only soil-N terms are switched, so the chain is N → GPP/NPP (June) → leaf C → LAI (July) → physics (from 1 July).
  - The June divergence is the GPP N-limitation responding to N. The LAI response is the July step that carries it into physics.
  - Year-1 uptake output D1−D0: NUPTAKEST −0.010, NUPTAKELAB +0.007, NUPTAKEORG −0.003 g N/m².
- Figure: fig183.

### Item 3: fnloss_over_factor pre-screen (300 yr, years 201–300 vs the §91 off arm P0, same start and years)

| factor | DIN (overland) | DON | L0 AVLN | L0 share | organic µg/g | moss N uptake L0 budget / output | NPP | retained gain | net min out / raw |
|---|---|---|---|---|---|---|---|---|---|
| off (1) | 0.4665 (0.4665) | 0.0363 | 0.29 | 0.92 | 0.70 | 0.133 / – | 111.4 | 0.097 | 0.075 / 0.047 |
| 0.1 | 0.4231 (0.4229) | 0.0378 | 1.63 | 0.98 | 0.80 | 0.177 / 0.191 | 117.7 (+5.6 %) | 0.139 | 0.072 / 0.039 |
| 0.03 | 0.4162 (0.4155) | 0.0371 | 5.03 | 0.99 | 0.85 | 0.184 / 0.189 | 119.6 (+7.3 %) | 0.147 | 0.070 / 0.037 |
| 0.01 | 0.4072 (0.4052) | 0.0386 | 14.71 | 1.00 | 0.86 | 0.191 / 0.191 | 119.8 (+7.5 %) | 0.154 | 0.068 / 0.033 |

- **Gates.** All three arms pass G1 (closure), G2' (DON), G3 (NPP/GPP), G4 (veg day 151 before physics day 212), G5 band and G5 mineral. All three **fail G5 above-PT AVLN ≤ 2× off**: 1.7, 5.1 and 14.8 g N/m² against 0.33.
- **Pre-defined rule outcome: forward none.** No value reaches DIN ≤ 0.02, and the smallest tested value (0.01) fails a gate. 0.003 was not run (cap).
- **Mechanism.** The overland loss is proportional to L0 AVLN. Cutting the factor makes L0 AVLN pile up until the export is almost restored: a 100× cut lowers DIN by only 13 %.
  - So the lever stores N in L0 instead of retaining it in the soil system.
  - Soil-N drift is 0.57–0.64 %/100 yr, against 0.41 off.
- Figure: fig184.

### Item 2: 2000-yr screen, years 1901–2000 vs CK y1901–2000 (LOCKED rule, amended G2/G4/G5)

| arm | NPP (vs CK) | GPP | DIN | DON | L3 Jul binds / forgiveness | L0 share | organic µg/g | organic C:N | implied mineral uptake | net min out / raw | soil-C windows Δ | gates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CK | 112.2 | 255.0 | 0.462 | 0.0390 | 0.99 / 0.0323 | 0.92 | 0.73 | 99.8 | 0.217 | 0.078 / 0.046 | −0.43 % | ref |
| T1 r=0.1 | 109.0 (−2.9 %) | 245.4 | 0.453 | 0.0368 | 0.96 / 0.0248 | 0.92 | 0.74 | 106.2 | 0.206 (−5 %) | 0.058 / 0.033 | −0.004 % | all pass |
| T1 r=0.3 | 117.5 (+4.7 %) | 255.0 | 0.422 | 0.0379 | 1.00 / 0.0353 | 0.89 | 0.92 | 98.1 | 0.213 (−2 %) | 0.035 / −0.001 | +0.009 % | all pass |
| T2 | 113.7 (+1.3 %) | 256.1 | 0.418 | 0.0381 | 1.00 / 0.1218 | 0.95 | 0.40 | 97.0 | 0.235 (+8 %) | 0.052 / −0.068 | +0.002 % | fails G5 band |

**Output uptake** (g N/m²/yr, no CK equivalent):

| arm | NUPTAKEST | NUPTAKELAB | NUPTAKEORG | moss (PFT 4–5) |
|---|---|---|---|---|
| T1 r=0.1 | 1.58 | 0.24 | 1.61 | 0.166 |
| T1 r=0.3 | 1.65 | 0.27 | 1.71 | 0.162 |
| T2 | 1.51 | 0.36 | 1.63 | 0.190 |

The ST and LAB figures are an order of magnitude above the implied soil-AVLN budget, so do not compare them with it.

- **Convergence.** All arms have the last two 100-yr soil-C windows within 0.5 % and closure "closed". Soil-N drift is 0.43 for r=0.1 and 0.53–0.54 for r=0.3 and T2.
- **G4.** Vegetation first differs in June (T1) or July (T2). Physics first differs on 1 July or 1 August. All pass.
- **Criteria.** A: no arm (binds 0.96–1.00, against ≤ 0.5). B: no arm (0.89–0.95, against ≤ 0.5).
- **Selection outcome: none qualifies, so percolation is reported as insufficient**, and the rule carries "the r with most relief that passes the gates".
  - Both r=0.1 and r=0.3 pass the gates, and "most relief" is not defined in the rule. Read A-first, r=0.1 relieves more (binds 0.96, forgiveness −23 % vs CK). r=0.3 relieves B more (0.89 against 0.92) but worsens forgiveness (+9 %).
  - **Carried: T1 r=0.1, by the A-first reading. Flagged for Elchin.**
  - Caveat: CK's window is 2000 yr earlier than the arms' window. The off continuation itself lowered forgiveness by 14 % in 250 yr (P0 0.0278 against CK 0.0323), so most of r=0.1's relief may be off-drift.
- **Checks.**
  - Monotonic in r over {CK = r 0, 0.1, 0.3}: L0 share (0.919, 0.917, 0.892) and DIN/overland (0.462, 0.453, 0.422) are monotonic. A is not: binds go 0.99, 0.96, 1.00, and forgiveness goes 0.032, 0.025, 0.035.
  - r=0 reproduces off: bit-identical (shown in §90/§91).
- **T1+T2:** not run (cap), so the "drop T2 if it adds < ~10 % on A" test was not applied.
- Figure: fig185.

### Decisions for Elchin
1. **r carry ambiguity.** "Most relief" is undefined, and the choice is r=0.1 (A-first) or r=0.3 (B-first). The off-drift caveat applies. Percolation is insufficient for A and B at r ≤ 0.3, consistent with §91 (r=1.0 also fails A and B).
2. **The expert's proposal to replace A/B with plant N uptake vs CK, organic C:N and organic band.** These were reported as report-only above. Elchin decides.
3. **Safety-net mechanism (item 1).** Any fix would touch the extraction budget/limiter coupling, for example running with n_extract_limiter, or counting the T1/T2 sinks in the 0.95 budget. No fix was made.
4. **fnloss_over_factor is not a DIN-export lever** at 300 yr: export recovers through L0 AVLN accumulation. The 0.003 arm was not run.
5. **The fifth arm, fnloss 0.01 with BNF 0.15, was NOT approved** and was not run. Decide whether to run it.
6. **Next block, expert recommendation:** B2 N-follows-C initialisation of the mineral layers. Not done.
7. **Repo-wide initsoln flag (CMT31, bogs).** Noted only; not done.

### Slips
- An item-3 analysis call ran with a malformed site path. It failed after 2.58 s CPU, which is booked to item 3. Item 3 then landed at 0.0599 of the 0.06 cap.
- The T2 2000-yr arm took 518 s against a 520 s timeout. It completed (EXIT 0), but the margin was thin.
- About 4 sub-second ad-hoc read queries were not booked; they are included in the ~0.007 estimate for item 1.

Figures: docs_src/figures_hg_t2/hg_t2_fig183_safetynet_diag_lai.png, fig184_fnloss_prescreen.png, fig185_screen2000.png. Box copies are in /workspace/hg/nloss/figs/.
