# Section 91: T4 output, 300-yr pre-screen of T1 / T2 / T1+T2 from the CK restart, two output-only checks (local, PROVISIONAL, not adopted). Item 2 (2000-yr screen) NOT run: held for Elchin's lock of the r rule

Request (Elchin, widget t313s2596, Dec 1 2026 5:49 PM ET; steering 5:51 PM ET with the Calibration-expert's PROVISIONAL r-selection rule, window yr 201-300, delta vs CK over the same years; stop before the 2000-yr arms). calib-elchin via vm.sh, 1 core per run (<= 4 in parallel), -j1 builds, no rm (mv to _aside/), no push, parameters only in site copies, new output dirs only, restarts copied (never overwritten).

## 0. Core-h (`out/N2_T_R91_*.time`)
| item | what | s | core-h | cap |
|---|---|---|---|---|
| 4 (T4 output) | patch + compile Integrator/Cohort/ModelData + test, links, unit suites, 2 x 75-yr identity runs | 56.2 | **0.0156** | booked separately (small) |
| 1 (pre-screen) | 6 site copies, 6 x 300-yr runs (66.6-74.2 s each, 1 core), scoring, gate-4 physics check, safety-net check | 428.5 | **0.1190** | 0.12 |
| 3 (output checks) | analysis CPU only (existing output) | 2.2 | **0.0006** | 0 + logged |
| figures | figR91.py on the VM | 5.9 | 0.0016 | |
| 2 (2000-yr) | not started (steering: wait for the locked rule) | 0 | 0 | 0.45 reserved |

## 1. Item 4: T4 output variables (NLSPLIT, `include/NLeachSplit.h`, `model_settings.nleach_split_out`, default 0)
- Output-only monthly CSV `<output_dir>/nleach_split.csv` (stage, yr, m, over, drain, avlnlost, orgnlost, blackhole), written only when requested. Not a NetCDF spec variable: a spec variable would need Runner/OutputEstimate changes; the CSV follows the bageq_layer.csv pattern.
- over / drain = `Soil_Bgc::leach_over` / `leach_drain` (the two leaching terms after the supply cap, n_leach_fix 1; with n_leach_fix 0 everything is booked as drainage), integrated over the month with the same RKF45 weights as the state (hooks next to every BAGEQ hook in Integrator: reset / save_stage / accept / snapshot / restore / finish). No Soil_Bgc change.
- Unit suite `nleach_split_s91` 4 cases (parse/validation/reset, RKF-weighted accumulation and roll-back, n_leach_fix 0 booking, parts from deltan incl. T4 factors); with 11 existing N/integrator suites 84/84 cases, 22,962 assertions pass (run from tests/unit/).
- binR91 md5 79c7f3ea21f87ee546582ce328aa73ae (b85 objects + b90 Soil_Bgc.o + b91 Integrator/Cohort/ModelData + b87 RestartData). Identity, 75-yr continuations of the CK restart vs I0 (binR87, §90): J1 (keys absent) and J2 (nleach_split_out 1): all 24 non-runtime output files byte-identical, run_status.nc total_runtime only; J2 adds nleach_split.csv. Monthly over + drain - avlnlost max 2.3e-8 g N m-2 (float32 state); yearly sum = NLOST - DONLOST to 8e-10. Overland share of the AVLN loss in CK: 0.9999 (0.464 vs 0.00004 g N m-2 yr-1).
- The compile happened before the screens; the screens used binR91 with `nleach_split_out 1`, shown bit-identical in all other outputs (J2).

## 2. Item 1: 300-yr pre-screen (continuations of copies of the N2_T_R89_C_K restart, CK config + the arm keys + nleach_split_out 1; window yr 201-300)
The same-years control is P0 = the off continuation (binR91 keys absent path = binR87 = CK, bit-identical); CK's own last window (y1901-2000) is the stage reference of §90. r = 0 reproduces off (§90 run I3, bit-identical).

| yr 201-300 | P0 off (=CK) | T1 r=0.1 | T1 r=0.3 | T1 r=1.0 | T2 | T1 r=0.3 + T2 |
|---|---|---|---|---|---|---|
| net min L1-5, scored output (report only) | 0.0748 | 0.0639 | 0.0364 | -0.0401 | 0.0533 | 0.0144 |
| net min L1-5 net_raw (report only) | 0.0469 | 0.0332 | -0.0003 | -0.1102 | -0.0715 | 0.0132 |
| NPP g C m-2 yr-1 (delta %) | 111.4 | 113.3 (+1.7) | 117.6 (+5.6) | 123.6 (+10.9) | 115.2 (+3.4) | 119.4 (+7.1) |
| GPP (delta %) | 250.7 | 254.5 (+1.5) | 257.2 (+2.6) | 267.5 (+6.7) | 255.4 (+1.9) | 260.7 (+4.0) |
| L3 July limiter binds (frac. of yr) | 0.94 | 0.96 | 1.00 | 1.00 | 1.00 | 0.00 |
| L3 July forgiveness g N m-2 yr-1 | 0.0278 | 0.0305 | 0.0362 | 0.0679 | 0.1252 | 0.0000 |
| L3 July net_raw | -0.026 | -0.029 | -0.035 | -0.072 | -0.150 | +0.019 |
| AVLN L0 / L1 / L2 / L3 | .290/.0088/.0061/.0095 | .282/.0119/.0064/.0099 | .265/.0150/.0070/.0103 | .213/.0198/.0088/.0129 | .251/.0013/.0003/.0128 | .259/.0363/.0040/.0078 |
| L0 share of L0-4 AVLN | 0.92 | 0.91 | 0.89 | 0.83 | 0.94 | 0.84 |
| organic L1-3 ug N/g (L1, L2, L3) | 0.70 (4.8, 1.5, 0.3) | 0.81 (6.5, 1.6, 0.3) | 0.92 (8.2, 1.7, 0.4) | 1.18 (10.9, 2.1, 0.4) | 0.41 (0.7, 0.1, 0.4) | 1.37 (19.9, 1.0, 0.3) |
| mineral AVLN (x off) / above-ALD AVLN (x off) | 0.049 / 0.329 | 1.02 / 1.00 | 1.05 / 0.96 | 1.11 / 0.82 | 0.91 / 0.84 | 0.98 / 0.97 |
| N gain | 0.097 | 0.115 | 0.142 | 0.219 | 0.142 | 0.148 |
| DIN export (overland part) | 0.467 (0.467) | 0.448 | 0.421 | 0.340 | 0.420 | 0.414 |
| DON export (delta %) | 0.0363 | +1.9 | +3.3 | +15.7 | +6.1 | +6.3 |
| soil C / N drift %/100 yr | -0.27 / +0.41 | -0.23 / +0.48 | -0.17 / +0.58 | -0.09 / +0.89 | -0.21 / +0.59 | -0.13 / +0.61 |
| closure (res mean / max) | closed | closed | closed | closed | closed | closed (safety net) |
| integrator safety-net events (300 yr) | 0 | 1 | 0 | 0 | 0 | **418** (132 forced months in yr 201-300) |
| window ALD m (max single-yr diff) | 0.693 | 0.702 (0.15) | 0.701 (0.15) | 0.687 (0.15) | 0.680 (0.15) | 0.685 (0.15) |

Gate 4 (T5/ALD): soil temperature at 5 cm is not an output; ALD, energy_daily.csv and water_daily.csv were compared with P0. They differ in every switched-on arm, but only **after** the vegetation differs: T1 arms VEGC/NPP first differ in June of year 1, water/energy first differ on day 181 (1 July); T2: July / day 212. N -> vegetation -> monthly LAI -> canopy energy and water -> soil (dynamic_lai 1). Read as a feedback, not a code bug (the switches only change `del_sois.avln` / `netnmin`); no physics change appears before the vegetation changes.

### Rule (Calibration-expert, PROVISIONAL) applied
| gate / criterion | P0 | r=0.1 | r=0.3 | r=1.0 | T2 | r=0.3+T2 |
|---|---|---|---|---|---|---|
| G1 N conserved / closed | pass | pass | pass | pass | pass | pass (via 418 safety-net completions) |
| G2 DIN <= 0.02 | **fail** (0.47) | fail (0.45) | fail (0.42) | fail (0.34) | fail | fail |
| G2 DON drop <= 10 % | pass | pass (rises) | pass | pass | pass | pass |
| G3 NPP / GPP within 10 % | - | pass | pass | **fail** (NPP +10.9 %) | pass | pass |
| G4 T5/ALD unchanged | - | differs (veg feedback) | differs | differs | differs | differs |
| G5 mineral / above-ALD AVLN <= 2x | - | pass | pass | pass | pass | pass |
| G5 organic 2-24 ug/g | **fail** (0.70) | fail (0.81) | fail (0.92) | fail (1.18) | fail (0.41) | fail (1.37) |
| A bind <= 50 % and forgiveness halved | no | no (worse) | no (worse) | no (worse) | no (worse) | **yes** |
| B L0 share <= 50 % | no | no | no | no | no | no |

**What the rule selects: no r qualifies.** Every arm, the off control included, fails G2 (absolute DIN <= 0.02) and the G5 organic band; under the literal gate-4 wording every switched-on arm also fails (the ALD change is a vegetation feedback). Criterion B is not met by any arm (best 0.83 at r = 1.0), and criterion A is met by no T1-alone arm: **A gets worse monotonically with r** (bind 0.94 -> 0.96 -> 1.00 -> 1.00, forgiveness 0.028 -> 0.031 -> 0.036 -> 0.068). Reason: immobilisation demand grows with the layer's own AVLN (getNimmob), so the extra AVLN that percolation brings to layer 3 raises its July demand more than the supply (L3 July net_raw -0.026 -> -0.072).
Fallback clause ("carry the r with the most relief that passes the gates, report percolation as insufficient"): no r passes the gates as written. Reading the two gates that the off control itself fails (G2 absolute DIN, G5 band) and gate 4 (feedback) as non-discriminating, r = 0.1 and 0.3 pass and r = 1.0 fails G3; on A the least-bad is r = 0.1, on B the best passing is r = 0.3. **Percolation alone is insufficient (counter-productive on A).**
Checks: A, B and L0 overland loss are monotonic in r (overland 0.448 / 0.421 / 0.339; B 0.91 / 0.89 / 0.83; A worse each step); r = 0 = off (§90). T1+T2 used r = 0.3 (the instruction's middle value; the T1 arms do not clearly favour another: A favours 0.1, B favours 1.0, 1.0 fails G3); T2 kept, it adds the whole A effect (forgiveness 0.036 -> 0 vs T1 r=0.3), far above the 10 % threshold. T2 alone makes A worse (forgiveness 0.125: the pool drains L1-2 AVLN to 0.7 / 0.1 ug/g and L3 demand rises).
**Flag on T1+T2:** the only arm meeting A ran with 418 integrator safety-net events (1.3-1.5 forced months per year, June 257 / July 50 / Aug 111 over 300 yr) against 0-1 in every other arm and 2 in CK's 2000 yr. A also holds in the 86 July months without a forced step (L3 July net_raw >= 0 in all of them), but the combination is numerically stiff and must be understood (or damped) before a 2000-yr arm is meaningful.
Net min, NPP, ORGN gain and C:N are reported only, not used for r.

ORGN change by layer vs off (yr 201-300 mean, g N m-2; L1, L2, L3, L4-6): r=0.1 +0.4, +0.6, +1.1, +0.3; r=0.3 +1.0, +1.4, +3.6, +1.2; r=1.0 +3.0, +4.1, +11.8, +3.8; T2 0.0, 0.0, +6.3, +1.3; r=0.3+T2 +2.0, +2.8, +2.5, +2.1.

## 3. Item 3: output-only checks (CK and the B1 confirms CS11 / CS12 / CS21, 2000-yr eq, existing output)
| | ORGN change y1-100 -> y1901-2000: moss / organic / mineral (g N m-2) | slope last 100 yr organic / mineral (g N m-2 yr-1) | bulk C:N | organic C:N | mineral C:N |
|---|---|---|---|---|---|
| CK | 0 / -37.0 / +186.8 | -0.013 / +0.113 | 79.6 -> 45.4 | 76.8 -> 99.8 | 79.8 -> 42.8 |
| S11 | 0 / -44.3 / +162.7 | -0.019 / +0.093 | 79.6 -> 45.8 | 77.3 -> 106.9 | 79.8 -> 43.2 |
| S12 | 0 / -46.7 / +151.4 | -0.018 / +0.085 | 79.6 -> 46.1 | 77.1 -> 108.5 | 79.8 -> 43.4 |
| S21 | 0 / -49.0 / +143.4 | -0.013 / +0.075 | 79.6 -> 46.2 | 77.3 -> 111.1 | 79.8 -> 43.5 |
(1) **The whole ORGN gain lands in the mineral layers; the organic horizon loses N** in all four runs (the mineral slope is about the column gain of 0.1). (2) **Bulk and mineral C:N fall toward the litter C:N** (lcclnc 41.3; SOM C:N nmincnsoil 29.7) and are still falling at y2000; **the organic-horizon C:N rises away from both** (77 -> 100-111). Organic C:N uses SHLWC + DEEPC over the organic-layer ORGN; C by layer is not an output.

## 4. Decisions for Elchin
1. Lock (or amend) the r rule. As written it selects nothing: G2 (DIN <= 0.02) and the G5 band are failed by the off control itself and cannot discriminate; gate 4 fails on a vegetation feedback. Options: make G2/G5 relative to CK ("not worse"), and G4 "no change before the vegetation changes".
2. Given that T1 alone worsens A at every r, which 2000-yr arms (0.45 core-h reserved, 3 arms about 0.40)? Proposed if the relative reading is accepted: T1 at r = 0.1 (least-bad on A, rule fallback) or 0.3 (best passing B), T2, and T1 r = 0.3 + T2, **but only after the T1+T2 safety-net stiffness is diagnosed** (a 75-yr diagnostic of the forced months is about 0.005 core-h).
3. The organic band and the DIN target: the whole model family sits at 0.4-1.4 ug/g organic and 0.34-0.47 DIN (overland, 99.99 %) export; is the overland flush (T4 overland factor) the next lever rather than percolation?
4. Item 3 shows the 2000-yr gain going to mineral N with organic C:N rising: accept as a known structural feature or open a task.

## 5. Slips
- None of the rule types: no rm (replaced files moved to `_aside/`: b91/src/_aside/*.orig, nextract/_aside/p91dry, _aside/s91), no push, no parameter edits, 1 core per run, <= 4 in parallel.
- The box workspace had been reset before this section (local helper scripts vm.sh / put81.sh missing); recreated from their known content, no other effect.
- First scoring pass printed NaN warnings for layers below numsl (harmless); the gate-4 and safety-net checks were added after the first pass (booked).
