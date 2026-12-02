## Section 94 (Elchin, widget t316s2645, approved Dec 1 2026 6:56 PM ET) — safety-net diagnostics, n_sink_budget, PREREG thresholds approved, B2 rethink

Standing rules applied:
- vm.sh only; n <= 75; <= 4 cores; -j1.
- Nothing removed (mv to _aside/ only); no pushes; no in-place parameters/ edits.
- New output dirs only (sites2/N2_T_R94_*); restarts never overwritten (copies of the CK restart).
- Nothing adopted.

All times are ET (UTC-5).

### Item 1 — 75-yr safety-net diagnostics, T1-only and T2-only (cap 0.01; used 0.0089 core-h)
- Sites N2_T_R94_D_T1 (n_avln_perc 1, avln_perc_r 0.3) and N2_T_R94_D_T2 (n_avln_pool 1): 75 yr from the CK restart copy, binR91, CK config + nleach_split_out 1.
- **T1-only: 0 events. T2-only: 0 events.**
  - Neither run has `integrator_safety_net.csv` or `integrator_giveup_diag.csv`; Runner.cpp creates these files only when an event occurs.
  - T1+T2 (§92 D1) had **114** events: Jun L2 62, Jul L3 16, Aug L4 3, Aug L6 33.
  - **The events are a T1 x T2 interaction.** Neither transport alone drives AVLN negative in 75 yr.
- Booked: prepsites 0.08 s, runT1 15.71 s, runT2 16.24 s.

### Item 2 — n_sink_budget (cap 0.06; used 0.0189 core-h)
**Design** (`include/SinkBudget.h`, patch `src/patchW94.py`; Soil_Bgc.cpp and ModelData.cpp only; binR94 md5 106f92d4730f0c17d7fc257c23373e5b):
- Per layer and month, the three sinks are budgeted together:
  - root extraction rx (G1-limited if the limiter were on, which it never is with n_org_uptake 1);
  - T1 outflow fo;
  - T2 net draw d2 = -(netnmin + xfer) when negative.
- The cap is S_max = max(A,0)/tau, with A = month-start AVLN and tau = n_extract_tau = 0.2, the same form as the G1 limiter.
- If S > S_max, every sink is scaled by phi = S_max/S (proportional shortfall).
- T1 is scaled on both sides: the receiving layer gets the scaled flux, so the transfer still sums to 0.
- The unpaid extraction and T2 draw stay in AVLN and are taken from ORGN of the same layer (AVLN + ORGN per layer unchanged), so mass is conserved.
- Leaching and non-pool immobilisation are not budgeted; the totnextract leach cap is unchanged.
- Default 0 (off). 1 is allowed only with n_avln_perc 1 or n_avln_pool 1; otherwise FATAL.
- **The n_org_uptake + n_extract_limiter FATAL is untouched.**
- **Not fixed, only noted:** the T1 ts>0 thaw-front test (L6 flux needs L7 ts>0), as instructed.

**Results:**

| check | result |
|---|---|
| compile + link (-j1) | Soil_Bgc 4.80 s, ModelData 5.45 s, test 1.02 s, link bin 0.72 s, link unit 1.35 s; -Werror clean |
| unit tests | new suite sink_budget_s94: 4 cases, 144 148 assertions (parse incl. bad values; phiOne; 2000 random columns: cap respected, untouched layers bit-identical, T1 sum 0, per-layer AVLN+ORGN conserved; A -> 0 gives drain -> 0). Full run of 13 suites: 88 cases, 167 110 assertions, 0 failed |
| bit-identity, switch off | B_OFF (CK + nleach_split_out 1, binR94, 75 yr) vs the first 75 yr of §91 P0 (binR91, 300 yr): **all NetCDF variables and CSVs identical**. The 36 restart-eq.nc differences are the yr-75 vs yr-300 end state and are not comparable. B_OFFT (T1+T2 + diag) vs §92 D1 (binR91, 75 yr): **identical including restart** (cmpnc3: 23 files, 112 variables, 0 different; CSVs incl. the 114 events identical) |
| FATAL check | n_sink_budget 1 without T1/T2: exit 1, "FATAL: model_settings.n_sink_budget 1 requires n_avln_perc 1 or n_avln_pool 1" |
| **confirmation, T1 r=0.3 + T2 + n_sink_budget 1, 75 yr** | **0 safety-net events, 0 give-up events** (OFF: 114). |
| N budget closure, yr 1-75 (gate85) | **closed**: residual mean -3.97e-6, max abs 2.21e-4 (OFF -2.03e-6 / 2.12e-4) |
| ON vs OFF, 75-yr means | gain 0.159 vs 0.154; NLOST -1.1 %; NPP -1.0 % (114.9 vs 116.0); NUPTAKELAB -13.6 %; NUPTAKEST +1.9 %; NUPTAKEORG -1.0 %; AVLN -1.8 %; soil N drift 0.66 vs 0.63 %/100 yr; soil C drift -0.31 vs -0.18 %/100 yr |

- 75 yr is too short for the PREREG §8/§9 window, so nothing here is a §8 score.
- Booked items:
  - build (prep 0.28, cc 11.27, link 2.07, unit 0.36 s);
  - runs (FAT 0.03, OFF 15.48, OFFT 18.33, ON 15.99 s);
  - prepsites 0.15 s;
  - compare/read (cmp 1.88, cmp2 0.95, on 0.79, layerread 0.31 s);
  - plus an unbooked 0.3 s rerun of the new suite.
- Total 67.9 s = 0.0189 core-h.

### Item 3 — PREREG: §8 thresholds APPROVED (0 core-h)
Appended as §9 to `regs88/PREREG_stageB_s88.md`:
- ±5 % on (a) and (b), +10 % on (c);
- carry if at least 2 improve and none worsens.

### Item 4 — B2 rethink (plan only; 0 model core-h; read 0.26 s booked)
See `regs94/PLAN_B2_rethink_s94.md` and fig188.

- **The +5036 is a cold-start number** (init params, mineral C 175 000). From the **CK restart** (mineral C 96 264, N 2 257), C:N 21 needs:
  - +2 327 for the full column;
  - **+985 for B2a** (top mineral 0.25 m to max ALD + 0.5 = 1.25 m): active +772, permafrost +213;
  - +1 341 for B2b (the rest).
  - Arms: 18.9 → B2a +1 151; 22.5 → +886; 24.6 → +767.
- The top mineral layers L4-L6 have C:N 311 / 350 / 139 and take 590 of the 985.
- **[CE] check failed:** the ORGN gain is not in the B2a layers.
  - Over 2000 yr: deep mineral +309, B2a band -130, organic -24.
  - Over the last 1000 yr: deep +127, B2a -13, organic -22.
  - The deep gain is uniform per unit thickness, +30.3 g N per m per 1000 yr, down to 5.45 m. This means a process adds N to frozen layers in proportion to dz, so the "frozen inert" premise does not hold for CK as run. The mechanism is not identified [U]; a 0-core-h code read is proposed before B2a.
- Lead option: B2a from the CK restart at C:N 21 (sensitivity arms 18.9 / 22.5 / 24.6), with n_sink_budget on, after the mechanism check. B2b goes with it for projections, or is tapered.
- Pre-registered:
  - stranding flag (organic-band and active mineral AVLN <= 2x CK);
  - C:N drift;
  - retained gain;
  - X3 carbon-band check.
- Estimated cost about 0.11 core-h.

### Core-h
| item | used | cap |
|---|---|---|
| 1 | 0.0089 | 0.01 |
| 2 | 0.0189 | 0.06 |
| 3 | 0 | – |
| 4 | 0.0001 (read) | 0 model runs |
| **total** | **0.028** | |

### Slips
- A 0.3 s rerun of the new unit suite (utW94 -ts=sink_budget_s94) was not booked; it is included in the item-2 total by estimate.
- Item 1: awk/wc printed "no such file" for the missing event CSVs. It was harmless (absence = 0 events, confirmed in Runner.cpp).
- During the restart-exclusion check I ran a leftover no-op Python stub inside the booked cmp2 step. It is harmless and booked.
- LEDGER.txt already contains the three §93 lines twice (an append from §93 repeated). I left it as is because the ledger is append-only; flagged here.

### Decisions for Elchin
1. **n_sink_budget:** run the 300-yr §8/§9 scoring arms against P0 for (i) T1 r=0.3 + T2 + budget and (ii) T1 r=0.3 + budget? Estimate about 0.02 core-h each. The budget does nothing when there are no events (T1-only had 0 events), so (ii) is probably identical to T1-only. Proposal: (i) only, plus T2 + budget.
2. **B2:** approve warm start from the CK restart (B2a +985 at 21) in place of the section 93 cold start (+6 255 at 21)?
3. **Deep frozen ORGN gain** (+0.030 g N m-3 yr-1, all of CK's net N gain): approve a 0-core-h code read to identify it before any B2a work?
4. X3 carbon band: which definition and window should the B2a NPP-rise check use?
