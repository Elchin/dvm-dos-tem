## Section 96 (Elchin, widget t318s2668, approved Dec 1 2026) — gate-on controls, fallback counter, candidates carried, tau sensitivity

Standing rules applied:
- vm.sh only; n <= 75; <= 4 runs at once, 1 core each; -j1.
- Nothing removed (mv to _aside/ only); no pushes; no in-place parameters/ edits.
- New output dirs only; copies of the CK restart; nothing adopted.

All times are ET (UTC-5). Calibration-expert steering (7:34 PM, PROVISIONAL) is marked [CE].

### Item 1 — gate-on controls, 300 yr from the CK restart, binR94 (cap 0.04; used 0.0399 core-h)
Runs: N2_T_R96_G_G1 (CK + d2m_transfer_gate 1) and N2_T_R96_G_G1R (+ rh_frozen_mode 1; the CK config sets rh_frozen_mode 0 explicitly, so the override is recorded in the run record). Reference: P0 (same start, binR91, gate 0; bit-identical to binR94 off, §94). Analysis: `g96b.py` (read on the VM), plus depth/order matching of mineral layers on the box (the organic layer thickens, so the column shifts down by 0.024 m in G1 and 0.074 m in G1R, and G1R has 2 more organic layers).

**What gate 1 does with the blocked transfer (code read, `deepCarbonTransfer` gate-1 branch):**
- Donor removal is scaled by f = thawed receiver thickness above max(ALD, previous-year ALD) / 5.2 m, about 0.1.
- The blocked part **stays in the humic donor**; nothing is dropped, so N is conserved.
- Receivers get the moved part by thawed thickness.

| check ([CE] pre-registered) | P0 (gate 0) | gate 1 | gate 1 + rh_frozen_mode 1 |
|---|---|---|---|
| (1) frozen-layer N gain (L9-L18, g N per m per kyr) | +25.75 | **0.000** | **0.000** |
| (2) frozen-layer dC (g C m-1 yr-1) | -0.50 (input minus RH) | -1.25 (= frozen RH) | **-1.25: rh_frozen_mode 1 does NOT stop deep frozen RH** |
| frozen-layer C:N drift (%/kyr) | -6.6 to -7.7 | -5.7 to -6.6 | -5.7 to -6.6 |
| (3) closure yrs 201-300 (residual mean / max) | closed 4e-6 / 2.2e-4 | closed -1.7e-6 / 3.7e-5 | closed -4e-8 / 3.9e-5 |
| (4) net N gain g N m-2 yr-1 (yrs 201-300) | 0.0972 | 0.0914 (-6 %) | 0.1130 (+16 %) |
| column N after 300 yr (CK end 2362.8) | 2392.7 | 2389.5 | 2396.6 |
| organic N (types 1-2; CK 105.7) | 102.3 | **128.6** | **147.3** |
| organic C (CK 10 559) / thickness (CK 0.241 m) | 10 507 / 0.239 | 11 683 / 0.263 | 14 062 / 0.313 |
| humic-layer C:N (CK L3 106) | 109 | 97 | 106-107 |
| (5) NPP g C m-2 yr-1 | 111.4 | **123.9 (+11.2 %)** | **132.0 (+18.5 %)** |
| soil C (yrs 201-300) | 106 027 | 106 104 | 109 376 (+3.2 %) |
| MINEC drift %/100 yr | -0.27 | -0.58 | -0.36 |
| CN_org (§8 b metric) | 102.4 | 92.0 | 96.5 |
| (6) ALD m | 0.693 | **0.638** | **0.645** |
| first difference vs P0 | – | energy/water daily day 177 of yr 0; NPP and ALD differ from yr 0 | same |

- **The 0.099 net gain does not disappear.** Gate 1 lowers it by only about 6 %. The N that CK buried in the permafrost layers (0.118 g N m-2 yr-1 into L9-L18 in P0) now stays in the humic and organic layers: humic N +18 g and organic N +23 g in 300 yr, humic C +1 125 g.
- The organic layer thickens, insulates (ALD -8 %), and NPP rises 11 % (18 % with rh_frozen_mode 1). Measured against P0, these arms would fail G3 (±10 %) and check (6) (ALD change).
- **rh_frozen_mode 1 does not stop deep frozen respiration.** Frozen-layer dC is identical to 3 digits with and without it. What it changes is the active-layer and organic part: organic C +20 % vs G1, active mineral layers gain C, and NPP +7 % vs G1. The deep frozen RH comes from the legacy `rhmoistfrozen` path (ts < 0), which mode 1 does not reach below the permafrost table [U on the exact branch].
- **Deep C:N profile criteria ([CE], PROVISIONAL, not locked), applied to gate 1:**
  - process-consistent: **no** (frozen C respired, N kept);
  - drift < 1 %/kyr: **fails** (-5.7 to -6.6 %/kyr in permafrost layers);
  - organic 36-79: L1 77 and L2 79 pass; the humic donor L3 at 97 **fails**;
  - active mineral 18.9-22.5: **fails** (280 / 278 / 144 / 40);
  - permafrost mineral 37-38: unverified, flagged;
  - gate-boundary step: **present** (L6 144 → L7 40, as in P0).
  - Gate 1 + mode 1 fares the same or worse (humic 106-107; active mineral 545 / 351 / 163).
- **Implication:** neither arm makes the deep initial C:N permanent, because frozen RH keeps lowering it. If frozen RH is stopped by a new switch, the initial deep C:N becomes permanent, B2b (deep N) becomes the relevant B2 for projections, and B2a is probably unnecessary [CE].
- **Repo-wide flag:** `deep_carbon` defaults to 1 in ModelData, so every run without the key uses the ungated transfer.
- **Not computed for cap reasons:** §8 metrics (a) U and (c) org µg/g, and plant uptake for the gate arms (NUPTAKE output was written).
- Booked:
  - runs G1 68.03 s and G1R 73.42 s;
  - a failed G1R start 0.19 s (prep refused the rh_frozen_mode override; slip);
  - prep 0.11 s;
  - analysis 0.61 s (failed format, slip) + 1.18 s.
  - Total 143.5 s.

### Item 2 — n_sink_budget ORGN fallback counter (cap 0.01; used 0.0097 core-h)
- **Code:** `include/SinkBudgetDiag.h` (namespace sbdiag), patch `patchW96.py` on b94 Soil_Bgc/ModelData and b91 Integrator/Cohort, tree b96, **binR96 md5 3ff14529065b31c8eebe6059e6afaa7e**.
  - Switch `sink_budget_diag` (default 0; 1 requires n_sink_budget 1, otherwise FATAL).
  - The per-layer payback (1-phi)·rx and (1-phi)·d2 is integrated with the integrator's RKF45 weights over accepted steps (rolled back on forced steps, like BAGEQ/NLSPLIT).
  - Output: `sink_budget_fallback.csv` (column and L0-L11 values, monthly). Output only.
- **Tests:** new suite sbdiag_s96 (parse, RKF integration and roll-back, payback split). 13+2 suites: 91 cases, 167 136 assertions, 0 failed.
- **Bit-identity:**
  - diag 0, 10 yr: all NetCDF and CSV identical to the §94 confirmation run (binR94); the only differences are the restart files, which hold a different year.
  - diag 1, 25 yr: identical as well, plus the new CSV, so the counter is output-only.
- **Amount (T1 r=0.3 + T2 + budget, tau 0.2, 25 yr):** **5.47 mg N m-2 yr-1** in total:
  - root extraction 4.38 (L2 4.21);
  - T2 draw 1.09 (L2 0.65, L1 0.36);
  - June 98 %, the rest July/August; no forced months.
  - That is 0.15 % of plant N uptake (3.65) and 0.9 % of NINPUT.
- **Correction to §95:** I estimated "at least 0.06-0.1"; the measured value is 10-20x smaller. The fallback is negligible for NPP: the -1.0 / -1.1 % NPP of the budget arms comes from the scaled T1/T2 fluxes, not the fallback.
- **Plan, option (a), drop unpaid demand** ([CE]: feed the existing vegetation N-limitation path, no new route):
  - T2 part: keep the current per-layer reduction of the immobilisation credit, but cap it at the layer's own immobilisation of the step. ORGN that existed before the step is never used.
  - Root-extraction part:
    - AVLN is debited only phi·rx; ORGN is not touched.
    - The month's integrated unpaid rx (the sbdiag accumulator, kept on in this mode) goes after the soil step to the **existing** `Vegetation_Bgc::applyUptakeCut(cut)` path. Under n_uptake_shared_cap 3 (CK) that is a bounded debit of labile/structural N with the unpaid rest booked as NSTARVE N debt, carried in the existing restart sidecar.
  - Selected as `n_sink_budget 2`; mode 1 unchanged.
  - **Cost:**
    - compile 4 objects + test about 25 s;
    - unit about 1 s;
    - bit-identity mode 1 vs binR94, 75 yr: 16 s;
    - mode-2 75-yr confirm with N closure: 16 s;
    - one 300-yr §8 arm: 70 s.
    - Total about 130 s = **about 0.036 core-h**.
  - **Expected effect:** an uptake cut of about 4 mg N m-2 yr-1 (0.12 % of uptake), so NPP should change by < 0.2 %. Low priority.

### Item 3 — candidates carried forward (used 0.0007 core-h)
- Recorded in PREREG §10: **T1 r=0.3 (no budget)**, the simpler default [CE], and **T1 r=0.3 + T2 + budget**.
- **G4 for plain T1 r=0.3 (§91 R03) checked:** vegetation first changes on day 151, physics on day 181: **pass**. The full re-score is unchanged (carried, 0 events). Booked 2.40 s.
- Rescoring both on the gate-on control is not approved; it is a decision below.

### Item 4 — tau sensitivity, T1 r=0.3 + T2 + budget, 300 yr, vs P0 (cap 0.04; used 0.0392 core-h)
| tau | events | (a) dU/U | (b) CN_org ratio | (c) org µg/g ratio | gates | carried | NPP |
|---|---|---|---|---|---|---|---|
| 0.1 (N2_T_R96_U_T01) | 0 | -0.7 % neutral | 0.925 improved | 1.94 improved | pass (G4 151/181) | yes | 118.2 |
| 0.2 (§95 TTB) | 0 | -1.4 % neutral | 0.923 improved | 1.98 improved | pass | yes | 118.1 |
| 0.5 (N2_T_R96_U_T05) | 0 | **-7.8 % worse** | 0.931 improved | 1.92 improved | pass (G4 151/181) | **no** | 118.4 |

- Metric (a) moves by 7 points across tau, which is more than the ±5 % threshold. **[CE]: the budget form needs a physical basis before adoption.**
- **Confound:** `n_extract_tau` also sets the G1 limiter of n_rescale_mode 1 (CK config: own-AVLN immobilisation limit, winter frozen-part immobilisation, T2 pool shortfall), so this is not a budget-only tau test. A separate `sink_budget_tau` key would isolate it (code; not approved).
- Booked: runs 68.88 s + 67.73 s, scoring 4.34 s, prep about 0.07 s.

### Core-h
| item | used | cap |
|---|---|---|
| 1 | 0.0399 | 0.04 |
| 2 | 0.0097 | 0.01 |
| 3 | 0.0007 | spare |
| 4 | 0.0392 | 0.04 |
| **total** | **0.0894** | **0.09** |

About 0.3 s of code greps went unbooked (trivial).

### Slips
- The first prep chain stopped at G1R ("source already has rh_frozen_mode"), but the queue was already started, so G1R aborted after 0.19 s and the T01/T05 entries ran in nonexistent dirs (0.02 s each). Clean-up, all with mv: the failed site went to `sites2/_aside/N2_T_R96_G_G1R_failedprep`, the three bogus time files to `out/_aside/*.bogus`, and the queue log to `out/_aside/`. I then reran with prep96b.py, which allows the rh_frozen_mode override and records it. The CPU is counted.
- A first g96.py analysis failed on a print format (0.61 s, counted); g96b.py is the fixed copy.
- §95's fallback-scale estimate (≥ 0.06 g N m-2 yr-1) was wrong by 10-20x; corrected above.
- The G1R per-layer index comparison in the VM log is wrong because G1R has 2 more organic layers. The table above uses mineral layers matched by order (box-side) and is correct.

### Decisions for Elchin
1. **Deep frozen RH:** rh_frozen_mode 1 does not stop it. Approve a design (code) for a default-off switch that stops RH below the permafrost table, or releases N with frozen RH?
2. **Gate 1 side effects** (organic build-up, ALD -8 %, NPP +11 %): accept gate 1 as the control despite failing G3/(6) against P0, or test a gate variant that spreads the blocked part over thawed receivers instead of keeping it in the donor (code)?
3. The 2x2 completion arm (CK + rh_frozen_mode 1 alone, 300 yr): about 0.02 core-h. Not approved.
4. Rescoring both candidates (T1 r=0.3; T1 r=0.3 + T2 + budget) on the gate-on control: about 0.04 core-h (2 x 300 yr). Not approved.
5. Option (a) (n_sink_budget 2): about 0.036 core-h. Low priority, since the fallback is 5.5 mg N m-2 yr-1.
6. tau: add a separate `sink_budget_tau` (code + 2 x 300 yr, about 0.05) to remove the rescale-limiter confound?
7. Deep C:N profile criteria ([CE] list): set or amend them.
