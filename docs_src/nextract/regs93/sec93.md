## Section 93: PREREG §8 (A and B retired, three metrics), fnloss dropped, plan for the AVLN coupling fix, plan for B2 N-follows-C (documents only; nothing run, nothing built, nothing adopted)

Approved by Elchin (widget t315s2633, Dec 1 2026, 6:41 PM ET). Calibration-expert design input (6:43 PM ET) is included and marked PROVISIONAL. **0 core-h of model runs**; trivial read CPU on calib-elchin: about 0.004 core-h, of which one `an92.py` read of the CK 100-yr windows booked at 6.07 s (0.0017; `out/N2_T_R92_S93_ckwin.time`, named R92 by the booking script) and about a dozen sub-2-s reads of existing CSV/NetCDF output (not booked individually). No code, parameter or run was changed.

### Item 1: PREREG §8 (file `regs88/PREREG_stageB_s88.md`, new section 8; the same text is `regs93/prereg_s8.md`)
- **A and B RETIRED.** Replaced by (a) plant N uptake vs CK, (b) organic-layer C:N, (c) the organic AVLN band 2-24 µg/g (no worse than CK), all approved. **All thresholds are PROVISIONAL.**
- **Formulas (exact) and what counts as improvement:**
  - (a) U = mean[NINPUT + Σ net_post − DIN − ΔAVLN_col], higher is better. The CK has no NUPTAKE output, so U is the implied budget. The NUPTAKE output sums are 15× larger and are not the same quantity.
  - (b) CN_org = mean[(SHLWC+DEEPC)/ΣORGN(layer types 0–2)], lower is better. Measured: 36 and 75–79 (Kielland 1990 O2 horizon), 48.5 and 52.1 (Koyama et al. 2014, doi:10.3389/fmicb.2014.00516).
  - (c) org_ugg = ΣAVLN(types 1–2) / Σ(dz × bulk density) × 1e6, excluding moss, higher while below 2. Source: Wallenstein, McMahon & Schimel 2007, doi:10.1111/j.1574-6941.2006.00260.x (DOI verified).
- **Window:** the last 100 yr of the stage, against the same-stage reference of the same years.
- **Noise (from the CK windows 1801–1900 vs 1901–2000, new):**
  - CN_org 98.7 → 99.8 (1.1 %).
  - org_ugg 0.745 → 0.735 (1.4 %).
  - NPP 115.1 → 112.2 (−2.5 %).
  - U cannot be checked (`bageq_layer.csv` covers only the last window).
- **PROVISIONAL thresholds:** (a) ±5 %, (b) ±5 %, (c) improvement ≥ +10 %, worse = band distance above CK's. Carry an arm if at least two metrics improve and none is worse.
- **On the §92 numbers:**

  | Arm | (a) | (b) | (c) | Carried? |
  |---|---|---|---|---|
  | T1 r=0.1 | −5.1 % worse | +6.4 % worse | +1 % neutral | no |
  | T1 r=0.3 | −2 % neutral | −1.6 % neutral | +25 % improved | no |
  | T2 | +8 % improved | −2.8 % neutral | fails the band gate | no |

  No arm is carried.
- **Caveat on (a):** the CK has no NUPTAKE output, so an output-based ratio vs CK needs one CK rerun (0.125 core-h, a decision).

### Item 2: fnloss_over_factor DROPPED
Recorded in §8.3: a 100× cut lowers DIN by only 9–13 % because L0 AVLN accumulates, and all arms fail the above-PT gate. The switch stays in the code, default 1.0. No further fnloss arm is proposed.

### Item 3: `regs93/PLAN_coupling_fix_s93.md`
- **Mechanism (code reading plus the existing D1 event rows):**
  - Extraction is a constant monthly sink equal to 0.95 × month-start AVLN (`rtnextract`, ratio 0.95 at all 114 events).
  - T2 moves the pool's net change by AVLN weight (`N·w_i`, `AvlnPool.h share`), so a pooled layer's own mineralisation no longer replenishes it. The layer's own net min is positive at every event.
  - At A→0 the extraction still drains, so AVLN crosses zero before month end and RKF45 gives up.
  - The limiter bageq is not the trigger: only 38 of 114 events have any forgiveness.
- **Why T2 drives the L6 mineral events (supported, not proven):**
  - L6 is the thaw-front layer: no mineralisation, constant extraction, t0 = 0.995.
  - All 33 L6 events are in years with `ts>0` in L7. T1 counts the thaw-front interface as unfrozen (`ts>0` although the thaw share is ~1e-12).
  - With T2 on, yearly AVLN in L4 is 12× lower (0.023 vs 0.27 mg N/m², T1 alone) and L5 2.4× lower (0.054 vs 0.127), so L6 loses its T1 inflow.
- **Open:** why T1+T2 and not either alone. A zero-code 75-yr diagnostic of T1-only and T2-only, 0.010 core-h, would settle it.
- **Existing limiter:** `n_extract_limiter` (G1) is the only first-order guard. It is OFF in the CK config, and `n_org_uptake 1` + limiter is a FATAL in `ModelData.cpp` 413. It cannot simply be turned on for the CK config.
- **Consequence for earlier results:** the safety net delivered 0.067 g N/m²/yr in the T1+T2 arm, about 11 % of NINPUT and ⅔ of the CK retained gain, so the T1+T2 arm's NPP (+7 %) is contaminated. T1-only and T2-only arms are clean.
- **Options (all behind one `n_sink_budget` switch, which requires T1 or T2 on, so CK stays bit-identical):**
  1. Existing limiter behind the switch, with the FATAL relaxed for this mode.
  2. A shared per-layer sink budget (the expert's lead option): cap root extraction + T1 out + T2 draw at A/τ, scale the sinks proportionally, and draw the extraction shortfall from ORGN.
  3. Reserve-first ordering: cap T1/T2 at A − rt·(1−t).
- **Tests:** unit tests (parse, φ, conservation, mode-0 identity); 75-yr bit-identity of the CK config and of the T1 path vs binR91 (0.020 core-h); a confirming 75-yr diagnostic per option, with zero negative-AVLN events required before any T1/T2 result is trusted (0.015).
- **Core-h:**

  | Step | Core-h |
  |---|---|
  | Diagnostics, build, identity and confirm (steps 0–3) | ≈ 0.055 |
  | 300-yr re-pre-screen with the chosen option | 0.078 |
  | 2000-yr re-judge of T1/T2 | 0.50–0.63 |

### Item 4: `regs93/PLAN_B2_NfollowsC_s93.md`
- **Where N is set:** `Soil_Bgc::initializeState`, called for pr only (`Cohort.cpp` 533–550). ORGN is `initsoln × C_il/ΣC`, so every layer starts at C:N 84.2 (CMT31 56). The restart carries ORGN per layer, so nothing is re-initialised after pr.
- **Findings reused, not redone:** the TDDD-28 check at WORK_NOTES lines 5926–5950. `initminec` was raised to 175000 with `initsoln` untouched, which looks unintended. The INITA precedent (uniform 24.3 start) put net min in its band but left a stranded unrooted AVLN pool of 3.5 g N/m².
- **v1 design [CE-PROVISIONAL]:**
  - Switch `init_nmin_mode` 0/1 + `cn_min_init`, default off.
  - Mineral ORGN = C_layer/cn, organic and moss layers and AVLN unchanged.
  - The extra mineral N is booked once in the run record (init mode, cn_min_init, initial N by horizon).
  - A restart init-mode mismatch warning follows the BnfRestartWarn pattern.
  - A fresh pr+eq cold start is required, with no N injection into existing restarts.
- **Extra N:** +3755 / +5036 / +6672 g N/m² at C:N 30 / 24.6 / 20 (about 6,300–11,100 yr of NINPUT).
- **Target C:N, verified:**
  - Mineral soil at Toolik tussock controls, C:N 22.5 ± 1.3 and 18.9 ± 0.6 (Koyama et al. 2014, doi:10.3389/fmicb.2014.00516; Table 1 read on the PMC copy).
  - Whole soil 24.5 (Shaver et al. chapter).
  - Mack et al. 2004 (doi:10.1038/nature02887) has the layer table, but it was not readable.
  - 24.6 is above both measured mineral values.
  - No C:N of deep frozen mineral soil was found.
- **Pre-registered tests:** soil N drift and retained gain toward 0, N convergence, plant N uptake vs CK, soil C/MINEC drift. Net min is report-only, and B2 is not expected to close 0.42.
- **Cost:** 3 arms pr100+eq2000 ≈ 0.37 core-h, total ≈ 0.40 with the build and smoke runs.
- **Risk:** stranded AVLN (INITA), so the transport fix should come first. The start N is about 8,400 yr of input, so a 2000-yr eq will not converge it.

### Recommended order
1. **Step 0:** two zero-code 75-yr diagnostics (T1-only, T2-only), 0.010 core-h, to settle why the combination triggers events.
2. **Coupling fix:** build (modes 1–3), identity tests, 75-yr confirm that gives zero events, ≈ 0.055 core-h in total.
3. **B2 v1 build and unit tests in parallel** (code only, ≈ 0.01), because it is independent of the fix.
4. **300-yr re-pre-screen of T1/T2 with the fixed binary** (0.078), then the 2000-yr re-judge under §8 (0.50–0.63).
5. **B2 three-arm cold start (0.37)** on the transport setting that survives step 4.
6. **B3 (micbnup/kn2) only after that**, since T1 r=0.3's net-min drop points there.

### Decisions for Elchin
- **Coupling plan:** build now or hold? Keep "new switch only with T1/T2 on"? Relax the `n_org_uptake` + limiter FATAL under the new modes? Fix the T1 unfrozen test (`ts>0` at the thaw front) here or leave it?
- **B2 plan:** approve v1 and its scope? Headline C:N (24.6 vs a mineral-specific 20.7–22.5)? Order (after the transport fix, recommended)? Run length (eq2000 will not converge the N)?
- **NUPTAKE rows:** one CK rerun (0.125 core-h) so that (a) can also be computed from outputs vs CK?
- **§8 thresholds:** approve, change or withdraw the PROVISIONAL ones (±5 %, ±5 %, +10 %, carry rule).
- **Still open from §92:** the fifth arm (fnloss 0.01 + BNF 0.15) is moot, since fnloss is dropped; the repo-wide initsoln flag (CMT31 bogs) remains a separate decision, not worked.

### Slips
- None in the rules (no run, no code, no parameter edit, no rm, nothing pushed).
- The `an92.py` read of the CK windows was booked by `cpu92.sh` under the name N2_T_R92_S93_ckwin (the script hardcodes R92): a naming slip only.
- The 1801–1900 CK window has no `bageq_layer.csv` rows, so its implied uptake value (0.135) is invalid and was not used.
- The Mack et al. 2004 layer table and the Giblin et al. 1991 tables were not readable, so no value is taken from them.

Figure: docs_src/figures_hg_t2/hg_t2_fig186_s93_plans_schematic.png (schematic: toy AVLN budget with ILLUSTRATIVE coefficients, and the B2 start-N arithmetic).
