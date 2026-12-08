# PLAN_B2a_staged_s103: B2a nitrogen added in stages (§103 item 3, PLAN ONLY; 0 core-h for planning)

**Why stage.** Single-shot B2a arms overshoot: GPP (+10.2 to +10.4 %) and DIN (+5.2 to +5.5 %) fail, and the 10-yr NPP pulse peaks at about 1.25 around yr 259 (A246, A246L46). Spreading the same N over time should lower the peak uptake response.

## 1. Increment (already computed; nothing new invented)
- Use the **A246L46 vector**: C:N 24.6 on L4–L6 from the G3T end state, dN = 217.40 / 181.21 / 133.90 g N m-2 (total 532.51). Source: b2_warm_record.json of N2_T_R103_V_A246L46 (identical to the L4–L6 entries of §102 A246).
- The vector is **frozen** at stage 0 and stored in the record. Later stages add fixed fractions of it and do **not** recompute dN from the state at that time (recomputing would give a new increment).
- Alternative: the full A246 vector (L4–L8, 655.25), if Elchin prefers. Item 2 shows L7–L8 only adds stranding.

## 2. Stage schedule
- **Default S3-100:** 3 equal stages of dN/3 at years 0, 50 and 100. Everything is added by yr 100, so the 201–300 score window sees the full dose after more than 100 yr.
- **Alternatives:**
  - S3-50: years 0, 25, 50.
  - S5-100: 5 stages of dN/5 at years 0, 25, 50, 75, 100.
- The schedule is fixed in config before the run (`b2_stages`, `b2_stage_interval_yr`).

## 3. How each stage starts
- **Restart chain: excluded.**
  - Item 1 shows the restart hand-over is not yet bitwise. With F3 the thermal/snow hand-over is exact, but the soil-BGC litterfall C:N queue is not.
  - A chain would also need `b2_allow_reapply` and would recompute dN at each stage, which violates §1.
  - It is also not "continuous from a copy of the gate-3 end state".
- **Continuous, in-process (the only way to meet the brief's three conditions):** new default-off keys `b2_stages` K ≥ 1 and `b2_stage_interval_yr` Δ, with K = 1 being exactly today's B2a.
  - Stage 0: at restart load, through the existing B2a path, with dN scaled by 1/K.
  - Stages k = 1..K-1: at the start of month 0 of year kΔ, inside Cohort::updateMonthly before updateMonthly_Bgc. Add dN_i/K to bdall->m_sois.orgn of the soil layer containing the stage-0 mid-depth of layer i (matching by depth, because layer indices shift). Then sync the Layer copies with assignNitrogenBd2LayerMonthly.
  - Each stage is written to output/b2_stage_record.json (year, layer, depth, dN).
  - **Closure:** the addition is not NINPUT. It enters the model's own N-budget diagnostics as a separate "B2 stage" term, and an103/G1 subtract it in stage years. Otherwise G1 would show a jump.
  - **Tests (unit):** K = 1 is identical to n_b2_warm 1; the sum of stages equals the vector; depth matching under a layer shift; record/guard; FATAL on bad keys.
  - **Identity:** switch off, 10 yr against the §101 REF head.

## 4. Cost (core-h)
| step | estimate |
|---|---|
| build (Cohort + ModelData + test compile, links, full unit suite) | 0.006 |
| identity 10 yr + compare | 0.001 |
| staged arm 300 yr (1 core) | 0.023 |
| scoring (an103, a101w + stage-year closure check) | 0.002 |
| **total** | **≈ 0.032** |
This fits the remaining item-3 cap (0.055 − 0.00001).

## 5. Scoring
- §8 against the §101 continuous REF over yrs 201–300 with the PREREG §14 G2 tolerance (2 %); G1 closure with the stage term removed.
- Also report:
  - the NPP pulse after each stage (10-yr running-mean ratio, maximum, years outside ±10 %, settle year);
  - stranding (active-mineral and organic AVLN, 2× limit);
  - C:N drift in L4–L6;
  - retained N relative to the total added;
  - safety-net and give-up events.
- Compare against the single-shot A246L46 (same total, same layers). The staged arm counts as better only if it passes the gates that A246L46 fails (G2, G3 GPP).

## 6. Run decision (§103)
- Condition 1 (the cost fits the cap) and condition 2 (an already-computed increment) hold.
- Condition 3 (continuous from a copy of the gate-3 end state) is only possible with the new in-process stage injection in §3. That is new model mechanics (N added mid-run, a closure term in the model N budget, the layer-matching rule) beyond the plan-first approval.
- **Not run.** Listed as a decision: approve the §3 mechanism, the schedule (S3-100 default) and the closure handling. The cost would be ≈ 0.032.
