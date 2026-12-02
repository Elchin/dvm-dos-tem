# PLAN: v2 hold-until-thaw: carry unmet frozen immobilisation + per-step limiter (section 101 item 3) — plan only, 0 core-h

**Status.** Plan text; nothing built or run. [CE] = Calibration-expert, PROVISIONAL. Base: binR100 `rh_frozen_nrelease 2` (include/FrozenRel100.h, Soil_Bgc::afterIntegration monthly block).

## 1. Why
In §100 V2C (100 yr, gate 3), the frozen-part net N was mostly immobilisation demand: from the held pool 0.026, from AVLN 0.028, and **unmet 0.275 g N m-2 yr-1, dropped** by the monthly availability cap. Dropping is a silent change in what the formulation means (demand that disappears), and the monthly cap differs from the PLAN_frz_nrelease_v2_s99 criterion (per-step G1 limiter).

## 2. Design (new value; 2 stays as built, bit-identical)
- `rh_frozen_nrelease 3` = v2 + carried demand + per-step limiter. Default-off; values 0/1/2 unchanged. FATAL with winter_nmin ≠ 0 or thawfrac_decomp ≠ 1 (as 2).
- **Carried demand D_i (g N m-2, per layer, ≥ 0):** a second per-layer pool `debt[NL]` next to `hold[NL]`.
  - Each month, frozen part above the table: net = getNetmin(...) as in v2.
  - net > 0 (release): first repays D_i (ORGN → stays ORGN: repayment means the released N is re-immobilised in place, so ORGN is unchanged and D_i drops by min(net, D_i)); any remainder ORGN → hold.
  - net < 0 (demand d = -net): supplied from hold, then from AVLN under the limiter (below); the unmet part is **added to D_i** instead of dropped.
  - At thaw (ts > 0 in the month): hold → AVLN as now; D_i is handed to the thawed-layer N step as an extra immobilisation demand, taken from AVLN under the same limiter; the unmet rest stays in D_i (carried to the next month).
  - Removed layers: D of the removed layers is added to the deepest layer's D (demand, not mass: no N moves).
  - D is a demand ledger, **not an N pool**: it holds no N and is outside the N budget. A cap `frz_debt_max` (default 1.0 g N m-2 per layer; FATAL ≤ 0) stops runaway; the excess is dropped and counted (`debt_dropped`).
- **Per-step limiter (G1 criterion of the s99 plan):** the AVLN draw is done inside the integrator step (not at month end):
  - in Soil_Bgc's derivative for each frozen layer above the table: immobilisation rate r_imm = min(demand rate, tau · AVLN_i / dt), with the same `limitedExtraction(r, A, tau)` form (cap = tau·r) used for the other sinks; tau from `sink_budget_tau` if set, else 1.
  - The month-end block then books only the hold transfers and the D update; the AVLN draw is the integrated flux.
  - This needs a derivative term (Soil_Bgc::deltan / the integrator's ORGN/AVLN pools) → **touches Integrator-facing code**; the default path must stay bit-identical (term multiplied by a flag that is 0 unless value 3).
- Restart: the sidecar becomes `FRZHOLD3 n` + n hold values + n debt values (reader accepts FRZHOLD2 → debt 0). Missing → 0 + warning, as now.
- Diagnostics: FRZI line gains `debt_total debt_dropped imm_limited`.

## 3. Conservation checks
1. N closure with the hold: dS − (NINPUT − NLOST) + ΔH = 0 (|mean| ≤ 1e-4, max ≤ 1e-3; gate85) — D must not enter (it is not mass).
2. Per-month identity: ORGN + AVLN + hold changes from the frozen block sum to 0 in every layer (debug assert behind a test flag).
3. Limiter: AVLN ≥ 0 at every integrator step (no negative-AVLN events); the per-step draw ≤ tau · AVLN.
4. Demand ledger: D_end = D_start + unmet − repaid − supplied_at_thaw − dropped (yearly, |res| ≤ 1e-9).
5. Value 2 / off paths: bit-identical to binR100 (10-yr runs: gate 0 vs P0, gate 3 vs G3T, v2 vs V2C head).

## 4. Tests (unit)
- parse: 3 accepted only with thawfrac_decomp 1 and winter_nmin 0; frz_debt_max > 0; 4 FATAL; 2 unchanged.
- applyNet3: release repays D first; demand from hold, then AVLN (limited), rest → D; conservation of ORGN + hold + AVLN to 1e-14; D ≥ 0; cap/drop accounting.
- limiter: limitedExtraction cases at AVLN 0, small, large; integrator step with the term on/off (off = identical arrays).
- sidecar FRZHOLD3 round trip (bitwise), FRZHOLD2 read (debt 0), missing, layer mismatch.
- thaw hand-over: D handed to the thawed-layer demand, unmet rest kept.

## 5. Runs and cost (estimates)
- Build: Soil_Bgc, ModelData, Cohort (+ Integrator only if the derivative hook needs it) + tests: ~0.008-0.010 (25-35 s).
- Identity (3 × 10 yr): ~0.002.
- V3C: gate 3 + value 3, 100 yr (closure, D ledger, limiter events) vs V2C and G3T: ~0.007; then 300 yr scored under §8 vs G3T: ~0.02.
- Analysis/figure: ~0.001.
- **Total ~0.04** (0.02 without the 300-yr scored run). The 50+50 chain check stays blocked until item 2's hand-over fix (otherwise it fails in the baseline too).

## 6. Decisions needed
1. D as a demand ledger (not mass) with a cap, or drop the carry and keep only the limiter?
2. Repayment rule: release repays D first (proposed) vs release always to hold.
3. tau for the limiter: sink_budget_tau or 1.
