
## Section 97 (Elchin, widget t319s2678, approved Dec 1 2026): gate variant plan, frozen-RH plan, sink_budget_tau, n_sink_budget 2, T1 rescored on gate 1

Standing rules applied:
- vm.sh only; n ≤ 75; ≤ 4 runs at once, 1 core each; -j1.
- Nothing removed (mv to _aside/ only); no pushes; no in-place parameters/ edits.
- New output dirs only; copies of the CK restart; nothing adopted.
- New switches are default-off, bit-identical, and have tests.

All times are ET (UTC-5). Calibration-expert steering (7:46 PM, PROVISIONAL) is marked [CE]. Total used: **0.0888 of 0.126 core-h**.

### Item 1: gate variant plan (0 core-h): `PLAN_gate_variant_s97.md`
- **Design:** d2m_transfer_gate 3. The donor loses the full gate-0 amount, but only when a receiver is thawed. Receivers get the gate-1 thawed-thickness weights, so frozen layers get nothing.
- **Expected:** organic build-up and the ALD drop of gate 1 go away. The transfer is concentrated about 10x in the active mineral layers, so NPP may rise; the size is unknown. Active mineral C:N is a watch item (gate 1: 280/278/144 vs Koyama 18.9-22.5 [CE]).
- **First check [CE]:** ΔALD and ΔT5 within the §79 REVIEW band vs CK, and no organic thickening. About 0.026 core-h.
- **If it passes [CE]:** CK, T1 r=0.3 and T1+T2+budget on gate 3 as the new reference, about 0.058 core-h. Then B2a returns (warm start); B2b stays for projections.

### Item 2: frozen-respiration plan (0 core-h): `PLAN_frozen_rh_s97.md`
- **Code read result (replaces the §96 [U]):** under rh_frozen_mode 1, w_al = 0 below the permafrost table. thawfracModifier then keeps the legacy rhmoistfrozen × Q10^(ts/10) rate, so mode 1 only changes the seasonally frozen part above the table.
- **Options [CE]:**
  - (i) `rh_deep_frozen_mode`: 1 = stop respiration below the table, 2 = steeper sub-zero dependence (k to be sourced);
  - (ii) `rh_frozen_nrelease`: N released with C at the pool N:C into a held pool, moved to AVLN at thaw (winter_nmin mode-2 design).
- **Pre-registered check:** gate + (i) gives ΔC = ΔN ≈ 0 in never-thawed layers. Cost about 0.048 core-h.

### Items 3 + 4: code (one tree b97, binR97 md5 28ecaad6…, build -j1 20.8 core-s, shared)
- **Header:** `SinkBudget2.h`. `SinkBudget.h` is unchanged, so the §94 test still holds: sinkbud::parse still rejects 2, and ModelData routes the value 2 to `sinkbud2::parseMode`.
- **`sink_budget_tau`:**
  - in (0, 1], requires n_sink_budget ≥ 1, FATAL otherwise;
  - replaces τ only in the `sinkbud::budget(...)` call; n_extract_tau keeps its other uses (rescale limiter, winter immobilisation, pool shortfall);
  - absent = −1, which uses n_extract_tau.
- **`n_sink_budget 2`** (same budget and phi as mode 1):
  - Unpaid root extraction (1−phi)·rx stays in AVLN with no ORGN debit. Its RKF45 month integral (the SBDIAG accumulator; mode 2 sets sbdiag::on = 2 internally, accumulating without a CSV) is cut from the vegetation after `updateMonthlySbgc`/`afterIntegration` through the existing `Vegetation_Bgc::applyUptakeCut` (NSTARVE bounded debit + debt). It is shared among PFTs by their nextract in that layer.
  - Unpaid T2 draw: back = min((1−phi)·d2, max(0, −netnmin)) moves ORGN → AVLN. The part above the layer's immobilisation is not refunded.
  - No cut in a month with an integrator fallback (counter).
  - Requires n_uptake_shared_cap ≥ 2.
  - Caveat: the cut comes after veg_endOfMonth, so the monthly/yearly NUPTAKE outputs do not show it (overstated by about 3.6 mg N/m²/yr). The state (VEGNTOT) and the closure include it.
- **Tests:** `test_sinkbud2_s97.cpp`, 3 cases (parse mode, parse tau, refunds). All suites: 94 cases, 167184 assertions, 0 failed.
- **Bit-identity, all binR97, 10 yr:**

| run | compared with | result |
|---|---|---|
| mode 0 (P0 config) | P0 prefix | all shared non-restart files identical |
| mode 1, tau unset | N2_T_R96_C_OFF | 117 compared, 0 different, restart included |
| mode 1, tau unset and sink_budget_tau 0.2 | B_ON prefix | identical except restart (different year) |

### Item 3: split-τ rerun, T1 r=0.3+T2+budget, 300 yr vs P0, years 201-300, §8 (cap 0.05; used 0.0425)

| τ | (a) dU | (b) CN_org | (c) org_ugg | carried | events | NPP |
|---|---|---|---|---|---|---|
| 0.1 (N2_T_R97_U_T01) | +0.5 % | 0.921 | 1.98 | yes | 0 | 117.3 |
| 0.2 (= TTB, §95) | −1.4 % | 0.923 | 1.98 | yes | 0 | 118.1 |
| 0.5 (N2_T_R97_U_T05) | **−14.6 % worse** | 0.932 | 1.93 | **no** | 0 | 117.1 |

- **The budget form moves more with sink_budget_tau alone than it did with τ changed globally** (§96: −0.7 / −1.4 / −7.8 %). At τ = 0.5, net mineralisation in L1-L5 turns negative (−0.008 g N/m²/yr).
- **Verdict:** (a) moves by 15 points across τ, far more than the ±5 % §8 threshold. Per [CE], **plain T1 r=0.3 is preferred**; the budget form stays a carried, not leading, candidate.

### Item 4: n_sink_budget 2, short run (cap 0.036; used 0.0065)
25 yr, T1 r=0.3+T2 + n_sink_budget 2 + sink_budget_diag 1 (N2_T_R97_C_M2), compared with mode 1 (B_ON, same years):

| | mode 2 | mode 1 |
|---|---|---|
| closure | closed | closed |
| residual mean | −1.8e-5 g N/m²/yr | −3.1e-5 |
| residual max | 1.9e-4 | 2.1e-4 |
| gain (g N/m²/yr) | 0.158 | 0.162 |
| safety-net / give-up events | 0 / 0 | |
| fallback months | 0 | |

- **Cut to vegetation:** 3.65 mg N/m²/yr (peak 8.1 mg in one month). T2 refund: 0.54 mg N/m²/yr. Compare the mode-1 ORGN fallback of 5.47 (§96).
- **Change in results:** mean VEGNTOT −0.039 g N/m² and NPP 110.8 vs 111.9 (−1.0 %) over 25 years. This is a small change, not none ([CE] expected none). A 300-yr score would be needed to say whether it moves §8; not run.

### Item 5: T1 candidates rescored on gate 1 (cap 0.04; used 0.0398)
- **Runs:** 300 yr, binR94, CK + d2m_transfer_gate 1, rh_frozen_mode 0:
  - N2_T_R97_V_R03G: plain T1 r=0.3;
  - N2_T_R97_V_TTBG: T1+T2+budget.
- **Scoring:** `an97.py` (an96 with the G4 reference = REF), years 201-300.
- **Paired sensitivity (T1-on-gate1 minus the gate-1 control G1), clearly labelled:**

| arm | (a) dU | (b) | (c) | carried | gates failed | events | ΔNPP vs G1 |
|---|---|---|---|---|---|---|---|
| T1 r=0.3 on gate 1 | +2.5 % | 0.933 | 1.27 | no | G2 DON drop > 10 % | 0 | +2.2 |
| T1+T2+budget on gate 1 | **−6.9 % worse** | 0.916 | 2.13 | no | none | 0 | +2.8 |
| gate-1 control G1 vs P0 | +10.4 % | 0.898 | 1.30 | no | G2 DIN, **G3 NPP** | 0 | +12.5 vs P0 |

- **Gate 1 itself fails the checks vs P0:** NPP +11 % (G3); ALD 0.638 vs 0.693 m (§96).
- **Restated gate-0 scores (vs P0, the [CE]-preferred carry reference):**
  - plain T1 r=0.3: (a) +3.3 %, (b) 0.948, (c) 1.32, carried, G4 pass;
  - T1+T2+budget (TTB): (a) −1.4 %, (b) 0.923, (c) 1.98, carried.
- **The carry decision is unchanged.** The reference choice (gate 0 vs gate 1, or gate 3 if item 1 passes) is a decision for Elchin.

### Slips
1. **Item-5 scorer JSON not written:** the regs97/data directory did not exist yet. The scores and gates above are taken from the scorer's printed output. Re-scoring would have exceeded the item-5 cap, so G4 detail and per-arm ALD/CN detail are not available for item 5.
2. **First queue of the item-3/4 runs used a relative binary path:** exit 127 in 0.02 s, no output written. Time files were moved to out/_aside/*.exit127.bogus and run.log to run.log.exit127, then rerun (0.1 core-s, counted).
3. **gate85 JSON** failed on the same missing directory; rerun after mkdir (counted).
4. **A small fill-value read for item-5 NPP:** ALD read wrongly (multi-cell flattening), so not used; NPP deltas are valid because the fill sum is constant.

### Decisions for Elchin
1. **Reference:** keep gate 0 (P0/CK) as the carry reference [CE], move to gate 1, or wait for gate 3 (item 1 first check, about 0.026 core-h)?
2. **Approve the gate-3 first check** (≈ 0.03) and, if it passes, the 3-run reference rerun (≈ 0.065)?
3. **Approve the frozen-RH options (i) + (ii)** build and runs (≈ 0.05)?
4. **Budget form:** drop T1+T2+budget to "carried, not leading" and make plain T1 r=0.3 the leading candidate [CE]?
5. **n_sink_budget 2:** keep as an option (it removes the ORGN fallback, closed, −1 % NPP over 25 yr), or score it at 300 yr (≈ 0.02)?

Figures:
- fig193 `hg_t2_fig193_s97_gate1_paired.png` (item 5);
- fig194 `hg_t2_fig194_s97_tau_split_mode2.png` (items 3-4).
