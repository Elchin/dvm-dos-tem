## Section 95 (Elchin, widget t317s2658, approved Dec 1 2026) — deep frozen ORGN source, sink-budget fallback review, 300-yr scoring arms, B2 warm-start plan

Standing rules applied:
- vm.sh only; n <= 75; 2 runs at once, 1 core each.
- Nothing removed (mv to _aside/ only); no pushes; no in-place parameters/ edits.
- New output dirs only (sites2/N2_T_R95_S_*); restarts never overwritten (copies of the CK restart).
- No code changed; nothing adopted.

All times are ET (UTC-5). Calibration-expert steering (7:23 PM, PROVISIONAL) is marked [CE].

### Item 1 — what adds ORGN to the deep frozen mineral layers (code read + existing output; 0.0004 core-h read CPU)
**Found: the deep-C humic -> mineral SOM transfer (deep_carbon 1) is not gated on thaw. It puts C and N into the whole 5.2 m mineral column by thickness share.** This was [CE] hypothesis (2). It is also a thickness-weighted share-out loop, so it fits (1) as well.
- **Code** (`src/Soil_Bgc.cpp`, `Soil_Bgc::deepCarbonTransfer`):
  - Step 2: the humic-layer donor fraction `deepc_d2mf = {0.5, 1, 1, 1}` of each positive pool increment leaves the humic layers. N leaves at the donor's C:N (`dn = layc/totsomc * orgn`, n_som_move_fix 1).
  - Step 4, mineral receivers (`else if (type == 3 && d2m_on && d2m_transfer_gate == 0)`):
    `dcaddfrac = min(dz, mlleft) / mtot` and `del_orgn[il] += dcaddfrac * d2m_orgn`.
    Here `xtopmlthick = deepc_xtopmlthick = 5.2 m` (`include/Soil_Bgc.h:181`) covers the whole mineral column (0.25-5.45 m), and there is no ts or ALD test.
  - Default `d2m_transfer_gate 0`; CK sets deep_carbon 1 and does not set the gate.
- **Per-layer N budget, frozen layers** (75-yr CK-config run with T1+T2, budget off, `diag_layer_nstate`, N2_T_R94_B_OFFT; the grid is fixed for L4-L18, so the layer index is a fixed depth):
  - `dORGN_i = ltrfln_i - netnmin_i + del_orgn_i - rtnextract_org_i - don_i`.
  - L9-L18 had 0 of 900 months thawed: netnmin = 0, nimmob = 0, froot = 0 (no root litter), extraction = 0, and DON = 0 below the drain depth. **So dORGN = del_orgn (deep-C transfer) only.**
  - Observed: **+0.02750 g N per m of layer per yr in every frozen layer** (L9-L18, identical to 4 digits). CK's last 1000 yr gave +0.0303.
- **The C budget closes too:**
  - Frozen layers lose C: dC = -0.41 to -0.61 g C m-1 yr-1.
  - Their frozen RH (rhmoistfrozen, from the diag rh_* sums) is 3.39-3.59.
  - Inferred C input = dC + RH = **2.98 g C m-1 yr-1**, arriving at C:N **107-108** (L9 108, L12 107, L17 108, L18 108). That equals the humic donor L3 C:N (106).
  - This confirms the transfer and excludes:
    - (3) remap / combine / split: the geometry does not change;
    - (4) N recomputed from C;
    - rescale and AVLN routes: netnmin and extraction are 0;
    - litter or root placement: froot is 0;
    - ninput: it goes to layer 0 only.
  - The yearly-totals reconciliation (the baseline `orgneven` block) is outside eq with baseline 0, and the eq->sp hand-over is not in an eq-only chain. Both are excluded by the closed budget.
- **Size of the transfer:**
  - Into the mineral column: 0.0275 x 5.2 m = **0.143 g N m-2 yr-1**, of which **0.127 into permafrost layers** (z > 0.85 m, 4.6 m) and 0.016 into the active mineral layers.
  - C moved: 15.5 g C m-2 yr-1.
  - CK's whole net N gain is 0.099 g N m-2 yr-1, so the transfer is **larger than the net gain**: organic layers lose N (-22 g per 1000 yr) while deep layers gain (+127 g per 1000 yr).
- **Second, linked inconsistency:**
  - Frozen layers respire C (about 3.5 g C m-1 yr-1, about 16 g C m-2 yr-1 over the permafrost layers) through rhmoistfrozen.
  - getNetmin is ts>0-gated, so no N is released.
  - Deep C:N therefore falls over time (L7-L17 at 38-41 against an input C:N of 107; bottom L18 at 9.1).
- **Proposed fix (default off, NOT implemented; the code already exists):** `d2m_transfer_gate 1`.
  - This is the v5q thaw gate already in `deepCarbonTransfer`: receivers only in the thawed thickness above max(ALD, previous-year ALD); donor removal scaled by the eligible fraction; C and N move together or not at all.
  - Refs in code: Koven et al. 2013, doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019, doi:10.1029/2018MS001583.
  - `d2m_transfer_gate 2` switches the transfer off completely.
  - For the frozen RH vs N mismatch, the candidate is the existing `rh_frozen_mode 1` (frozen-part rate only above the permafrost table; needs thawfrac_decomp 1, which CK has). Whether it removes RH in fully frozen deep layers is **[U]**: thawfracModifier was not read to the end.
  - The alternative is a new default-off switch that releases N with frozen RH (netnmin consistent with RH), as a proposal only.
- **Proposed runs (NOT approved, not run):**
  - CK + d2m_transfer_gate 1, 300 yr from a copy of the CK restart, binR94: about 0.02 core-h. This stops further deep gain but keeps the 2000-yr profile.
  - Optionally a + rh_frozen_mode 1 arm: about 0.02.
  - A clean profile needs a 2000-yr eq arm: about 0.13 core-h.
- **L4-L6 (C:N 139-350; [CE] "may be the same mechanism"): only partly.**
  - These layers are thawed and rooted.
  - The deep-C transfer brings C at C:N about 107, which would pull them toward 107, not above it.
  - Over 75 yr their ORGN is drawn by organic N uptake (n_org_uptake 1): 0.076 / 0.051 / 0.038 g N yr-1 in L4 / L5 / L6, which removes N without C. Net mineralisation there is about 0.
  - Root-litter N (ltrfln) is not in the diag, so the full L4 budget can't be closed from output **[U]**. Organic uptake plus high-C:N root litter is the leading candidate, not the deep-C transfer.

### Item 2 — n_sink_budget ORGN fallback review (0 core-h; read 0.0002 core-h)
- **How much ORGN the fallback took in the §94 confirmation run: not booked by any output.**
  - The payback `(1-phi)(rx+d2)` is applied inside every integrator derivative evaluation. It shows up in no NetCDF or CSV field (diag_layer_nstate holds pre-budget fluxes), so an exact amount needs a diagnostic accumulator: about 10 lines, default-off output; build plus a 75-yr rerun of about 0.01 core-h; **not approved**.
  - **Scale from existing data:** without the budget, the safety net delivered 0.067 g N m-2 yr-1 (5.01 g in 75 yr, §92 D1) and 0.064 (19.1 g in 300 yr, §91 R03T2; 132 events in yrs 201-300). The budget binds earlier (at AVLN/tau, not at 0), so the fallback is likely at least this order: about 0.06-0.1 g N m-2 yr-1, roughly 2-3 % of output plant N uptake (3.65) and 10-15 % of NINPUT. That is non-trivial.
  - Which sink it comes from is not separable from output either. Events were in L2 June (54 %) and L6 August (29 %) in §92 D1, so T2 draw (L2) and extraction plus T1 outflow (L6) both contribute.
- **What the current fallback means:**
  - rtnextract is fixed for the month and the vegetation receives it in full, so (b) makes the unpaid root extraction an **unbooked organic N uptake**: closure holds, but NUPTAKEST/LAB overstate inorganic uptake.
  - For the T2 part, `back` first cancels this step's immobilisation credit (ORGN gets immob - back). That is **equivalent to the [CE] alternative (microbial N limitation)** as long as back <= the layer's immobilisation. When the pool transfer xfer makes the draw larger than the immobilisation, it takes pre-existing ORGN.

| option | N conservation | NPP / uptake | bit-identity |
|---|---|---|---|
| (a) drop unpaid demand ([CE]: unpaid extraction stays unmet = plant N limitation; unpaid T2 draw reduces immobilisation, ORGN untouched) | T2 part closes inside the soil. **The extraction part closes only if the vegetation's N receipt is cut by the same amount in the same month.** The vegetation is integrated before the soil with the fixed rtnextract, so this needs a soil -> vegetation correction in Cohort/Vegetation_Bgc (labile N); without it, N is created. | uptake and NPP lower than (b) by up to the unpaid amount (<= about 2-3 % of uptake); plant N limitation becomes explicit | identical with n_sink_budget 0; changes n_sink_budget 1 results; needs a vegetation-side change |
| (b) current ORGN fallback | closed (per layer AVLN + ORGN unchanged); inorganic uptake overstated by the extraction part | plants get the full rx; NPP is not reduced by the budget itself | as built (switch off identical) |
| (c) defer unpaid demand to the next step / month | closed only with an explicit debt state (new restart variable, restart format change); the debt can grow in layers that run dry every year (L2 June) | uptake shifted in time; risk of a persistent debt | identical with switch off; restart format change |

- **Recommendation: (a)**, as [CE] proposes: no extraction from ORGN, explicit plant and microbial N limitation. It needs:
  - the T2 part in the soil (small);
  - the extraction part as a same-month correction of the vegetation N receipt (Cohort coupling; design and cost to be scoped, not estimated here);
  - first, the payback diagnostic to measure the fallback.
  Until then, label (b) results as "fallback active".
- **Are the -1.0 % NPP and the C-drift change artifacts?**
  - With (b), plants still receive the full rx, so the budget does not cut NPP through plant N deprivation. The NPP drop comes from the scaled T1/T2 fluxes (less AVLN moved).
  - 300-yr check, yrs 201-300, TTB against R03T2 (same physics without the budget): NPP 118.1 vs 119.4 (**-1.1 %**); soil C drift -0.20 vs -0.16 %/100 yr. These match the 75-yr -1.0 %.
  - Both differences are at the level of window drift noise (P0 vs CK NPP drift -0.7 %).
  - Under (a), NPP would be lower still (by up to the fallback share). The fallback therefore flatters NPP; it does not create the decline.
  - The C-drift change cannot be attributed without the diagnostic. ORGN removal without C raises local C:N, so it is plausibly linked.

### Item 3 — 300-yr scoring arms against P0 (cap 0.05; used 0.0400 core-h)
- Setup: from copies of the CK restart, binR94, CK config + nleach_split_out 1 (+ NUPTAKE output only), 300 yr, scored on yrs 201-300 against N2_T_R91_P_P0 (same years) with the **APPROVED §8/§9** metrics and rule. Scorer: `an95.py` = an92.py + `score8` + event counts.
- **Both arms use the current ORGN fallback.**
- For comparison, the existing §91 300-yr arms without the budget (binR91) were rescored at 0 run cost. G4 is not evaluated for them (no energy diff against P0 in that scorer path).

| arm | events | (a) dU/U | (b) CN_org ratio | (c) org µg/g ratio | gates | carried |
|---|---|---|---|---|---|---|
| **T1 r=0.3 + T2 + budget** (N2_T_R95_S_TTB) | **0** | -1.4 % neutral | 0.923 improved (94.6 vs 102.4) | 1.98 improved (1.39 vs 0.70) | all pass (G4: veg day 151 before physics day 181) | **YES** |
| T2 + budget (N2_T_R95_S_T2B) | 0 | +6.9 % improved | 0.940 improved | 0.585 **worse** (0.41) | G5 band fails | no |
| T1 r=0.3 + T2, no budget (§91 R03T2) | **418** | -3.5 % neutral | 0.941 improved | 1.96 improved | pass (G4 n/a) | yes, but 418 safety-net events |
| T2, no budget (§91 T2) | 0 | +11.9 % improved | 0.945 improved | 0.589 worse | G5 band fails | no |
| T1 r=0.3, no budget (§91 R03) | 0 | +3.3 % neutral | 0.948 improved (marginal) | 1.32 improved | pass (G4 n/a) | **yes** |

- Other numbers, yrs 201-300:

| arm | NPP | DIN | gain | soil C drift (%/100 yr) | conv |
|---|---|---|---|---|---|
| TTB | 118.1 | 0.411 | 0.148 | -0.20 | True |
| T2B | 115.2 | 0.416 | 0.146 | -0.22 | True |
| P0 | 111.4 | 0.467 | 0.097 | -0.26 | – |

- TTB vs P0: NPP +5.9 %, inside G3 ±10 %; DIN -12 %.
- Booked: prepsites 0.08 s, runTTB 67.36 s, runT2B 70.35 s, score 3.70 s, score_nb 2.42 s = 143.9 s.
- **T1 r=0.3 + budget: SKIPPED.** It would need about 68 s more (total about 0.059 > 0.05), and [CE] said to run only the two arms.
- The existing §91 T1 r=0.3 arm (0 events) already scores as carried. The budget only acts when a layer's sinks exceed AVLN/tau, so T1 + budget is probably close to it [U].
- **τ sensitivity (n_extract_tau 0.1, 0.5): not approved, not run; listed as a decision.**

### Item 4 — B2 warm-start plan (plan only; see PLAN_B2_warmstart_s95.md)
**Dependent on item 1.** [CE] recommends holding B2 until the deep-N source is fixed and the C:N profile is rechecked. I agree: the deep C:N of 38-41 and the B2b increment are products of the ungated transfer plus frozen RH.

### Core-h
| item | used | cap |
|---|---|---|
| 1 | 0.0004 (read; 0.45 s booked + about 1 s unbooked grep/sed) | 0 |
| 2 | 0.0002 (read) | 0 |
| 3 | 0.0400 | 0.05 |
| 4 | 0 | 0 |
| **total** | **0.0406** | |

### Slips
- The two item-1 read steps were booked with bk94.sh as `N2_T_R94_R95_deepread*.time` instead of `N2_T_R95_*` (naming only; 0.45 s).
- About 1 s of grep/sed code reading was not booked; it is included by estimate.
- an95.py printed numpy RuntimeWarnings (NaN casts of the layer-type means for missing layers, also present in an92). The results are unaffected.
- In the scoring JSON, G4 for the §91 comparator arms reads True only because it is not evaluated (shown as n/a in the table).

### Decisions for Elchin
1. Item 1 fix: approve a 300-yr test arm CK + `d2m_transfer_gate 1` (existing switch; about 0.02 core-h) and optionally + `rh_frozen_mode 1` (about 0.02)? A clean profile needs a 2000-yr eq (about 0.13).
2. Item 2: approve the payback diagnostic (about 0.01 core-h incl. build and 75-yr rerun), then scope option (a) including the vegetation-side correction?
3. Item 3: TTB carries under the approved rule (0 events). §91 T1 r=0.3 without the budget also carries (0 events). Which goes forward, given that TTB runs on the ORGN fallback?
4. τ sensitivity 0.1 / 0.5 for n_sink_budget: approve (about 0.04 core-h for 2 x 300 yr)?
5. B2: hold until 1 is resolved ([CE]), then use the warm-start plan with recomputed increments?
6. The X3 carbon band (definition and window) is still needed for the B2 check.
