# NSTARVE: how n_uptake_shared_cap (mode 2) should handle N-starved PFTs

Design only. No physics code has been changed. Written by TEM-dev on 2026-11-27 (ET) on feat/hg-nextract,
after the §39 diagnostic. Evidence: WORK_NOTES_hg_t2 §36-§39, figures hg_t2_fig78 and hg_t2_fig79.

## 1. What the diagnostic shows (Toolik-prod, CMT06)

**How v2 works.** v2 integrates each PFT as in legacy. Afterwards it scales the over-budget layers and debits
the removed extraction ("cut") from the PFT's pools with `debitUptake`, in this order:
1. labile N;
2. structural N, pro rata;
3. any remainder from labile N, which can then go negative.

**Pool damage from the debit.** The debit is applied to stocks after the month's N has already moved on
(uptake → labile → mobilised to tissue → part lost as litterfall N in the same month).
- For small, fast-turnover PFTs the cut is often larger than the whole N stock that is left:

  | PFT | median cut / (labn + Σ strn) | max |
  |---|---|---|
  | Grasses | 1.22 | 1.36 |
  | Forbs | 1.00 | 1.32 |
  | Decid | 0.77 | 1.04 |
  | Sedges | 0.07 | |
  | Sphag | 0.16 | |
  | Lichens, Feather | ≤ 0.04 | |

- When the cut is larger than the stock, `debitUptake` sets every strn[i] to exactly 0 and pushes labile N
  negative.
  - Legacy floor order (v2): labile N is reset to 0.001 and **N is created**. This was the +7e-3 g N m⁻² yr⁻¹
    gain in §36.
  - Floor fix (v3): the deficit moves into leaf strn, which goes **negative** (−0.005 to −0.012 g N m⁻²).
- The debit also usually leaves labile N at **exactly 0**. That happens after 78% of the cuts for Decid and 53%
  for Sedges.

**Integrator failure.** The vegetation integrator rejects any step with a negative pool. At t = 0 even the
smallest step fails, so after 100 forced steps it gives up and resets to the month-start state. 99.97% of the
give-ups are at t = 0: the whole month, including uptake, is skipped.
- Labile N = 0 combined with any outflow (mobilisation, resorption sign) means rejection at t = 0. There is no
  uptake in winter, so the PFT stays stuck until a month with positive net labile flux.
  - This causes the Jan-Apr and Nov-Dec give-ups of Decid, Sedges and Sphag in both v2 and v3.
- Negative leaf strn (v3 only) means rejection every month. A skipped month has no uptake, so the PFT never
  recovers. Grasses and Forbs are frozen in 92% of months (about 11 of 12 per year).
  - Once a year (mostly in August) a month integrates; the next debit wipes the stock out again.

**Give-up counts:**

| run | give-ups per year | negative pool |
|---|---|---|
| base | 0.06 (11 in 200 yr) | |
| v2 | 9.3 | all labile N |
| v3 | 30.5 | 71% leaf strn, 29% labile N |

**Hg Toolik.** Not rerun for this diagnostic (budget). The output already shows the same signature: PFT 3
(Forbs) LAI is constant from spin-up year ~4. Leaf C stays because the C state is reset each month, while N is
negative.

**HPC/TVC.** 0-1 vegetation give-ups in 75 yr (§38). Their PFTs have large N stocks relative to the monthly
cut, so the debit never comes near the stock size.

**Diagnosis.** A post-hoc stock debit that is not bounded by the stock is the defect. Toolik is where it
happens, because about 57% of the extraction there is over budget (§36).

## 2. Options

Shared requirements for every option:
- default off, behind `n_uptake_shared_cap` (a new mode 3, or a sub-switch `n_uptake_starve` under mode 2);
- mode 0 and mode 1 bit-identical;
- yearly N closure at base level (≤ 2e-5 g N m⁻² yr⁻¹);
- no negative vegetation pools handed to the integrator.

### A. Bounded debit + conserving N debt, repaid from future uptake (recommended)

**Mechanics** (all inside `Vegetation_Bgc::applyUptakeCut`, mode 3 only):
1. The debitable N is `D = max(0, labn − ε) + Σ_i max(0, strn_i − strn_min_i)`, where:
   - ε = 0.001 g N m⁻² (the legacy labile floor value);
   - `strn_min_i = c_i / cnmax_i`, with cnmax_i = k × the PFT's cneven (k = 3), or ≥ 0 for pools with no C.
2. Debit `min(cut, D)` as now: labile first, down to ε, then structural pro rata, down to strn_min.
3. The remainder `R = cut − min(cut, D)` goes into a new per-PFT pool `ndebt ≥ 0`.
4. Each later month, after integration and before any new cut, repay
   `p = min(ndebt, max(0, labn − ε) + Σ_i max(0, strn_i − strn_min_i))` from labile first, then structural.
   Set `ndebt −= p`.
5. Pre-allocate or reset ndebt in restart files. Write a new restart field, and read it as 0 when it is absent
   so old restarts still work.
6. Output: subtract ndebt in the VEGNTOT and VEGN outputs (or write NDEBT and add it to closure.py). Report
   cumulative debt and repayments in the shared-cap summary line.

**Mass balance.** Exact by construction: the soil kept the full cut, and the vegetation holds the borrowed R as
an explicit negative pool. Monthly closure is exact once NDEBT is in the budget. No N is created or destroyed.

**Integrator effect.** The integrator never sees labile N below ε or strn below strn_min, so the t = 0
rejections disappear. That covers both the winter labile-N = 0 case and the v3 negative leaf strn.

**Expected Toolik effect:**
- Vegetation give-ups fall to about base (≤ 1/yr).
- Grasses and Forbs grow again.
- The debt flux is about the size of v2's created N, ≈ 7e-3 g N m⁻² yr⁻¹ (4% of uptake). It is repaid
  within the following growing season unless a PFT is permanently over-extracted. A debt that grows over
  years is the signature to watch.
- NPP: likely somewhat above v3 (−43%) and near or slightly above v2 (−38%). In v2 PFTs were partly frozen in
  winter only; now no PFT is frozen, but the debt is repaid with real N.
- The structural Toolik N limit (§33/§36) remains. This option fixes numerics and conservation, not the
  ecology.

**Risk to HPC/TVC.** Bit-identical to v3 (= v2 at HPC/TVC) in every month where `cut ≤ labn − ε` and no strn
goes below strn_min.
- §38 shows the floor fired once in 75 yr at HPC W. So identity is expected, except possibly that month
  and the months after it.
- The identity check is part of the test plan. If any case differs, report the month, the size and the
  propagated difference.

**Tests (doctest):**
- bounded debit never takes labile N below ε or strn below strn_min;
- conservation: Δlabn + ΣΔstrn + ΔR = −cut, over 5,000 random cases, including cut > stock;
- repayment never violates the floors, and debt is non-increasing when there is no new cut;
- `cut ≤ D` gives a result identical to `debitUptake` when ε = 0 and strn_min = 0. This is the regression
  link to v2/v3;
- a restart round trip of ndebt.

**Run plan and core-h (mode 3, no G2):**

| step | core-h |
|---|---|
| off identity: Hg Toolik + 1 production case (unchanged mode 0 and 1 path; plus objdump as in §37) | 0.035 |
| HPC/TVC 4 cases, identity against N3_V3 | 0.034 |
| Toolik-prod 200 yr, with the NX4 diagnostic binary as well (the diagnostic is non-intrusive, §39) | 0.006 |
| Hg Toolik sp200 + tr75 | 0.030 |
| **total** | **≈ 0.11** (cap 0.13 with a G2 pair) |

### B. Two-pass: limit uptake inside the integration, so N limitation downregulates C (physically best)

**Mechanics:**
1. Pass 1: today's v2. Integrate every PFT from a saved state and compute the per-layer scaling and each
   PFT's cut.
2. Restore the month-start state.
3. Pass 2: integrate each PFT again with its uptake capped at `actual − cut`, using the v1 `sc_cap` /
   `sc_frac` hooks that already exist in prepareIntegration.

The existing N-limitation of NPP (nfeed) then lowers C assimilation and allocation in the same month. There is
no post-hoc debit at all.

**Mass balance.** Exact: the uptake used in the integration is the uptake the soil gives.

**Expected Toolik effect.**
- No stock debit, so no frozen PFTs. NPP is reduced where N is short, which is the correct coupling.
- NPP likely between v2 and v1 (v1 was −82%, but v1 used claims, not actual uptake). Expect about −35 to −50%,
  driven by the real N limit.

**Risk to HPC/TVC.** Every bound month changes, because uptake is now cut inside the integration instead of
debited afterwards: 17-25% of months at HPC/TVC (§36).
- Not bit-identical to v2/v3; it has to be compared with base again.
- Expected changes are small at TVC and moderate at HPC, where NPP was +4/+5% vs base under v2.
- Also costs about 1.3-1.5× the vegetation integration time.

**Tests.**
- Pass 2 uptake equals actual − cut, to 1e-12;
- restore fidelity (pass 1 with no binding gives a single-pass result identical to legacy);
- conservation;
- per-layer budget respected.

**Core-h.** About 0.15-0.20. That covers the same run set as A at ×1.3-1.5 cost, plus a full HPC/TVC
comparison against base, because identity is not available.

### C. Minimum structural-N floor, giving the unpaid cut back to the soil

**Mechanics.** Bound the debit as in A, but do not keep the remainder R as debt: un-cut it, so the soil
extraction is restored by R, taken from the same layers pro rata.

**Mass balance.** Exact, but the per-layer budget 0.95·AVLN0 can then be exceeded by R.
- Layers have only 5% headroom.
- If R exceeds the headroom, the soil AVLN can go negative. That brings back the soil safety net and the
  give-ups that v2 removed.

**Expected Toolik effect.** No frozen PFTs. Soil give-ups probably return in some months, because Toolik
extraction exceeds the budget in 32-34% of months.

**Risk to HPC/TVC.** Same identity argument as A.

**Tests.** As A, plus a check that soil AVLN stays non-negative and that R ≤ headroom.

**Core-h.** ≈ 0.11, as A. A fallback is needed when R exceeds the headroom, which adds complexity.

## 3. Recommendation

**Implement A (bounded debit + conserving N debt) as mode 3,** keeping modes 0, 1 and 2 untouched.
- It is the smallest change to the v2/v3 structure that removes both defects: N creation and frozen PFTs.
- It conserves N exactly by construction.
- It is expected to be bit-identical at HPC/TVC (cheaply verifiable against N3_V3).
- Cost about 0.11 core-h.

Keep **B** as the longer-term physically consistent design. It belongs in a later calibration-coupled
decision, because it changes HPC/TVC results and needs a full re-comparison against base.

**Reject C.** It reopens the soil budget that v2 was built to protect.

Decisions for Elchin:
- **ε value:** 0.001, matching legacy.
- **strn_min:** k = 3 × cneven, or simply ≥ 0. With ≥ 0 only the labile ε matters, and the integrator can still
  hit strn = 0 with litterfall N > 0, so k × cneven is safer.
- **Debt monitoring:** whether a growing debt should trigger a per-PFT warning or a hard cap.

**Adoption scope until A is done.** Keep any HPC/TVC adoption of v3 scoped to HPC/TVC (§38), and keep CMT06 out.
