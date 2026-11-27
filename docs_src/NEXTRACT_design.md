# NEXTRACT: design for fixing the plant-N extraction / soil give-up path, with the production impact measured (design only, no physics change)

Requested by Elchin (widget answer to t261s1982, 2026-11-26 ~7:20 PM ET): "Draft a design for fixing the N extraction / give-up path
(0 core-h) and measure how often it fires and what it changes in production v5q-gpp-fleaf2 runs, read-only".
TDDD-27 follow-up to NCYCLE (WORK_NOTES 33, `NCYCLE_design.md` section 9).

- **No physics change has been implemented.** No source file was edited, no binary was built, nothing was pushed.
- **Production was only read.** I read v5q-gpp-fleaf2 29f26b5d with `git show` (box copy of the relevant files: `nextract/src29/`).
  The runs used the existing clean production build `bins/bin_base` (md5 452bcca8, built from the detached
  `~/tem-dev/base` worktree at 29f26b5d, status clean). They ran on **new copies** of the production regression case set
  (`regress/cs/prod`, S22 / S21H) and of the section-32 Toolik production-format copy. The copies used only **existing
  default-off switches**: `soil_giveup_diag`, which writes stderr/CSV only (shown bit-identical below), plus G1 and G2.
- **X3 fl0.03 stays the CMT06 calibration of record.** The f_conn decision is untouched.
- Line numbers refer to 29f26b5d. The Hg branch `feat/hg-nloss` (4d94b3ba) has the same functions, with the numbers given
  in brackets where they differ. The one functional difference is that `n_safetynet_conserve` 2 (Hg branch only) adds a
  double-precision soil accumulation on top of L1.

---

## 1. The code path (what happens in a month)

| # | step | where (29f26b5d) [Hg branch] | fact |
|---|---|---|---|
| 1 | Each PFT computes its uptake | `Cohort::updateMonthly` loop 950-958: `vegbgc[ip].prepareIntegration` -> `vegintegrator[ip].updateMonthlyVbgc` -> `afterIntegration`, **per PFT, before the soil** | The vegetation integrates first and books the whole month's uptake in the plants. |
| 2 | Each PFT sees the whole soil | `Cohort::assignSoilBd2pfts_monthly` 1442-1445 [2138] (`bd[ip].m_sois = bdall->m_sois`) | Every PFT reads the same month-start AVLN. |
| 3 | Vascular cap | `Vegetation_Bgc::deltanfeed` 526-538 [561-562] | innuptake <= 0.95 x AVLN of the layers where **this PFT** has fine roots. The cap is **per PFT**, with no sharing. |
| 4 | Non-vascular cap (N3, default 1) | `Vegetation_Bgc::deltanfeed` 541-555 [578-579] | innuptake <= 0.95 x AVLN of the moss + fibric layers (type <= 1) for **each moss PFT**. This overlaps the vascular cap on the fibric layers. |
| 5 | Per-layer extraction | `Vegetation_Bgc::afterIntegration` 851-877 [882, 900] | nextract[il] = (snuptake + lnuptake) x fracnuptake[il] (vascular), or AVLN x liq weights (moss). |
| 6 | Summed over PFTs | `Cohort::getBd4allveg_monthly` 1568 [2264] | The column extraction is the sum of the per-PFT extractions. **It can reach (number of PFTs) x 0.95 x AVLN.** Production sites have 3 (TVC) or 4 (HPC) active PFTs. |
| 7 | Soil-side distribution | `Soil_Bgc::prepareIntegration` 315-347 [1636-1744] | rtnextract = min(ex, AVLN) per layer, and the excess is moved to layers with headroom, **only if total <= column AVLN**. Otherwise (341-345) the **raw vegetation per-layer extraction** is used, with no layer limit. This is a cliff: a 0.2 % excess switches from an AVLN-proportional to a root-fraction distribution, and the layers with almost no AVLN are then overdrawn by about 10x (HPC diag: layer 5, AVLN0 0.0009, extraction 0.009). |
| 8 | Zero-order sink in the soil ODE | `Soil_Bgc::deltan` 911-930, `Soil_Bgc::deltastate` 1336-1354 | The extraction is a fixed rate for the month (Soil_Bgc.h 228-240). Immobilisation (`getNimmob`/`getNetmin`) and leaching drain AVLN further. |
| 9 | RKF45 gives up | `Integrator::adapt` 542-601 | Any step that makes a pool negative is rejected. dt is halved to 0.5^20 (562), and after 100 forced steps (`maxitmon`, 599-601) `blackhol = 1`. |
| 10 | Safety net | `Integrator::updateMonthlySbgc` 284-286 -> `applySoilSafetyNet` 303-357 | The soil state is reset to t0. The rest of the month's litter/debris/deposition inputs are delivered. **Decomposition and N transformations for (1 - t0) of the month are skipped.** |
| 11 | L1 debit (`n_safetynet_conserve` 1, production config) | `conserveSafetyNetN` 369-394 | (1 - t0) x sum(rtnextract) is debited **from ORGN** of the extracting layers, then any ORGN, then AVLN, then carried as `n_debt` (`payNDebt` 423). This is in effect an **unbooked organic-N uptake**: it bypasses AVLN and NETNMIN, and no output shows it. |
| 12 | Existing default-off fixes | G1 `n_extract_limiter` (Soil_Bgc.h 228-248, `limitedExtraction` 130; applied in deltan 917-924 and deltastate 1336-1341); G2 `soil_giveup_retry` (Integrator.h 151-158, updateMonthlySbgc 265-283); NP `soil_negpool_fix` (Integrator.h 165-177, updateMonthlySbgc 250-255, `clampLayerN` 399); diag `soil_giveup_diag` (Runner.cpp 106-112, 143-148, `report_giveup_diag`) | Parsed in ModelData.cpp 168-186 and 234-241; unit tests in tests/unit/test_fixes_v5m.cpp, test_fixes_v5n.cpp, test_negpool_v5q.cpp. **The production case set already runs `soil_negpool_fix` 1 and `n_safetynet_conserve` 1.** |

**Three ways the extraction overshoots AVLN (measured, section 2):**
- **(i) Per-PFT caps that overlap (steps 3, 4, 6).** In 100 % of HPC main-run give-ups, and in 56 % at Toolik-prod, the month's
  total extraction exceeded the month-start **column** AVLN (median 1.12-1.17x and 1.05x). No single PFT can exceed 0.95x
  column AVLN, so this only happens when two or more PFTs draw on the same layers.
- **(ii) The prepareIntegration cliff (step 7).** Once the total is above the column AVLN, the layer limit is dropped completely.
- **(iii) Layer drawdown to zero (TVC).** At TVC the column ratio is only about 0.25-0.27, but the redistribution in step 7
  fills a layer's extraction up to **100 % of its month-start AVLN** (rtnextract = AVLN0 exactly in all 6 TVC spin events).
  In-month immobilisation then pushes that layer below zero.

## 2. Production impact (measured, read-only with respect to production)

**Data sources:**
- (a) **Existing** production runs `regress/out/e0_neutral_base_prod/A`: 29f26b5d `bin_base`; 8-case set; 20-yr sc spin
  from the case restart, then 75-yr sc main 1950-2024. The run logs already hold every safety-net event, with t0 and the
  L1 debit.
- (b) **New copies** (0.1083 core-h):
  - `soil_giveup_diag` 1 (D) for HPC_W, HPC_NW and TVC_W. All 130 output variables were **bit-identical** to (a) (0 differ),
    so the diagnostic is state-neutral.
  - G1 (`n_extract_limiter` 1, tau 0.2) and G2 (`soil_giveup_retry` 1; negpool 1 is already in the production config) for the
    4 nfeed cases.
  - The Toolik CMT06 production-format copy (section 32 NL_P01_S, sp 200, run here with `bin_base`) as D / G1 / G2, all with
    `soil_negpool_fix` 1. D reproduces the `binP29` run NL_P01_S exactly: NPP 69.793, 220 events in Jul-Sep.
- Nonfeed cases have no soil N cycle (0 events, not shown).
- Definitions:
  - Thawed season = months with the top non-moss layer above 0 °C, 4.0-4.4 months/yr.
  - Safety-net (SN) share = L1 debit / (NUPTAKEST + NUPTAKELAB).
  - Scripts: `nextract/src/` (mk_nx.py, runNX.sh, an_nx.py, cap_est.py, plots_nx.py). Data: `data/nextract/`.

| run | arm | give-ups/yr | skipped month-fractions/yr | % of thawed season | SN debit g N/m2/yr | uptake g N/m2/yr | SN share | NPP | NPP last 10 yr | GPP | VEGN end | SOILORGN end | AVLN end | RH | NETNMIN | SOC end |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| HPC_W main | prod | 0.707 | 0.666 | 15.2 | 0.609 | 1.925 | **31.6 %** | 180.2 | 188.4 | 272.3 | 35.63 | 1768.5 | 0.98 | 175.6 | 1.23 | 36154 |
| HPC_W main | G1 | 0.027 | 0.017 | 0.4 | 0.019 | 1.923 | 1.0 % | +0.1 % | -1.2 % | -0.3 % | -1.7 % | +0.0 % | -5.8 % | +2.0 % | +45.8 % | -0.7 % |
| HPC_W main | G2 (+NP) | 0.027 | 0.017 | 0.4 | 0.019 | 1.923 | 1.0 % | +0.1 % | -1.2 % | -0.4 % | -1.8 % | +0.0 % | -5.8 % | +2.0 % | +45.8 % | -0.7 % |
| HPC_NW main | prod | 0.653 | 0.619 | 14.9 | 0.584 | 1.792 | **32.6 %** | 166.8 | 174.2 | 240.2 | 27.07 | 1776.0 | 1.52 | 168.5 | 1.13 | 36228 |
| HPC_NW main | G1 | 0.067 | 0.033 | 0.8 | 0.036 | 1.808 | 2.0 % | +0.5 % | -1.7 % | +0.3 % | +1.4 % | -0.0 % | -4.7 % | +1.2 % | +48.8 % | -0.4 % |
| HPC_NW main | G2 (+NP) | 0.053 | 0.032 | 0.8 | 0.036 | 1.808 | 2.0 % | +0.5 % | -1.7 % | +0.3 % | +1.5 % | -0.0 % | -4.7 % | +1.2 % | +48.8 % | -0.4 % |
| TVC_W main | prod | 0 | 0 | 0 | 0 | 0.066 | 0 | 192.6 | 205.6 | 475.5 | 30.20 | 2897.9 | 6.82 | 225.0 | 0.11 | 65337 |
| TVC_W main | G1 / G2 | 0.053 / 0 | 0.009 / 0 | 0.2 / 0 | 0 | 0.066 | <= 0.2 % | <= 0.1 % | <= 0.1 % | <= 0.1 % | <= 0.1 % | 0 | -1.3 / +0.4 % | -0.1 % | -0.8 / +0.5 % | 0 |
| TVC_NW main | prod | 0 | 0 | 0 | 0 | 0.055 | 0 | 163.9 | 170.5 | 412.5 | 29.76 | 2903.7 | 1.15 | 195.4 | 0.03 | 65238 |
| TVC_NW main | G1 / G2 | 0.053 / 0 | 0.004 / 0 | 0.1 / 0 | 0 | 0.055 | <= 0.1 % | <= 0.1 % | <= 0.1 % | 0 | 0 | 0 | 0 / +0.4 % | -0.1 % | +0.2 % | 0 |
| TVC_W / NW spin 20 yr | prod | 0.30 / 0.30 | 0.13 / 0.15 | 3.2 / 3.8 | 0.08 / 0.09 | 0.41 / 0.40 | 19.3 / 23.1 % | | | | | | | | | |
| HPC_W / NW spin 20 yr | prod | 0.30 / 0.25 | 0.26 / 0.22 | 6.2 / 5.2 | 0.26 / 0.23 | 1.94 / 1.91 | 13.6 / 12.3 % | | | | | | | | | |
| Toolik-prod sp 200 | prod | 1.100 | 0.583 | (~13 %*) | 0.144 | 0.592 | **24.4 %** | 69.8 | 71.9 | 141.1 | 1.79 | 2529.2 | 0.57 | 83.8 | 0.17 | - |
| Toolik-prod sp 200 | G1 | 0.005 | 0.005 | - | 0.001 | 0.559 | 0.2 % | **-8.8 %** | -1.5 % | -5.9 % | -9.3 % | -0.0 % | -1.0 % | -2.5 % | +19.8 % | - |
| Toolik-prod sp 200 | G2 (+NP) | 0.005 | 0.005 | - | 0.001 | 0.559 | 0.2 % | -8.8 % | -1.5 % | -5.9 % | -9.3 % | -0.0 % | -0.9 % | -2.5 % | +19.5 % | - |

\* Toolik-prod has no monthly soil temperature output. The value assumes a 4.5-month thawed season (NCYCLE N0).

**Production findings:**
1. **How often it fires.**
   - **HPC (S21H):** in every main year about 2/3 of a give-up, all in Jul-Sep (76-83 % in August). That skips **15 % of the
     thawed-season soil integration**, and the safety net supplies **about a third of all plant N uptake** (0.58-0.61 of
     1.79-1.93 g N/m2/yr), booked from ORGN.
   - **TVC (S22):** no give-ups in the 75-yr main run. There are 0.25-0.30/yr in the 20-yr spin, where the safety net supplies
     19-23 % of the uptake (layer drawdown, mechanism iii).
   - **Toolik CMT06 in production code:** 1.10/yr, with an SN share of 24 %.
   - G2 retries: 50-65 per 75 yr at HPC (2-4 still give up) and 187 per 200 yr at Toolik-prod (1 gives up).
   - TVC spin: G1 does not remove the give-ups (0.30-0.35/yr) and G2 retries fail 6/6. These residual events are layer-level
     (column ratio about 0.27) and are not explained yet.
2. **What removing the give-up changes.** G1 and G2 (+NP) agree to within 0.1 % everywhere. G2 is surgical: months without a
   give-up are bit-identical.
   - **NPP is not raised.** HPC: 75-yr mean +0.1 / +0.5 %, last decade -1.2 / -1.7 %. Toolik-prod: -8.8 % (200-yr mean),
     -1.5 % in the last decade. TVC: < 0.1 %.
   - NETNMIN rises strongly (HPC +46-49 %, Toolik +20 %), because the skipped decomposition / mineralisation now happens.
   - RH: +1-2 % (HPC). The skipped-RH estimate is 24-26 g C/m2/yr, but most of that C is respired later from the delivered
     litter; event-month RH was 6-7 % of the same-month climatology.
   - SOC: -0.4 / -0.7 % by 2024 (HPC).
   - AVLN end: -5 / -6 % (HPC).
   - SOILORGN: ±0.04 %. VEGN: -1.8 to +1.5 % (HPC), -9 % (Toolik).
   - **Why NPP does not rise:** the legacy reset leaves AVLN at its t0 value. That is an artificial AVLN floor, and the rest
     of the uptake comes from ORGN. Once the month integrates to the end, AVLN is drawn down, next month's month-start-based
     uptake falls (Toolik -5.6 %) and so does NPP. **The give-up is a numerical failure with a mass-path consequence, not
     the cause of the Toolik NPP gap.** This corrects the N0 expectation in `NCYCLE_design.md` section 9.
3. **Shared-cap estimate** (option c, 0 core-h, `cap_est.py`). Trimming the event-month total to 0.95x month-start column AVLN
   removes at least 0.10-0.12 g N/m2/yr at HPC (**5.6-6.4 % of uptake**) and 0.035 at Toolik-prod (5.9 %). This is a lower
   bound, because only event months were diagnosed.

**Bounds for a "without give-up" state that would need physics changes (not run):**
- **Mineral-N-only uptake** (no ORGN path at all): the uptake would fall by up to the SN share (HPC <= 32 %, Toolik-prod
  <= 24 %). If NPP scales with uptake at a fixed C:N, that is an upper bound on the NPP loss: <= 32 % / 24 %.
- **G1 / G2:** keep the organic path inside the integrated month and give the measured ~0 to -9 %.
- So the plausible range for a correct integrator with today's caps is **NPP -9 % to +0.5 %, and down to -32 % if organic
  uptake is removed entirely**.

## 3. Fix options

Every new option is a model_settings switch that defaults to 0. It is bit-identical when off (the legacy arithmetic path is
untouched), has pure-helper unit tests and a Hg-off 8-case production identity test, and is documented in the header
comment block with references, as for L1/G1/G2/NP.

### (a) G1 `n_extract_limiter` 1, always on (existing; tau = `n_extract_tau`, default 0.2)
- **What:** the AVLN part of each layer's extraction is r x min(1, AVLN/(tau r)), and the rest comes from that layer's ORGN.
- **Mass balance:**
  - Closed: the total extraction is unchanged, and the ORGN share is booked inside deltastate.
  - AVLN can no longer go negative from extraction alone.
  - ORGN can: a rooted or rootless layer with ORGN of about 0 (the Hg Toolik moss layer, n_rootless_fix 2) is then driven
    negative. It needs `soil_negpool_fix` 1.
- **Pros:**
  - It exists and is tested (test_fixes_v5n).
  - Measured here: give-ups -90 to -99.5 %, SN share down to 0.2-2 %.
- **Cons:**
  - It changes every month in which any layer's AVLN falls below tau x r, not only the failing ones, so the calibration
    drifts everywhere.
  - tau is arbitrary.
  - The ORGN-sourced uptake still exists, now hidden inside deltastate (it is not an output either).
  - It does not remove the cause (the overlapping caps).
  - It added give-ups at TVC main (0.053/yr vs 0) and leaves the TVC spin give-ups.
- **Expected effect:** as measured, NPP 0 to -9 %, NETNMIN +20-49 %.

### (b) G2 `soil_giveup_retry` 1 + `soil_negpool_fix` 1 (existing)
- **What:** only a month that gives up is redone from its start with the G1 limiter on.
- **Mass balance:** as (a), in the retried months only. NP books every negative-pool repair as debt and pays it from
  ORGN/AVLN, so total N is conserved to float round-off.
- **Pros:**
  - **Months without a give-up are bit-identical to legacy**, which gives the smallest calibration footprint.
  - It exists and is tested (v5n, negpool_v5q). Production already runs NP 1, so in production this is a one-switch change.
  - Measured effect is the same as G1.
- **Cons:**
  - It treats the symptom: 2-6 % of retries still give up, and TVC spin retries fail 6/6.
  - Without NP it locks the soil (NCYCLE N1, Hg Toolik: RH -> 0).
  - Results depend on whether a month happens to fail.
  - The organic-uptake path is still unbooked as an output.
- **Expected effect:** as G1.

### (c) Shared total cap for vascular + moss uptake (new: `n_uptake_shared_cap` 0/1)
- **What:**
  1. Before the PFT loop (Cohort 950), compute each PFT's uncapped demand d_p (the existing getNuptake / nmax x ffoliage)
     and its accessible-layer set L_p (fine-root layers for vascular PFTs, moss + fibric for non-vascular ones).
  2. Allocate a **single** budget per layer: B_l = 0.95 x AVLN_l (month start).
  3. Each PFT's demand is spread over its layers in proportion to AVLN_l x (root fraction or liq weight).
  4. Each layer is scaled down pro rata among the PFTs that use it, if the claims exceed B_l.
  5. The per-PFT result replaces the 0.95 cap in deltanfeed (526-555) and the per-layer split in afterIntegration (851-877).
  6. In prepareIntegration (315-347), the raw-extraction fallback is replaced by a layer-limited proportional distribution.
     With (c) on, total <= 0.95 x column AVLN always holds, so the fallback becomes dead code.
- **Mass balance:** trivially closed. It only lowers the plant uptake, and no new pool or flux is added. Fewer give-ups means
  less L1 ORGN debit.
- **Pros:**
  - It removes the root cause (i) and the cliff (ii).
  - It is local and deterministic, and keeps the uptake equal to the soil extraction by construction.
  - With one PFT it is identical to legacy, which can be unit-tested.
- **Cons:**
  - It is new code in the veg/soil interface (Cohort + Vegetation_Bgc + Soil_Bgc).
  - It does not address (iii), the in-month immobilisation drawdown, so (b) is still needed as a backstop.
  - It lowers uptake (>= 5.6-6.4 % at HPC, 5.9 % at Toolik-prod), so it changes the calibration of N-limited CMTs.
- **Expected effect:**
  - Give-ups: most of the HPC / Toolik events disappear (the over-extracted share). The residual drawdown cases remain.
  - SN share: down to the residual (iii) part.
  - NPP: down by a few % where N-limited (estimate -2 to -9 %, bounded by the uptake cut).

### (d) Explicit organic-N uptake (new: `n_org_uptake` 0/1 + `n_org_frac` / `k_org` parameters)
- **What:** a booked flux ORGN -> plant (per layer, for example a fraction of the gross mineralisation or a Michaelis-Menten
  term in the layer's DON proxy), added to the plant N supply in deltanfeed and removed in deltastate. Output: new
  `NUPTAKEORG`.
- **Mass balance:** closed if it is debited per layer with an ORGN floor (or NP) and included in the N budget check.
- **Pros:**
  - It is the honest version of what the safety net does today: it supplies 24-33 % of plant N, matching the references
    already cited in L1 (Näsholm et al. 1998, doi:10.1038/31921; Schimel & Bennett 2004, doi:10.1890/03-8002).
  - It is the **only** option that can legitimately raise plant N supply (and NPP) at Toolik.
- **Cons:**
  - It is new physics with new parameters, and needs calibration and Calibration-expert targets.
  - It interacts with (c): the cap must exclude the organic part.
  - It can hide true N limitation if mis-tuned.
- **Expected effect:** tunable. It can restore or exceed today's de-facto 24-33 % organic share, without integrator failures.

## 4. Recommendation

**(c) + (b) now, (d) as a separate calibration decision.**
1. **Implement (c) `n_uptake_shared_cap`** as the structural fix. It removes the per-PFT and vascular/moss double-counting and
   the prepareIntegration cliff, which together cause 100 % of the HPC give-ups and 56 % of the Toolik-prod ones.
2. **Keep (b) G2 + NP as the backstop** for in-month drawdown, mechanism (iii). In production this means only
   `soil_giveup_retry` 1 (NP is already on); in the Hg branch it means G2 + NP.
3. **Do not use (a) always-on.** It gives the same result as (b) here but changes every month and depends on tau.
4. **Route (d) through the Calibration-expert and Elchin.**
   - Removing the give-up (any of a, b, c) **removes a de-facto 24-33 % organic-N supply** and lowers NPP by 0-9 %
     (measured) or more.
   - If the model should keep organic uptake, it should be explicit, booked and calibrated (d), not a numerical side effect.
   - None of (a)-(c) is an NPP lever for the Toolik 145 target.
5. **Report the production impact to the production owner.** HPC S21H books a third of its plant N through the safety net,
   so any production change needs its own MIP-version decision. **Nothing here changes v5q-gpp-fleaf2.**

## 5. Test plan (proposed; needs a new budget: NCYCLE has 0.046 core-h left)

| step | what | runs | core-h |
|---|---|---|---|
| T0 | Unit tests for (c): allocator helper (sum <= 0.95 x layer AVLN; pro rata; 1 PFT == legacy cap; zero/negative AVLN; moss-only; disjoint layer sets unchanged), the prepareIntegration distribution with (c) on, and the off path bit-identical. Same pattern for (d) later. | build -j2 + unit | 0 |
| T1 | Off identity: Hg-off 8-case production identity (run_regression, A reused) on the Hg branch + the same patch on a 29f26b5d copy (Toolik-prod identity, 1 x sp 200) | 8 + 1 | 0.08 |
| T2 | Production impact on copies: 4 nfeed cases x {(c), (c)+G2} + Toolik-prod sp 200 x {(c), (c)+G2}, all with diag 1 | 8 + 2 | 0.08 |
| T3 | Hg branch Toolik (TC proxy sp 200 + tr 75, X3, BNF 0.15, `layer_n_remap_fix` 1): {G2+NP, (c), (c)+G2+NP}; restart-N vs yearly-N check in each run | 3 | 0.11 |
| T4 | N3-style T3K re-score of the T3 arms (report-only, 9 bands + MeHg) | 0 | 0 |
| | **Total** | | **~0.27 (cap 0.30)** |

Gates:
- N closure <= 1e-4 g N/m2/yr.
- Give-ups/yr and SN share reported.
- NPP / GPP / VEGN / SOILORGN / AVLN / RH / NETNMIN against legacy.
- Restart-N = yearly-N.
- Identity PASS when off.
- No adoption: (c) stays default-off until the Calibration-expert and Elchin decide.

## 6. Open items
- The residual TVC spin give-ups (layer-level, column ratio about 0.27; G1 and G2 do not remove them) need a diag look at the
  failing layer's immobilisation / leaching terms.
- TVC main plant N uptake is only 0.055-0.066 g N/m2/yr, against 0.40-0.41 in the spin (production config). It was noticed
  and not investigated.
- The Hg-branch Toolik with G1 alone (tested here only in production format), and with G2 + NP, has not been run yet; that
  is T3.
