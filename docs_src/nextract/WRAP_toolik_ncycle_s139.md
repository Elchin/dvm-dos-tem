# §139 - Toolik N-cycle wrap note: items 1-7 parked for now; back to Hg (local branch, not adopted, no runs, no code)

Date: Dec 8 2026 (ET). Branch: `feat/n-ri-candidate` (local), parent commit 236a27cd (§138).
Scope of this commit: this note and the §139 work-notes entry. No runs, no code, no parameter edits, no new model output. Nothing adopted. Production `v5q-gpp-fleaf2` untouched. **X3 fl0.03 stays the CMT06 Toolik calibration of record.**

**Bottom line.**
- Wrapping is **parking**, not declaring the Toolik N cycle solved.
- Of the seven recommended items, three meet the wording they were scored against, on the local branch only: **item 4** (uptake), **item 5** (C and thermal side) and **item 6** (restart chain).
- Four are not resolved: **item 1** (column N drift) and **item 2** (soil C:N, active mineral) are parked as structurally limited; **item 7** (start state) is parked with item 2; **item 3** (organic AVLN) meets the pooled test only.
- It is OK to return to Hg development with these open, as long as RI stays a local candidate and nobody treats the Toolik N cycle as solved. It is **not** OK to adopt RI or start pan-Arctic runs on the strength of this pass.

---

## 1. Purpose and scope

- **Dec 2 2026.** Elchin asked when the Toolik N-cycle work could be wrapped so he could return to the Hg model, and what criteria would mean the N cycle is solved. A seven-item "solved" checklist was recommended. **Elchin never locked it** (nor a wrap baseline). Everything below is scored against that recommended, unlocked checklist.
- **Dec 8 2026.** Elchin asked to resolve the items one by one, decide ourselves, and report progress. §123-§138 are that pass (one item at a time, decision notes where needed, with Calibration-expert review).
- **Dec 8 2026, later.** Elchin asked to wrap for now, put an extensive note in the commit, and go back to Hg branch development. This note is that wrap.
- **What "wrap" means here:** the work stops in a documented state. Open items are parked with their reason and what would reopen them. Nothing is adopted, nothing in production changes, and none of the parked items is to be read as accepted by Elchin.
- **Wording available.** The full Dec 2 text is recorded in the notes only for item 4 (§136) and item 5 (§137). For items 1, 2, 3, 6 and 7 the notes carry the item titles and the bars used in the sections (§123, §125, §132, §106/§111, §127); those are quoted below as the working wording, and are marked as such.

## 2. The candidate (RI) and what is on the branch

- **Plain RI** on local branch `feat/n-ri-candidate` (off 1dc657fd; carries the binR110 code since §116). Taken forward on Elchin's "go ahead" (Dec 8) as a local candidate only.
- **RI keys (all default-off):** `d2m_transfer_cn 1, d2m_transfer_cn_mode 2, d2m_transfer_cn_target 25` (respire-mode deep transfer at C:N 25) and `org_reinit_cn 1, org_reinit_cn_target 55` (one-time organic C:N re-init to 55 at restart; adds 86.3 g N m⁻² at Toolik).
- **T1 keys (as in RI and REF):** `nleach_split_out 1, d2m_transfer_gate 3, n_avln_perc 1, avln_perc_r 0.3`.
- **Restart switches F1-F5:** `restart_thermal_memory`, `restart_pft_frozen`, `restart_bgc_queue`, `restart_growingttime` = 1 (F1/F2 §102, F3 §103, F4 §104, F5 §105). Parsed in ModelData.cpp (§116/§117); no cwd `config.js` reads remain (the §116 hazard is closed in §117).
- **Default-off, not adopted.** Switches-off is identical to binR91/binR85 (§116). It is not bit-identical to production 29f26b5d on the standard regression; §118 traced that to two separate, intended causes (66cfec02 and the Hg tracer in the case config), with no patch needed.
- **66cfec02** (restart carries BNF previous-year memory and ponded water; bug fix) stays on the branch. Elchin accepted it as an unconditional bug fix on Nov 21 2026 (recorded in memory; §118 noted the approval was not found in the sources opened then).
- **B2a retired** (§116; plan moved to regs103/_aside, code stays default-off).
- **No root C:N change** (cnevenbr / C45-C48 not carried; §114/§115: root C:N lowering costs deep L4-L6 SOC).

## 3. The seven items

Summary table (RI, Toolik CMT06; numbers from the work notes and regs docs):

| # | item | verdict at wrap | sections | key numbers |
|---|---|---|---|---|
| 1 | column N stops drifting | **parked, structurally limited** | §123, §124 | input 0.600; DIN overland 0.434; DON 0.058; NLOST 0.492; gain 0.108 (18 %) |
| 2 | soil C:N in the measured bands | **parked, structurally limited (active mineral L4-L6)** | §125-§131 | L4-L6 178/180/94 vs 19-23; L1-L3 67/68/70 in 36-79 |
| 3 | organic AVLN in 2-24 µg/g | **meets the pooled test only; not resolved** | §132-§134 | candidate pooled 2.42; by layer none inside |
| 4 | uptake real and accounted for | **resolved on Dec 2 wording (local, not adopted)** | §135, §136 | safety net 0; give-ups 0; mineral 0.248 = implied 0.248 |
| 5 | C and thermal side intact | **met on Dec 2 wording, y501-600 (local, not adopted); added deep-SOC gate fails** | §137, §138 | NPP +0.3 %, GPP +1.0 %, ALD −0.9 cm; deep SOC −8.45 % at y600 |
| 6 | restart chain | **resolved on the branch with F1-F5, incl. 50+50** | §104-§106, §111-§113, §116, §117, §133 T7 | bitwise chains; mid-season restart not covered |
| 7 | start state | **parked with item 2** | §125-§131 | CMT06/55 still starts at C:N 84 (84.2) |

### Item 1 - column N stops drifting (parked, structurally limited)

- **Working wording (§123 bar):** a small net change against input **and** losses that scale with added N. Both clauses are required. Small drift alone does not count.
- **Budget, RI y201-300, g N m⁻² yr⁻¹ (§123; exact closure, NLOST includes DON):**
  - Input: BNF 0.600 (scheme 3 at `bnf_asym` 0.6).
  - Losses: DIN overland 0.434 (0.4338), DIN drainage 4e-5, DON 0.058; NLOST 0.492 (0.4916).
  - **Net gain 0.108 = 18 % of input.** REF 0.127 (21 %). RI y1-300: 0.105 (17 %).
  - 90.5 % of the 86.3 g re-init N is still in the column at y300 (moved down into deeper ORGN); 9.5 % was lost (DON 6.0 %, DIN 3.5 %).
- **Scaling (RI/REF):** DIN overland **1.009** against organic N 1.225, i.e. flat (it tracks layer-0 AVLN). DON 1.34 scales but at a tiny rate (3.8e-4 yr⁻¹). No gaseous term exists in the code. → the scaling clause fails.
- **Drift:** §123 gives ORGN+AVLN drift of **0.41 %/100 yr** (REF 0.50). The 0.44 %/100 yr used in the report to Elchin is the §113/§114 drift metric (0.43-0.44). Either way it is under the 0.5 % drift gate, but that is **not sufficient** for item 1.
- **Why not a new loss (§124, Calibration-expert §123 review):**
  - Total export is already ~0.49 against a Kuparuk basin figure of ~0.048 (the figure is from a search abstract, unverified, basin-scale). The model is already ~10× that. **Do not add a stream-export loss** (DON or DIN).
  - First-order organic-N loss `k_on`: gain ≤ 5 % needs k_on 5.1e-4 yr⁻¹ (organic layers) → total export 0.570 = 11.9×; e-folding the excess in 300 yr needs 7.2e-3 → 33×. Not implemented.
  - A **gaseous (denitrification) loss** does not enter stream export, so the export comparison does not rule it out. It is **listed, not built**: it would need its own constraint (N₂ unmeasured), sized last and capped.
- **Input side (BNF + DIN-overland pair, §86/§124; existing arms, not re-run):** input 0.600 and DIN overland 0.434 are inflated together.
  - BNF 0.15 with the surface leak open: NPP −18 %, AVLN −69 %, gain 33 % of input (§85).
  - BNF 0.10-0.12 with fnloss cut (B1): NPP −3.5 to −5.7 %, gain 58-65 % of input.
  - Fit: gain/input = 0.18 + 0.023/input, so cutting the pair does not bring the gain share to 5 %. DIN overland would still fail scaling (RI/REF 1.009).
- **Verdict:** the BNF + DIN-overland pair does not meet both clauses without breaking NPP. Item 1 is **parked as structurally limited**, not resolved by a new term. This is the verdict reported to Elchin; he has not accepted it as a limit.
- Figure: `figures_hg_t2/hg_t2_fig227_toolik_nbudget.png`.

### Item 2 - soil C:N in the measured bands (parked, structurally limited for the active mineral)

- **Working wording:** soil C:N in the measured bands - organic L1-L3 in 36-79, mineral 19-23 (Koyama, top 5 cm of mineral; L5-L6 have no measured band).
- **RI at y300 (§125):** L1-L3 **67/68/70** (inside 36-79). L4-L6 (mineral, 0.25-0.55 m, inside the active layer) **178/180/94** (§131 gives 177.5/181/93), against 19-23. Still falling −7 to −8 %/100 yr but settling (fit asymptotes 167/171/83). REF 296/327/159 (§131: 296/328/158).
- **Cause (§129, 18 isolating arms):** the vegetation's N uptake from the rooted layers. Without `n_org_uptake` the L4 loss disappears but NPP −86 %. The thermal block is the only other large lever and reverts X3's thermal fit (ALD 0.66 → 0.75 m). No existing key stops the loss without breaking something.
- **Reach:** L4-L6 need about +565 g N for C:N 21 (6.6× the RI pulse); best existing combination reaches about 115-140 (§125).
- **D1 (§130) not built (§131):** an N-only return from frozen deep mineral N to L4 would meet the band by construction (servo on C:N 21), uses a donor the rooted soil does not receive, and raises DONLOST 0.054 → ~0.089 g/yr (0.136 with L4-L6) against the item 1 target. `n_don_sol` not to be scaled to hide that.
- **Verdict:** parked as structurally limited for L4-L6; organic L1-L3 pass.
- Figures: `hg_t2_fig228_l46_cn.png`, `hg_t2_fig230_isolating_arms.png`.

### Item 3 - organic AVLN in 2-24 µg/g (meets the pooled test only)

- **Working wording (§132):** organic AVLN inside 2-24 µg/g at Toolik CMT06 (record conversion: AVLN of L1-L3 / Σdz × bulk density).
- **RI baseline:** pooled 1.54 µg/g at y300 (REF 1.15); below 2 from y100 (§132). Paired control in §133: 1.48.
- **Candidate `n_avln_pool 1` + `n_sink_budget 2` (§133, 300 yr from the RI y300 restart, binR110):** pooled **2.41** (y51-100) and **2.42** (y1-300). T1-T8 all pass: NPP within ±0.6 %, DIN −2.2 %, closed, 0 safety-net/give-ups, off identity and 50+50 identical.
- **By layer (y1-300, control → candidate, µg/g):** L1 11.4 → **33.9** (above 24), L2 2.77 → **1.97** (below 2), L3 0.67 → **0.52** (83 % of the organic mass). The control has L1 and L2 inside the band; **the candidate has no organic layer inside 2-24.** The pooled pass is N redistributed into L1 (top 3 cm).
- **Verdict (§134):** meets the pooled test only; not resolved; **candidate carried, not adopted**. Adoption would need a per-layer criterion that has not been set.
- Figures: `hg_t2_fig231_organic_avln.png`, `hg_t2_fig232_item3_test.png`.

### Item 4 - uptake real and accounted for (resolved on the Dec 2 wording, local, not adopted)

- **Dec 2 wording (§136):** "Uptake is real and accounted for. The N budget closes without the safety net taking uptake from organic N, and with few or no integrator give-ups. The yearly uptake outputs should match the soil budget."
- **Result (RI y201-300, §135/§136):** budget closed (max 5e-5); **safety-net events 0**, **integrator give-ups 0**, NSTARVE give-ups/flags/debt 0. Mineral uptake **0.248 = implied 0.248** (to 2e-8), with NUPTAKEORG read as a subset of ST+LAB (ST+LAB 2.083 = mineral 0.248 + organic 1.835). The Dec 2 mismatch (3.4-3.6) came from adding ORG as an extra stream.
- **Backfill is not the safety net:** the 0.12 g N/yr backfill (6.6 % of ORG) is the designed NORG mode-3 path (mineral cut replaced from ORGN headroom ≤ φ_max·LON), booked in NUPTAKEORG and nextract_org. `conserveSafetyNetN` fired 0 times.
- **Recorded limitations (do not reopen item 4):** PFT split off the CMT06 targets (sedge 0.94 vs 1.76; deciduous 0.19 vs 0.041; forb 0.36 vs 0.089; total 0.90× of 2.325); graminoid organic share 0.98, above the 70-95 % sanity gate; the organic-uptake scheme has no published source and moves no C; net mineralisation 0.082 (below 0.2-1.0).
- Figure: `hg_t2_fig233_item4_uptake.png`.

### Item 5 - C and thermal side intact (met on the Dec 2 wording, scored y501-600)

- **Dec 2 wording (§137):** "The C and thermal side stays intact. That is G3 and G4, plus no large organic-N or ALD shift beyond what you've already accepted for gate 3. Score it after the pulse has settled, not during it."
- **y201-300 (§137): partly met** - G3/G4/ALD/T5 pass and settled (NPP +3.2 %, GPP +2.2 %, ALD +1.4 cm, T5 +0.02 K), but deep L4-L6 SOC −4.53 % at y300 and widening; organic N still moving down.
- **y501-600 (§138; 2 diagnostic runs, `N2_T_R138_RI` / `N2_T_R138_REF`, 300 yr from the y300 restarts, 0.050 core-h):**
  - NPP **+0.3 %**, GPP **+1.0 %** (G3 passes); G4 passes (vegetation before physics).
  - ALD 0.689 vs 0.698 m (**−0.9 cm**); T5 **−0.009 K**.
  - Organic-horizon N (L1-L3) **+11.7 %**, falling (−3.3 %/100 yr), under the **+14.7 %** Elchin accepted for gate 3 on Dec 1 (§99).
  - 0 safety-net events, give-ups and debt; N closed (max 5.5e-5).
- **Verdict:** met (resolved) on the Dec 2 wording, local, not adopted.
- **Caveat - added ±5 % deep L4-L6 SOC gate fails:** −3.85 % (y201-300), −5.24 %, −6.69 %, −7.89 % (y501-600), **−8.45 % at y600**; crosses −5 % in **year 334**; still widening (−1.19 ± 0.02 %/100 yr), no levelling. Both arms still accumulate deep C (REF faster). L4-L6 organic N **+65.9 %** (≈ +66 %), level since about y370 - outside the scope of the gate-3 acceptance. REF itself fails the gate85 drift gate on soil N in y301-600. The deep-SOC gate was added during the pass and is not in the Dec 2 wording, so it is kept as a caveat, not a reopening.
- Figures: `hg_t2_fig234_item5_c_thermal.png`, `hg_t2_fig235_item5_600yr.png`.

### Item 6 - restart chain (resolved on the branch with F1-F5)

- **Working wording:** chained runs (restart hand-over) reproduce a continuous run.
- **Evidence:** 2+1 bitwise (§104/§105); 50+50 exact with every compared variable identical, restart included, only the known day-index exception (§106, gate-3 + F1-F3 continuous, F1-F5 at the restart); RI 200 yr + 50+50 with F1-F5 and re-init carried, B = L (§111); continuous F1-F5 RI agrees with the chain (§113); RI with F1-F5 (binR116b) reproduces the §113 150+150 chain bit-for-bit (§116); RI from empty cwd identical, sidecars in the output dir (§117); item 3 candidate 50+50 vs 100 yr 60/60 identical, restart 70/70 arrays and sidecars identical (§133 T7).
- **Limit (documented §107):** F5 zeroes `rtdpgdd` only when the restored root-zone frozen-day count is ≥ 5 (season over). **A restart written mid-season or while the root zone is thawed is not covered.**
- **Not in production;** adoption of F1-F5 (+ `restart_debug_log`) as the restart set remains open (§106/§107).

### Item 7 - start state (parked with item 2)

- **Working wording:** a defensible start state (the CMT06/55 initsoln start is at C:N 84, not the measured bands).
- **State:** CMT06/55 still starts at **C:N 84 (84.2)** (initsoln 2206 vs initminec 175000; §70 provenance: initminec raised for the 5 m deep_carbon column, initsoln left unchanged).
- **Why parked (§127-§129, §131):** no start holds L4 in 19-23 for 300 yr in the record configuration (a start at 21 is above 23 by y223-314; after a long eq L4 drifts +26 %/300 yr). A tuned start is an initial-condition match, not a process fix, so item 7 follows item 2.
- **Preflight:** the read-only start-C:N check (`scripts/util/check_init_soil_cn.py`, `docs_src/PREFLIGHT_init_soil_cn.md`) is on the local branch `feat/init-cn-check` (4cac89a9). Proposed initsoln values are **not** applied. Elchin has required the start to be fixed before pan-Arctic runs.

## 4. Criticality (as reported to Elchin, Dec 8)

- **OK** to return to Hg with these items unresolved, **if** RI stays a local candidate and the N cycle is not treated as solved.
- **Not OK** to adopt RI, or to start pan-Arctic runs, on the strength of this pass.
- **Item 2 - most serious for the N cycle.** Active mineral C:N 178/180/94 vs 19-23; a large, persistent mineral-N mismatch that no existing switch fixes without an NPP or active-layer cost.
- **Item 7 - matters before pan-Arctic, not before Hg work at Toolik.** Tied to item 2.
- **Item 1 - moderate.** Slow buildup (gain 18 % of input; drift under 0.5 %/100 yr), not a collapse of C or the thermal state; but losses do not respond to added N.
- **Item 3 - least serious of the four.** Pooled organic AVLN ~1.5 µg/g on RI; NPP within a few percent of REF; the carbon side is not undermined.
- **Deep-SOC caveat (item 5)** - matters for long deep-carbon accounting, not for NPP or ALD.
- **For Hg:** year-boundary restarts are bitwise on the branch (incl. 50+50); mid-season restarts are not covered; none of it is in production.

## 5. Park list - and what must not be read as accepted

| parked item | parked as | what would reopen it |
|---|---|---|
| 1 | structurally limited under the stream-export constraint | a constrained, capped gaseous sink with its own observational bound; or a BNF + DIN-overland pair that meets both clauses at acceptable NPP; or a verified export figure |
| 2 (L4-L6) | structurally limited (rooted-layer veg uptake vs canopy litter to L1) | a process that supplies N to the rooted mineral (new physics), not a servo |
| 3 | candidate meets pooled test only | a per-layer criterion set by Elchin; a mechanism that lifts L3 |
| 5 caveat | deep L4-L6 SOC −8.45 % at y600, widening | an accepted deep-SOC tolerance or a longer run showing levelling |
| 6 limit | mid-season restart not covered; F1-F5 not adopted | a mid-season restart test; adoption decision |
| 7 | parked with item 2 | resolution of item 2; then fix initsoln before pan-Arctic |

**Not accepted by Elchin (do not cite as accepted):**
- The checklist itself (never locked).
- §131's "accepted limit carried" for L4-L6 C:N (296/328/158 REF, 177.5/181/93 RI). That wording is ours; **Elchin has not accepted it.** Record it as **parked**.
- "Structurally limited" for items 1 and 2 - our verdict, for Elchin to accept or not.
- The deep-SOC caveat, the item 3 candidate, F1-F5 as the restart set, and RI itself - none adopted.
- What *is* recorded as Elchin's: the +14.7 % organic-N acceptance for gate 3 (Dec 1, §99); keeping 66cfec02 as a bug fix (Nov 21); X3 fl0.03 as the CMT06 calibration (Nov 20); RI forward as a local candidate (Dec 8).

## 6. Branch, commits and figures

Branch `feat/n-ri-candidate`, local. **Nothing on this branch had been pushed before this wrap** (no fork tracking ref for it). Commits of this pass:

| § | commit | subject (short) |
|---|---|---|
| 123 | cec4007d | Toolik column N budget and loss paths (item 1) |
| 124 | fba2de59 | design note: organic-N first-order loss, BNF + DIN-overland pair |
| 125 | 3f88ac48 | item 2 soil C:N diagnosis |
| 126 | 4119fc74 | L4-L6 per-layer C:N in cold-start eq runs |
| 127 | f5c9ba57 | design check: mineral-only start (item 7) |
| 128 | 4b16c669 | attribution of first-mineral-layer N loss |
| 129 | 9eac0377 | isolating test, 18 arms; L4 holding correction |
| 130 | ec7740b1 | design note D1 (N return to rooted mineral) |
| 131 | 3f8cde7a | decision: item 2 parked; D1 not built |
| 132 | cad225a3 | item 3 diagnosis |
| 133 | a2286ddc | item 3 test, T1-T8 pass, not adopted |
| 134 | 11347dc5 | decision: item 3 meets pooled test only |
| 135 | 9b808b3a | item 4 diagnosis |
| 136 | bc812bee | decision: item 4 resolved on Dec 2 wording |
| 137 | 446cc38e | item 5 y201-300, partly met |
| 138 | 236a27cd | item 5 to y600; Dec 2 wording met; deep-SOC gate fails |
| 139 | (this commit) | wrap note |

Figures (already committed in this worktree under `docs_src/figures_hg_t2/`; no new figures or model output made for this note):
- Item 1: [fig227](../figures_hg_t2/hg_t2_fig227_toolik_nbudget.png)
- Item 2: [fig228](../figures_hg_t2/hg_t2_fig228_l46_cn.png), [fig230](../figures_hg_t2/hg_t2_fig230_isolating_arms.png); item 7: [fig229](../figures_hg_t2/hg_t2_fig229_coldstart_mineral_cn.png)
- Item 3: [fig231](../figures_hg_t2/hg_t2_fig231_organic_avln.png), [fig232](../figures_hg_t2/hg_t2_fig232_item3_test.png)
- Item 4: [fig233](../figures_hg_t2/hg_t2_fig233_item4_uptake.png)
- Item 5: [fig234](../figures_hg_t2/hg_t2_fig234_item5_c_thermal.png), [fig235](../figures_hg_t2/hg_t2_fig235_item5_600yr.png)

Details per section: `docs_src/nextract/regs123/sec123.md` … `regs138/sec138.md`.

## 7. Limits of this pass

- **One site.** Toolik CMT06 only. Second-site tests were inert or failed for reasons of site set-up (CMT05 uncalibrated, §116; HPC S21H no deep_carbon, §120; TVC S22 G2 fails, §122). No calibrated tussock/heath site exists in current runs (§119).
- **Local branch.** Nothing is in production; switches-off differs from production 29f26b5d only by 66cfec02 and the Hg tracer (§118).
- **Checklist not locked.** All verdicts are against a recommended, unlocked checklist; the full Dec 2 text is recorded for items 4 and 5 only.
- **Unverified constraint.** The 0.048 g N m⁻² yr⁻¹ export figure used for item 1 is from a search abstract, not opened, and is basin-scale.
- **Slow pools.** Deep L4-L6 SOC and soil N in both arms had not settled by y600.

## 8. Next

- Return to Hg branch development (Elchin, Dec 8). RI and the item 3 candidate stay default-off on `feat/n-ri-candidate`.
- Before any pan-Arctic run: item 7 / initsoln (preflight on `feat/init-cn-check`), item 2, and the F1-F5 adoption decision.
