# PLAN B2a warm start from the gate-3 reference end state (section 100 item 3) — plan only, nothing implemented

**Status.** Plan text. One read-only python call on the VM for the numbers (b2a100.py, 0.27 s booked, 0.0001 core-h). [CE] = Calibration-expert, PROVISIONAL.

## 1. Reference state
- Warm start from a **copy** of the gate-3 CK end state: N2_T_R98_G_G3T/output/restart-eq.nc (yr 300 of gate 3 after the 2000-yr CK eq), with its NSTARVE sidecar; continuation with TEM_EQ_FROM_RESTART=1, gate 3 on (carry reference, PREREG §13).
- B2a band as in sections 94/95: top mineral layer (0.25 m) to max ALD (last 100 yr) + 0.5 m. In G3T, max ALD = 0.75 m, so the band is 0.25-1.25 m (L4-L10).
- Increment per band layer: dN_i = max(0, C_i / target - ORGN_i), added to ORGN only (no C, no AVLN). The same script reproduces the §94 CK numbers exactly (985 at 21).

## 2. Recomputed increments (g N m-2)

| target C:N | CK end state (§94) | **G3T end state** | active (top < 0.75 m) | permafrost (top >= 0.75 m) | top 0.5 m (L4-L6, rooted) |
|---|---|---|---|---|---|
| 18.9 | 1151 | **1191** | 935 | 256 | 710 |
| 21 (headline) | 985 | **1020** | 814 | 205 | 633 |
| 22.5 | 886 | **917** | 742 | 175 | 587 |
| 24.6 | 767 | **794** | 655 | 139 | 533 |

G3T band layers: L4 C:N 312, L5 355, L6 167 (C 5806 / 4790 / 3864 g C m-2), L7 39, L8 38 (active), L9-L10 38 (permafrost). Gate 3 raises the increments by 3-4 % over CK (more C in L4-L7).

## 3. Stranding assessment
- **Permafrost part (L9-L10, 139-256 g N): stranded.** These layers never thaw in G3T (ALD 60-75 cm), and §100 item 1 shows never-thawed layers are frozen in place exactly (dC = dN = 0 over 300 yr with option (i)). The added N would sit there unused and inflate the column N. Recommend an **active-only band variant** (b2_band 2: top mineral .. max ALD) as the headline arm: +814 at 21.
- **Rooted L4-L6 (533-710 g N, 60-62 % of the total): pulse risk.** C:N 167-355 there is set by organic N uptake (§95). n_org_uptake 1 takes ORGN directly, so +633 g N at 21 is an immediate uptake source: expect an NPP pulse (G3 ±10 % vs the gate-3 CK may fail early) and a large AVLN/leaching rise. Pre-registered stranding flag [CE]: active-layer mineral AVLN and organic-band AVLN each <= 2x the gate-3 CK (window means); per-layer C:N drift <= reference drift.
- **L7-L8 (C:N 38-39): +181 g N at 21**, the least disruptive part (already near target).
- Scale: the CK net N gain is ~0.1 g N m-2 yr-1, so +814 to +1020 g N is ~10^4 yr of gain; the warm start is a structural reset, not a perturbation. Arms should be judged on drift and pulse decay, not on the year-1 jump.

## 4. Switch design (unchanged from PLAN_B2_warmstart_s95 §2, plus one key)
- n_b2_warm 0/1/2 (default 0, bit-identical), cn_min_target 10-40 (FATAL outside), b2_depth_below_ald 0.5, **b2_band 1 = to max ALD + 0.5 m (default, §94 definition) / 2 = active only (to max ALD)**; applied once after the restart is read; written to output/b2_warm_record.json; double-application guard (b2_applied attribute; FATAL unless b2_allow_reapply 1).

## 5. Test design
1. Unit: parse cases (incl. b2_band, target range); dN >= 0 and only band layers change; column N rises by exactly sum(dN); guard FATAL; record content.
2. Bit identity, switch off: 10-yr gate-3 continuation from the G3T copy vs a binR100 run (all .nc variables, restart skipped).
3. Note from §100 item 2: a 50+50 restart chain is not bitwise even without any new switch (ALD oscillates 60/75 cm and the leg-2 phase differs), so B2 runs must be compared with a **continuous reference from the same G3T copy**, not with a later window of G3T.
4. Runs: reference R = gate-3 continuation from the G3T copy, 300 yr; arms 21 (b2_band 2, headline), 21 (b2_band 1), 18.9 / 22.5 / 24.6 (b2_band 2). Scoring per PREREG §8 vs R, plus the stranding flags and pulse decay time (yrs to NPP within 10 % of R).

## 6. Cost (estimates, core-h)
- Code + tests + bit identity: ~0.03.
- R + 5 arms x 300 yr (~70 s each): ~0.12; minimal (R + 21/band 2 only): ~0.04.
- Analysis: ~0.003.
- Total: ~0.15 full, ~0.07 minimal.

## 7. Decisions needed
1. Band: active-only (b2_band 2) as headline, or the §94 band to max ALD + 0.5 m?
2. Arms: full set (0.15) or minimal (0.07)?
3. NPP gate during the pulse: judge G3 on yrs 201-300 only (as §8), with the pulse reported separately?
