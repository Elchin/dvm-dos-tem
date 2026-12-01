# PLAN_structuralN_s86: structural N options (section 86, item 2). Plan only: 0 core-h, no code, no runs

Built on `LITREV_structuralN_s86.md` (same folder; every source mark [F] / [A] / [S] is defined there).
Order follows the Calibration expert: DON first, MBN second. All new keys are `model_settings.*`, default off, bit-identical when off.
Reference state (section 86 item 3, mode-1 rebuild, eq years 901-1000, BNF 0.6 as written): NINPUT 0.600, NLOST 0.480, gain 0.120 g N m-2 yr-1, gain/NINPUT 0.200, ORGN 2313 g N m-2 (slope +0.119 g N yr-1, +0.514 %/100 yr), soil C (SHLWC + DEEPC + MINEC) 118538 g C m-2 (slope -24.0 g C yr-1, -2.02 %/100 yr), net min L1-5 output 0.116 (net_raw 0.056) vs target 0.42. Gate FAIL (soil C and soil N); closure closed.

## Facts that shape the plan (all numbers computed this session)

1. Closing the soil-N gate alone is cheap: ORGN drift is 0.514 %/100 yr against a limit of 0.5, so an extra ORGN loss of only about 0.003 g N m-2 yr-1 (3 % of the gain) passes the N gate, if nothing feeds back. Removing the whole gain (0.12) gives gain/NINPUT about 0. Neither touches the C gate (-2.02 vs 0.5) or net min.
2. The observed export (Kuparuk basin 0.048 g N m-2 yr-1 [S]) is below the closure size (0.12) and far below the section 32.5 sizes (0.17-0.24).
3. The model's AVLN leaching (0.48) is about 10 times the observed export (LITREV section 3, take-away 1).
4. Mode 1 post (0.116) is above net_raw (0.056) because the limiter cuts immobilisation: **more AVLN would relax the limiter and move the scored output toward net_raw (lower)**. Anything that raises AVLN (e.g. less AVLN leaching) is expected to lower the scored net min, not raise it. (Hypothesis, to be tested.)

## Item A. DON / DOC loss

### A0. Calibrate the existing `n_don_leach` / `n_don_sol` (no new code)
- Equation (already in `Soil_Bgc::donLayers`, WORK_NOTES 32.3): `DON = sol * (SUM ORGN fdz)/(SUM liq fdz) * qdrain + sol * ORGN_0/liq_0 * qover`, subtracted from ORGN only.
- Keys: `n_don_leach = 1`, `n_don_sol` (existing). Default off.
- Targets: (i) T_obs = 0.048 g N m-2 yr-1 DONLOST (observed basin value, an upper bound for a hillslope-free comparison); (ii) T_close = 0.12 (the gain).
- Tests: 20-yr probes to bracket `sol` (DONLOST is roughly proportional to sol, the 32.5 table ratios are 11 (Toolik, sol 0.015) and 9.7 (sol 0.025), but ORGN here is 2313 so the ratio must be measured); then 300-yr eq continuations from a copy of the R86 mode-1 eq restart for each target, mode 1, BNF 0.6, scored under the locked rule with the gate and closure block.
- Expected effect (arithmetic, no feedback; hypotheses):
  - ORGN drift: 0.119 -> 0.071 g N yr-1 at T_obs (0.30 %/100 yr, N gate passes); -> about 0 at T_close.
  - gain/NINPUT: 0.200 -> 0.118 (T_obs) -> about 0 (T_close).
  - net min: no first-order change (AVLN untouched). Risk of an NPP and net-min decline at the larger sizes, as in 32.5 (NPP 60.7 -> 54.3 at DONLOST 0.24).
  - soil C gate: no change (C not removed). SOM C:N rises slowly.
  - 0.42 gap: unchanged.
- Cost: no code; 3 probes x 0.001 + 2 arms x 0.018 core-h (300 yr x 0.21 s) = **about 0.04 core-h**.

### A1. DOC counterpart of the DON loss (new code, about 50 lines)
Two designs, because the literature gives two different C:N and the model has two different places C can come from:

- **A1a, DOM C:N and SOM-pool removal** (`n_doc_leach` 0/1, `n_doc_cn` > 0 mass C:N of the lost DOM, default 0 = off): `DOC_l = DON_l * n_doc_cn`, removed from the layer's SOM C pools in proportion to their C, so the C closes by construction (soi2l.doclost style booking). Values: 12 (ORCHIDEE default, [F]) vs 27-45 mass (arctic, molar 32-57 [S] times 12/14).
  - Expected: soil C drift becomes more negative: at T_close and mass C:N 27, DOC = 3.2 g C m-2 yr-1 = -0.27 points of %/100 yr (-2.02 -> -2.29); at T_obs about -0.12 points. The C gate gets worse, not better. (Arithmetic from soil C 118538, slope -24.0.)
- **A1b, tie to the existing Hg DOC step 2** (E1 partition; C taken from the decomposition, SOM pools untouched): `DON_l = DOCLOST_l / n_doc_cn`. Needs `hg_t2`, `hg_t2_diss`, `hg_transport`, `hg_t2_doc`, `hg_doc_c_loss` all on (dependency on the Hg tracer is a design cost); the C side is already coded and closes through RHSOM / NEP. Expected: soil C gate unchanged (pools untouched), DON size set by the Hg DOC calibration (DOCLOST magnitude UNVERIFIED, must be read first). This is the cleanest "derive DON from DOC if it exists" but couples N to Hg switches.
- Tests (both): off == identity (bit-identical, cmp over the usual variable groups); C and N closure with the new flux (residual |mean| <= 1e-4, max <= 1e-3 g m-2 yr-1); unit tests for the helper (zero cases, linearity, positivity, partial layers) as for `donLayers` (5 cases).
- Cost: about 50 lines + 5 unit tests, compile about 15 s, tests about 0.002 core-h; arms as in A0 (0.018 each).

### A2. Reshape the loss mix: part of AVLN leaching replaced by DON (decision for Elchin)
- Observation-driven (LITREV take-aways 1-2): the model loses 0.48 inorganic vs about 0.05 observed (mostly organic). Option: lower `fnloss` (AVLN leaching fraction) while adding DON up to the closure size. This changes the equilibrium AVLN, immobilisation and NPP (section 32.6, 31.4), and it is expected to move the scored mode-1 net min toward net_raw (fact 4). This is a calibration-scale change, not a bug fix. Do not run without Elchin's decision. Cost: arms as A0, one per (fnloss, sol) pair, 0.018 each.

## Item B. Microbial biomass N (MBN)

### B0. Phase 0 (reading, 0 core-h)
Locate where `bageq::split` / `getNetmin` book the immobilised N (which SOM pool receives it) and how `deltan` / `deltastate` treat ORGN, AVLN, so that the MBN pool is a re-routing and not an addition (nothing created or destroyed). Not re-read in this session.

### B1. N-only microbial biomass pool (`n_mbn` 0/1, default 0)
- State per layer l: MBN_l (g N m-2), new restart variable (item 1 lesson: it must be in the restart writer and reader, and tested with an in-process vs restart identity run, because a missing restart state caused the section 83 divergence).
- Equations (daily or monthly, as the existing N step):
  - feed: `F_l = f_imm * I_l`, I_l = gross immobilisation of the layer (`bageq` IMMOB split, thaw-limited by the existing limiter in mode 1), f_imm in (0, 1] (default 1);
  - turnover: `T_l = MBN_l / tau_mb(T, theta)`, tau_mb with Q10 and the existing moisture scalar; split `T_l = T_l f_av -> AVLN` and `T_l (1 - f_av) -> ORGN` (necromass); `n_mbn_fav` in [0, 1];
  - thaw lysis: on layers whose frozen fraction falls from > thr to < thr, `L_l = n_mbn_lys * MBN_l`, split with `n_mbn_lysav` (share to AVLN, rest to ORGN);
  - biomass size bound: `MBN_l <= MBC_ref_l / n_mbn_cn`, n_mbn_cn in 6-12 (mass), C reference = fixed fraction of layer SOC (to be chosen; the N-only pool carries no C, so the bound replaces the C:N spill rule of MIMICS-CN);
  - balance: dMBN_l = F_l - T_l - L_l; S in the closure test gets + SUM MBN.
- Keys: `n_mbn`, `n_mbn_cn` (6-12), `n_mbn_tau`, `n_mbn_fav`, `n_mbn_lys` (0-0.5), `n_mbn_lysav`. Values to choose from LITREV section 5: lysis 0.43 of MBC in days (Larsen [F]) but N released "sequestered by survivors or plants" (so a small `n_mbn_lysav`, e.g. 0-0.3, a calibration value, not a measured one); biomass C:N: tundra uncorrected 15-21 [F, my division], global 7-8.6 [S], MIMICS-CN 6-10 [F].
- Tests: off identity; N closure with S + MBN (|mean res| <= 1e-4); mass test of the routing (what leaves AVLN as immobilisation equals F_l + the unchanged remainder); restart identity (in-process vs restart-sp identical with the new state); unit tests for the helper; seasonal test: MBN rises under snow and drops at thaw.
- Expected effect (hypotheses, from the literature):
  - net min annual: unchanged at a steady state (what goes into biomass leaves again); seasonal timing shifts (less net in the immobilisation months, a thaw-month AVLN pulse of size `n_mbn_lysav * n_mbn_lys * MBN`). The field data (Edwards, Larsen, Buckeridge) do not show a large available-N pulse, so `n_mbn_lysav` should be small.
  - ORGN drift: none to first order (necromass returns to ORGN); the pool itself equilibrates in days to about 100 d (Edwards, cited).
  - soil C gate: none (N only).
  - 0.42 annual gap: not closed (agrees with the expert).
- Cost: about 150 lines (Soil_Bgc, restart read / write, outputs), 8 unit tests; compile 20 s; tests about 0.005 core-h; arms 300-yr continuations 0.018 each x 3 = 0.054. About **0.06-0.07 core-h**.

## The Calibration-expert guidance, weighed against the literature
1. "Mode-1 rebuild base is as-written BNF 0.6; 0.15 is a sensitivity arm only." Agree and done that way (item 3).
2. "DON first, MBN second." Agree. Reason in addition to the expert's: DON needs no new code (A0). But neither moves the annual 0.42 gap, and DON of closing size exceeds observed export (0.12 vs 0.048 [S]).
3. "DON_loss = f_sol * ORGN * q_out / water". Already the coded form (`donLayers`). The remaining question is the size and what is lost with it.
4. "or derived from DOC if it exists, with matching DOC so C closes." DOC exists only in the Hg tracer, as a partition of the decomposition (SOM pools untouched, no N side). Deriving DON from it is possible (A1b) but couples to five Hg switches. "So C closes": the C budget closes in A1a by construction and in A1b through RHSOM / NEP; whether the soil C gate is affected depends on the design (A1a worsens it by about 0.1-0.3 points of %/100 yr; A1b does not). ORCHIDEE does exactly DON = DOC / C:N, but with C:N 12, while the arctic measurements I found give 32-57 molar.
5. "MBN: one N-only pool, fixed C:N 6-12, fed by gross immobilisation, turnover, necromass / AVLN split, lysis fraction at thaw." Consistent with MIMICS-CN (fixed C:N 6/10) and Schimel & Weintraub (death split). Caveats from the field papers: the tundra CFE C:N is 15-21 (uncorrected), and the lysis N is mostly re-sequestered, so the AVLN share of lysis must be small. "MBN mainly shifts timing": agree; the literature adds that MBN seasonality is muted vs MBC.
6. "Restart candidate: prvfoliagemx or other phenology memory not restored." Not in the code. The state that was missing in X3-written restarts is the BNF previous-year memory (`bnf_*`); phenology memory is restored (item 1, section 86).

## Order and total cost if Elchin approves
A0 (0.04 core-h, no code) -> decide sizes -> A1a or A1b (0.02-0.04 incl. arms) -> B1 (0.06-0.07) -> one full 1000-yr mode-1 rebuild of the chosen set (0.064 core-h as measured in item 3). Total about 0.2 core-h. None of these is expected to close the annual 0.42 gap; they address (a) the soil N gate and the loss form, (b) seasonality.
