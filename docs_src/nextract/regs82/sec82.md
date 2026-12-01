# §82 WINTERN plan, X3EQSP, F1SPIN (Elchin approved, widget t300s2492; local only, nothing adopted)

**Approval noted:** Elchin said to KEEP the `TEM_EQ_FROM_RESTART` default-off driver switch in `src/TEM.cpp` (added in §81, binR81). It stays in the tree and in this commit's baseline; no change made to it in §82 (F1SPIN used it).

## Core-h by item (ledger lines in `data/ledger82_lines.txt`)
| item | used | cap | note |
|---|---|---|---|
| WINTERN plan | 0.0006 | 0 (no code, no runs) | analysis of existing output only (`an82trap.py`, `an82win.py`, 2 header inspections), 2.0 s booked as `N2_T_R82_W_*`: a disclosed overrun of the nominal 0 |
| X3EQSP | 0.0178 | 0.02 | pr100 + eq30 from scratch complete; sp200 run timed out (slip) |
| F1SPIN | 0.0186 | 0.02 | +310 yr eq complete |

Proposal: `PROPOSAL_winter_nmin_s82.md` (this directory): trap check, design with the Calibration-expert guidance, tests, core-h, constraint-data inventory and the `rhmoistfrozen` bracket (fig161). Figures: fig160 (F1SPIN), fig161 (WINTERN).

## X3EQSP: union build (binR81, no env switch) vs X3's own stage-1 files (X3 config_record original_config, params copy, inputs = §81 toolik06 copy; X3 tree read only)
Stage-1 command of X3: `-p 100 -e 1000 -s 200` (333.5 s with the 45-variable spec). Full chain on the union with the lean spec is not affordable under 0.02 core-h: measured rates pr+eq 0.178 s/yr (130 yr in 23.18 s), sp 0.237 s/yr (168.7 of 200 yr done in 40 s from the daily-CSV row count), so the whole chain is pr100 + eq1000 + sp200 = about 244 s = 0.068 core-h. Done within the cap:
| test | result |
|---|---|
| pr100 from scratch: `restart-pr.nc` vs X3's | **63 / 63 common variables bit-identical**; the union adds 6 new restart variables (bnf_have_prev, bnf_prev_et, bnf_prev_npp, bnf_prev_pft_npp, magic_puddle, puddle_ice) that bin_v4 does not have |
| eq years 1-30 (continuing the same process): yearly AVLN, DEADN, GPP, NETNMIN, NINPUT, NLOST, NPP, ORGN, VEGNTOT vs X3's eq output years 1-30 | **9 / 9 variables bit-identical, max abs diff 0** |
| sp200 from a copy of X3's end-of-eq restart vs X3's `restart-sp.nc` | **NOT tested**: the run (timeout 40 s) was killed at year ~169 of 200 (the restart-sp.nc left in that dir is only the pre-allocated file with fill values, 2/63 variables equal: not a result) |
| eq years 31-1000, end-of-eq restart | not run (cost 970 yr x 0.18 s = 0.048 core-h) |
Cost to finish: sp200 from X3's eq restart copy about 47.4 s = **0.013 core-h** (needs a timeout of at least 55 s; fits a new cap, not this one: 0.0022 left); eq 31-1000 about 0.048; whole chain about 0.068.
**Slip:** I set the sp timeout to 40 s from a wrong sp rate (0.175 s/yr, obtained by subtracting an assumed tr time from the combined B6 sp200 + tr106 = 58 s timing); the real rate is 0.237 s/yr, so the sp200 test was lost and its 0.0111 core-h spent without a result.

## F1SPIN: F1 A eq +310 yr from a COPY of the §81 extended restart (`N2_T_R81_S_FA` restart-eq.nc, md5 53232ed2...), binR81 with `TEM_EQ_FROM_RESTART=1`, `-e 310`, 66.4 s
Chain = original eq 1000 + §81 500 + §82 310 = eq year 1810. Join at 1500 is continuous (MINEC step -12.73 -> -11.97 gC m-2 yr-1; ORGN jump 1.0e-4 relative; AVLN jump -5.2 % on a tiny pool, noise). Drift = OLS slope x 100 / mean, %/100 yr.
| window | MINEC | total soil C | total soil N (signed) | L1 | L2 C <= 0.5 | L2 N <= 0.5 |
|---|---|---|---|---|---|---|
| eq yr 901-1000 | 2.231 | 2.038 | +0.497 | pass | fail | pass |
| eq yr 1401-1500 | 0.934 | 0.855 | +0.548 | pass | fail | fail |
| eq yr 1501-1600 | 0.782 | 0.716 | +0.547 | pass | fail | fail |
| eq yr 1601-1700 | 0.665 | 0.606 | +0.536 | pass | fail | fail |
| eq yr 1701-1800 | 0.548 | 0.504 | +0.546 | pass | fail | fail |
| eq yr 1711-1810 | 0.541 | 0.497 | +0.545 | pass | pass | fail |

Blocks (soil C, %/100 yr, from yr 901): [-2.038, -1.696, -1.444, -1.192, -1.014, -0.855, -0.716, -0.606, -0.504]; soil N: [0.497, 0.522, 0.528, 0.542, 0.547, 0.548, 0.547, 0.536, 0.546].
* **Soil C: the L2 pass is confirmed but marginal.** Last 100 yr (1711-1810): 0.497 passes by 0.003; the aligned block 1701-1800 is 0.504 (fails by 0.004). The C drift is still falling about 0.1 per 100 yr, so a few tens of years more make it unambiguous (not run). Exponential fit predicted about +310 yr (§81): confirmed.
* **Soil N does not converge: +0.545 %/100 yr** (ORGN +0.545, flat since yr ~1400: 0.548, 0.547, 0.536, 0.546). It is a steady accumulation, not a decaying transient: the gate fails on N, and more eq years do not fix it. Total ORGN is accumulating at a constant relative rate, consistent with N input (BNF/deposition) exceeding N loss in this state (not diagnosed); a needs-a-look item (the layer count is stable, L1 passes).
* MINEC alone: 0.541 (still above 0.5).
* The L2 gate as written (soil C and soil N both <= 0.5) therefore fails at 1810 yr because of N, not C.

## Files / commit
Scripts: `regs82/src/` (ledgerR82.py, prepT82.py, prepX3S.py, runX3S.sh, runF1S.sh, an82x.py (crashed on int restart variables), an82xb.py (used), an82f.py, an82trap.py, an82win.py, bkW.sh, figR82.py), data `regs82/data/*.json`. `an82win.json` field `all_bag_layers_above_ALD_every_year` is a bug (always 0.0, the test compared all layers); the statement that L1-5 is above ALD in every year is from `layer_top_z_m` (L1-5 bottom 0.33 m) and ALD min 0.51 m.

## Slips
1. X3EQSP sp timeout too short (above): sp200 test lost, 0.0111 core-h spent.
2. `an82x.py` crashed on int32 restart variables (fixed in `an82xb.py`, 0.3 s).
3. WINTERN analysis booked 0.0006 core-h against a nominal 0.
4. `an82win.json` has the invalid field named above.
5. No other slips; all transfers via `vm.sh` heredocs (the figures via base64 chunks).
