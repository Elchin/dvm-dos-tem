# HPC Ro recalibration proposal and TVC long-run outcome (2026-12-16, items 3 and 4)

Branch `feat/hg-on-prod`. Notes and scripts only. **No parameter, config or default is changed.** Every candidate ran on a COPY of the
caseset (`cs/sites_hpc_*`) or as a model-setting override of the run; `parameters/` and `config/` in the repo are untouched.

## 1. HPC organic-layer Hg:C (Ro): proposal

**Problem.** After the move to `thermal_solver 1`, HPC Ro (organic-layer Hg:C, 2005-24) is **0.2505** (HPX), below the band 0.29-0.41. It was 0.300 under
the legacy solver (HPA, ALD 0.787 m), and 0.286 with HPS. The other 8 scored bands hold (HPX 8/9, MeHg primaries 7/7). The band comes from the Toolik
organic-horizon Hg:C (T1c); applying it to the HPC case (CMT01 block, boreal black spruce) was already an extension.

**What was tried (HPC only: caseset copy + 100-year Hg-off re-spin of the HPC state in 5 x 20-yr segments, then the full T3K set; Hg-key
candidates ran on the HPX caseset).** Raw table: `hg_on_prod/data/hpc_cands.json`, figure below.

| cand | change | HPC Ro | TVC Ro | HPC Rm | HPC export | HPC %MeHg | R-score | MeHg primaries |
|---|---|---|---|---|---|---|---|---|
| HPX | none (baseline) | 0.2505 | 0.391 | 1.550 | 0.767 | 0.119 | 8/9 | 7/7 |
| HC1 | HPC nfactor(s) 0.37 -> 0.60 | 0.2273 | 0.391 | 1.409 | 0.723 | 0.063 | 8/9 | 6/7 |
| HC2 | HPC nfactor(s) 0.37 -> 0.30 | 0.2373 | 0.391 | 1.577 | 0.806 | 0.167 | 8/9 | 5/7 |
| **HC3** | **HPC org_drain_rate 0.266 -> 0.15** | **0.2663** | 0.391 | 1.543 | 0.752 | 0.098 | 8/9 | **7/7** |
| HC4 | HPC kdcsoma, kdcsompr x1.5 | 0.2423 | 0.391 | 1.547 | 0.770 | 0.110 | 8/9 | 7/7 |
| HC5 | HPC kdcrawc x1.5 | 0.2532 | 0.391 | 1.540 | 0.771 | 0.099 | 8/9 | 7/7 |
| HC6 | HPC org_drain_rate 0.08 | 0.2307 | 0.391 | 1.476 | 0.706 | 0.114 | 8/9 | 7/7 |
| HC7 | HPC org_drain_rate 0.04 | 0.2343 | 0.391 | 1.469 | 0.648 | 0.092 | 8/9 | 7/7 |
| HK1 / HK2 | Hg: humic Kd split, +0.3 / +0.6 log10 | 0.2496 / 0.2497 | 0.389 / 0.388 | 1.55 | 0.77 / 0.76 | 0.119 | 8/9 | 7/7 |
| HK3 | HC3 + Kd split +0.6 | 0.2652 | 0.388 | 1.541 | 0.746 | 0.098 | 8/9 | 7/7 |
| HK4-HK6 | Hg: hg_t2_log_kd_org 3.296 -> 3.40 / 3.50 / 3.60 | 0.2498 / 0.2493 / 0.2488 | 0.389 / 0.387 / 0.385 | 1.55 | 0.76 / 0.75 / 0.74 | 0.119 | 8/9 | 7/7 |
| HK7 / HK8 | Hg: hg_f_conn 0.582 -> 0.45 / 0.30 | 0.2509 / 0.2514 | 0.391 | 1.59 / 1.63 | 0.59 / **0.40** | 0.118 | 8/9 | 7/7 |

(HC3b was an identical re-run of HC3 after an interrupted launch; same numbers. Exports are in the 0.2-2.3 band as a ratio, so HK8's 0.40 is
still in band. The TVC columns are unchanged for HC rows because they only touch the HPC case.)

![HPC Ro and TVC long run](hg_on_prod/figs/hp_fig10_hpc_ro_tvc_long.png)

**Findings.**
1. **Ro does not respond to the Hg-side levers.** Organic Kd (+0.3 log10 units), a humic Kd split, and the flow-path share (f_conn 0.58 -> 0.30) move HPC
   Ro by at most +0.001, with the largest f_conn effect only on export. Ro is set by the carbon the Hg sits in and by deposition, not by sorption or export.
2. **Carbon / thermal levers on the HPC case move Ro by -0.02 to +0.016.** The best single change is slowing organic-layer drainage
   (org_drain_rate 0.15, HC3): Ro 0.266 with 8/9 and 7/7 kept. Going further (0.08, 0.04) lowers Ro again. Raising the spun-up thaw depth does
   not raise Ro either (HC6/HC7 re-spin ALD 0.30-0.31 m vs 0.26 m for HC3).
3. **No tested single or paired change reaches 0.29.** The legacy-solver 0.300 came with an ALD of 0.79 m; under thermal_solver 1 the HPC thaw depth is
   0.42 m, and none of these levers restores it.

**Proposal (for Elchin's decision; nothing applied):**
- **Option A, recommended: keep HPX as is and set the HPC Ro target on its own evidence.** The 0.29-0.41 band is the Toolik
  organic-horizon band; HPC is a different soil (boreal, thin organic layer 0.28 m). Until a boreal organic-horizon Hg:C data set is chosen (I have
  not pulled one, so no number is proposed), score HPC Ro as report-only with 0.25 recorded. This changes no model value.
- **Option B: apply HC3** (HPC CMT01 org_drain_rate 0.266 -> 0.15, a model setting in the HPC case). It gives HPC Ro 0.266 (9% below the band floor), all other bands
  and 7/7 unchanged, but it is a hydrology change with no independent evidence yet, and it still misses the band.
- **Option C: restore the HPC thaw depth** (ALD ~0.8 m) through its thermal block, so Ro follows the legacy value. That is a thermal recalibration of CMT01 and should be
  done as its own parameter branch with permafrost / ALD targets, like the CMT06 snow branch. I did not start it.

I do not recommend any Hg parameter change for this: the Hg keys have no leverage on Ro.

## 2. TVC: continuation past 800 years (item 4)

**Run.** `respin/TVC_Warming_nfeed_c3`: the TVC state continued in 20-year segments on the 1950-69 forcing (Hg off), from model year 800 to **5,800**
(250 segments, ~3 h). Segments are 20 years because 100-year segments changed the forcing regime and were aborted.

| model year | soil C | organic C | organic thickness (m) | ALD (m) | soil C drift per century |
|---|---|---|---|---|---|
| 820 (state scored as HPX) | 63,669 | 13,001 | 0.324 | 0.343 | |
| 1,620 | 67,745 | 15,166 | 0.361 | 0.346 | 0.80 % |
| 2,820 | 73,180 | 18,497 | 0.414 | 0.340 | 0.6 % |
| 4,960 (scored as TVCL) | 79,660 | 22,773 | 0.479 | 0.338 | 0.37 % (4,500-5,800 mean) |
| 5,800 (end) | 81,722 | 24,589 | 0.505 | 0.342 | 0.31 % |

**Outcome: it did not converge.** Mean drift was 0.77 % / century (820-1,500), 0.72 (1,500-2,500), 0.42 (2,500-3,500), 0.38 (3,500-4,500) and
0.37 (4,500-5,800). It never reached the 0.1 % / century target; organic C grew by 89 % and organic thickness from 0.32 to 0.51 m. At ~0.3-0.4 % per
century this needs several thousand more years, so I stopped at the cap (5,800 yr) and report the trend.

**Rescore at the late state (TVCL: the restart of segment 208, model year 4,960 of the continuation; the user's note says ~5,200, which is the same stretch
of the chain, but the segment actually used is seg208).** HPC is unchanged (same HPC restart).

| | HPX (year 800 state) | TVCL (year 4,960 state) | band |
|---|---|---|---|
| R-score | 8/9 | **7/9** | |
| MeHg primaries | 7/7 | **5/7** | |
| TVC Ro | 0.391 | **0.447 (x)** | 0.29-0.41 |
| TVC JJAS %MeHg | 0.605 | **0.538 (x)** | 0.56-0.84 |
| TVC / HPC %MeHg ratio | 5.11 | **4.54 (x)** | 4.67-10.5 |
| TVC Rm / export / HgDOC | 1.403 / 0.811 / 0.259 | 1.501 / 0.782 / 0.255 | in band, in band, in band |
| TVC ALD, 2005-24 (m) | 0.471 | 0.408 | |
| TVC active-layer Hg (mg/m2), 2005-24 | 11.25 | 7.43 | |

**Why the scores fall (from the numbers above; the causal chain is my inference, not isolated by a separate experiment):**
1. The T3K bands were fitted on the year-800 state, which is still accumulating organic matter. Left to run on, the organic horizon thickens by about 50 %
   (0.32 -> 0.48 m at the scored state) and holds 75 % more carbon.
2. A thicker organic horizon insulates the mineral soil more, so the thaw depth gets shallower (ALD 0.47 -> 0.41 m in the Hg-run years, and 0.36 -> 0.31 m in the first
   years) and the active-layer Hg pool drops by a third (11.2 -> 7.4 mg/m2).
3. Ro, the Hg:C of the organic layers, rises from 0.391 to 0.447 (above the 0.41 ceiling), probably because the added organic matter carries
   Hg in proportion to deposition and Kd, and the soil Kd is unchanged (inference; the organic Hg and C pools were not split out).
4. JJAS %MeHg falls to 0.538 because the methylation pool (thawed, active Hg) is smaller. The HPC case is unchanged, so the TVC/HPC ratio falls to 4.54, just
   below the 4.67 floor.
5. The terms that depend on the dissolved path (Rm, export, Hg:DOC, May-Jun share) stay in band, so this is a state dependence of Ro and the MeHg share, not a failure of the fit.

**Consequence.** There is no settled TVC state to rescore on this time scale, and the bands are state-dependent: the current scoring state (800 yr) is
a convention, not an equilibrium. Options: (a) keep the 800-yr state and say so in the T3K bands (recommended; the HPX state is the reference everything else was fit on); (b) refit TVC
(mainly log_kd and k_meth_proxy) at one chosen late state, which would move the Toolik and HPC fits as well, so it should be done jointly. I did not refit anything.

## 3. Files

- `hg_on_prod/src/`: `hk_cand.sh` (Hg-key candidates, merged into the T3K bundle), `tvc_late.sh` (rescore at the late TVC state), `hpc_table.py`, `figs_ro.py`
  (plus `hpc_cand.sh` / `mkcs_hpc.py` from the previous commit).
- `hg_on_prod/data/`: `hpc_cands.json`, `score9_TVCL.txt`, `mehg7_TVCL.txt`.
- Figure: `hg_on_prod/figs/hp_fig10_hpc_ro_tvc_long.png`.
