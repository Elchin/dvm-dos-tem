# Section 90: default-off N transport switches T1 (AVLN percolation), T2 (pooled organic-horizon limiter), T4 (fnloss split); permanent control reference; AVLN band approved (local, not adopted)

Request (Elchin, widget t312s2586, Dec 1 2026 4:59 PM ET; Calibration-expert design input relayed 5:00 PM ET, treated as PROVISIONAL): (a) prototype T1 and T2 as default-off switches, bit-identical when off, with unit tests and an off-vs-baseline bit-identity regression check, no scored runs; (b) T4: fnloss split into overland and drainage factors, defaults equal (1.0), bit-identical, with tests; (c) record the 2000-yr no-change control as the permanent same-stage reference; (d) AVLN band on organic layers excluding layer 0 APPROVED, marked in the PREREG. B2 on hold; gas-loss term not approved. Cap 0.05 core-h. calib-elchin only via vm.sh, -j1, no rm, no push.

## 0. Core-h (ledger `ledgerR90.py`, `out/N2_T_R90_*.time`)
| item | what | s | core-h |
|---|---|---|---|
| build + unit tests | compile Soil_Bgc.o, ModelData.o, test (x3: two test-file fixes), links, unit runs, regression link/run, prep | 34.4 | 0.0096 |
| bit-identity | 4 site copies, 4 x 75-yr continuations (15.4 s each, 1 core), cmp | 62.1 | 0.0173 |
| misc | dry-run of the patch, cwd re-run of bnf_v5q, listings (estimated, booked as `misc_unbooked`) | 4.0 | 0.0011 |
| figures | figR90.py on the VM (fig 179-180) | 1.3 | 0.0004 |
| **total** | | **101.8** | **0.0283 of 0.05** |

## 1. Design (all PROVISIONAL; headers follow the WinterNmin.h / RescaleMode.h pattern: process-wide inline namespace variables parsed in ModelData, FATAL on invalid input, key absent resets to the default)

### T1 AVLNPERC (`include/AvlnPerc.h`, `n_avln_perc`)
- Flux interface i -> i+1, monthly rate, recomputed at every derivative evaluation from the current state:
  `F_i = r * AVLN_i * Q / (liq_i + Q + [i == 0] * Q_over)` (g N m-2 month-1); Q = monthly infiltration `m_soi2l.qinfl` (mm month-1), liq_i = layer liquid water = theta_liq * dz (mm), i.e. the expert's `r*AVLN_i*q/(theta_liq_i*dz_i + q*dt)` with dt = 1 month.
- r = `avln_perc_r` in [0, 1]: mobility factor; **required when on, no value chosen** (r = 1 used only in tests).
- F_i = 0 unless both layer i and i+1 are unfrozen (ts > 0, or thawed share > 0 under thawfrac_decomp 1) and the top of layer i+1 is above `avln_perc_maxdepth` (m, default none).
- Layer-0 outflow: the denominator also holds the overland water of the same month, so the layer-0 AVLN is shared between overland and percolation in proportion to their water fluxes; the legacy overland leaching term (times the T4 `fnloss_over_factor`) is unchanged, which keeps r = 0 identical to off.
- No flux out of the bottom unfrozen layer: that N leaves only through the existing drainage leaching (nothing new leaves the column).
- `dAVLN_i += F_(i-1) - F_i` in `deltastate` (added only when non-zero, so off cannot flip a -0.0); column sum 0; ORGN untouched.
- `avln_perc_qmode` = 1 only: Q at every unfrozen interface (an upper bound: infiltrated water assumed to pass all thawed layers in the month). A per-interface Richards flux is not stored (Richards `percolation[]` is a per-layer net change); storing one needs EnvData/Richards changes and a full rebuild (not done; kept general for a later qmode 2).

### T2 AVLNPOOL (`include/AvlnPool.h`, `n_avln_pool`, requires `n_rescale_mode 1`)
- Pool P, recomputed every evaluation: contiguous layers from the first organic layer below the moss (type 1 or 2, index >= 1) down while organic, unfrozen and above `avln_pool_maxdepth`; never L0, never mineral layers, never across a frozen layer.
- Per layer (thawed part, same inputs as getNetmin) gross G_i and immobilisation I_i from `bageq::split`. I = sum_P I_i, G = sum_P G_i, A = sum_P max(0, AVLN_i). Net demand D = I - G; allowed = `limitedExtraction(D, A, n_extract_tau)` (the same G1 helper as mode 1); shortfall S = D - allowed >= 0.
- Shortfall shared in proportion to each layer's immobilisation demand: `net_i += S * I_i / I`. ORGN of each layer changes by its own -net_i.
- AVLN draw in proportion to AVLN: pool net change N = sum_P net_i; layer i's AVLN changes by N * A_i / A, i.e. a between-layer transfer `x_i = N A_i/A - net_i` (sum_P x_i = 0) added in `deltastate` when non-zero.
- Outside P the mode-1 own-AVLN limit is kept; the frozen-part (WINTERN) net stays per layer. A one-layer pool reduces exactly to mode 1 (unit-tested).
- Independent of T1 (both on: unit-tested conservation).

### T4 FNSPLIT (`include/FnlossSplit.h`)
- `drainage = fnloss * fnloss_drain_factor * dzAVLN/totdzliq * qdrain`, `overland = fnloss * fnloss_over_factor * AVLN0/liq0 * qover` (then the existing supply cap and layer split).
- Defaults 1.0 each (finite >= 0); the factor sits right after fnloss so `x * 1.0 == x` keeps the evaluation exact.
- Reported separately: both factors written to stderr once by ModelData when either != 1 (`FNSPLIT (section 90): fnloss_over_factor = ..., fnloss_drain_factor = ...`), recorded in config_record.js, and the per-step parts are in `leach_over` / `leach_drain` (unit-tested separately). No new output variable (would need a spec/Runner change; decision 4).

### Dead moss N (code read, requested by the expert)
`ltrfln[i] = abvlfn + bd->m_v2soi.mossdeathn + rtlfalfrac[i]*blwlfn` is placed on the litter layer = first non-moss (fibric) layer, i.e. **dead moss N enters L1 as ORGN litter, not L0** (Soil_Bgc.cpp ~1702-1712). L0 AVLN therefore comes from the deposition/BNF input (tk_ninput_layer 0), not from moss death.

## 2. Tests (`tests/unit/test_avln_perc_pool_s90.cpp`, suite `avln_perc_pool_s90`): 9/9 cases, 253/253 assertions
1. off identity: keys absent parse to off / 1.0; explicit factors 1.0 and T1 with r = 0 reproduce off bit for bit (deltas, netnmin, avlnlost, leach_over/leach_drain, sign bits), for modes 0 and 1, three N regimes, with and without frozen layers.
2. T1 per-layer delta = F(i-1) - F(i) of the bounded form; ORGN, netnmin, avlnlost unchanged; column N closure; linear in r; layer-0 fraction Q/(liq+Q+Qover).
3. T1 no flux into or out of frozen layers; bottom unfrozen layer passes nothing; maxdepth.
4. T1 single-column pulse (pure flux, monthly explicit steps): the front reaches layer k in month k, mass conserved to 1e-14, layer 0 keeps (liq/(liq+Q))^m; frozen floor at layer 3 holds the pulse in layers 0-2.
5. T2 pool mask: excludes L0 and mineral layers, stops at a frozen layer, maxdepth, two moss layers, no organic horizon.
6. T2 per-layer budget: d(ORGN_i + AVLN_i) changes by exactly x_i; sum x = 0; outside-pool layers equal mode 1; AVLN draw proportional to AVLN; FATAL without n_rescale_mode 1.
7. T2 severe shortfall: pooled net = -A/tau; each layer's immobilisation reduced; one-layer pool == mode 1; unlimited case equals mode 1 nets; T1+T2 together conserve.
8. T4 factors act on their own terms; leach_over / leach_drain separately; closure.
9. Validation (r required, ranges, types, qmode, pool needs mode 1, factors >= 0) and the report line.
Regression (`regrUT90.sh`): 14 N-cycle suites incl. rescale_mode_s85, winter_nmin_s83, leach_v5q, leachcurn_v5q, fixes_v5k/v5n, layern, root_n, restart_carry, bnf_restart_warn: 102/104 cases pass from b90/; the 2 failures are bnf_v5q output_spec file-path checks that pass 14/14 when run from tests/unit/ (cwd, unrelated). Two test-file fixes during the work (fixture AVLN too low: nimmob grows with AVLN, so 0.01-0.1 g N m-2 layers mineralised; and a "no-limit" case that was in fact limited); the model code was not changed between runs.

## 3. Bit-identity evidence (`data/dataN90_identity.json`, fig 180)
Build b90 = b85 objects + patched Soil_Bgc.o / ModelData.o + b87 RestartData.o (`-DGIT_SHA=""`, as the outputs record), binR90 md5 c98430c0fb0bc9bb9b4d9fc3bbcb181a; baseline binR87 md5 05b10e157420e70eec2decb5629c7091. 75-yr continuations (`TEM_EQ_FROM_RESTART=1 -p 0 -e 75`) of copies of the N2_T_R89_C_K restart (md5 6cb576da...), its config (n_rescale_mode 1, n_don_leach 1 sol 0.022, bnf 0.6, fnloss 0.01, thawfrac 1):
| run | binary | keys | 25 output files vs I0 (config_record.js excluded) |
|---|---|---|---|
| I0 | binR87 | absent | baseline |
| I1 | binR90 | absent | 24 identical; run_status.nc differs only in total_runtime (15 vs 16 s) |
| I2 | binR90 | fnloss factors 1.0, n_avln_perc 0, n_avln_pool 0 | 25 identical |
| I3 | binR90 | n_avln_perc 1, avln_perc_r 0 | 24 identical; run_status.nc runtime only |
Identical: restart-eq.nc, all yearly/monthly nc (AVLN, ORGN, NPP, GPP, NLOST, DONLOST, ...), bageq_layer.csv, energy/water/moss daily csv. run.log differs only in the site path and "Total Seconds". No run with a switch on was made (not approved).

## 4. (c) Permanent same-stage reference
**N2_T_R89_C_K** (2000-yr no-change B1 control, §89): binR85 (md5 5c0273ef...), the S11 config with only bnf_asym 0.6 and fnloss 0.01 as in F1 (B1 arms differ only in those two), restart `sites2/N2_T_R89_C_K/output/restart-eq.nc` (md5 6cb576da475c7a12e765ab88f2a3894a). Window values y1901-2000: NPP 112.2, net min L1-5 0.078, gain 0.099. All later blocks are scored as deltas against this control at the same stage (or an equivalent control rerun with the block's own binary when the binary changes; binR90 reproduces it bit for bit with all switches off). Recorded in the PREREG (§7 there).

## 5. (d) PREREG
`regs88/PREREG_stageB_s88.md` §7 appended: the AVLN band (organic layers L1..last organic, excluding layer-0 live moss, µg N/g from layer bulk density, wide band 2-24 µg N/g extractable, a flag not a gate) is **APPROVED** (Elchin, t312s2586); the other PREREG items stay PROVISIONAL.

## 6. Decisions for Elchin
1. Scored screen off / T1 / T2 / T1+T2 (not approved; proposed): same stage as CK (off = CK itself, already run), 3 new arms T1 / T2 / T1+T2 with binR90, eq 2000 yr at about 480 s = 0.13 core-h each, about 0.41 core-h incl. scoring (more if r is bracketed: +0.13 per extra r); or a 300-yr pre-screen first (about 0.06 core-h for 3 arms). Needs values: r for T1 (proposal: a bracket 0.1 / 0.3 / 1.0, no literature value) and the pool depth for T2 (default whole thawed organic horizon).
2. Two optional 0-core-h output-only checks (not approved): (1) whether the ORGN gain goes mainly to the mineral layers; (2) whether bulk soil C:N trends toward litter C:N over 2000 yr.
3. T1 water flux: keep qmode 1 (monthly qinfl at every unfrozen interface, an upper bound) for the screen, or fund a per-interface Richards flux store (EnvData + full rebuild, cost not estimated).
4. T4: add output variables for the overland and drainage AVLN loss (spec/Runner change) or keep the log line + config record.
5. Port to production tree / adoption: not requested; switches stay local in wt (commit, no push).

## 7. Slips
- None of the rule types: no rm (every replaced file was moved to `_aside/`: b90/src/_aside/*.orig, b90/_aside/t2, t3, src/init/_aside/s90v1, s90v2, box figs/_aside), no push, no parameter edits, no scored runs, -j1 only.
- Two unit-test design errors (wrong fixture assumptions) cost two test recompiles (about 14 s CPU, booked).
- About 4 s of quick commands were run outside the step wrapper and booked as an estimate (`misc_unbooked`).
- anB89.py (missed in §89) committed now as `regs89/src/anB89.py`.
