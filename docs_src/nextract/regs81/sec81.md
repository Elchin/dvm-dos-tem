# §81 X3ALD, WINTERMIN, TRBAG, SPINCONV (Elchin approved, widget t299s2481; local only, nothing adopted)

Build lineage: wt HEAD -> binR78 -> binR80b (bageq) -> **binR81** (md5 f2869f75..., adds one default-off driver switch, see Code change). X3 used bin_v4 43c28e8f. All runs on copies, fresh dirs `sites2/N2_T_R81_*`, no rm, no push, <=1 core per run.

## Core-h by item (ledger lines in `data/ledger81_lines.txt`)
| item | used | cap | note |
|---|---|---|---|
| X3ALD | 0.0073 | 0.01 | 1 run 24.7 s + 2 analyses; end-of-eq path (0.017) not run |
| WINTERMIN | 0 | 0 | code reading only (an81w.py is booked under TRB, existing output) |
| TRBAG (+ steering analyses (a)(c), an81w) | 0.0592 | 0.10 | 6 runs 23-58 s |
| SPINCONV | 0.0939 | 0.12 | build 9.2 s, tests 0.9 s, 3 x ~108 s, scoring ~1.7 s; B6 was NOT dropped (the eq rate was 0.215 s/yr, half the planned 0.41) |
Left: TRB 0.041, SPC 0.026 (0.024 after reserve; a measured +310 yr F1 extension would cost ~0.019, not run, see open items).

## 1 X3ALD: does the union build reproduce X3 fl0.03 (ALD 0.56 m, JJA T5 4.35 C)?
Yes, bit-identically in the tr stage. Run: binR80b (bageq key absent), COPY of X3's `stage1/restart-sp.nc` (md5 78decb4d...), X3's config (stage2a) and params/input copies, `-t 70`, metric window = X3's 'win' (tr years 0-9, 1901-1910; verified as mean ALD_by_year[0:10] = 0.5598).
| | union | X3 reported |
|---|---|---|
| ALD (win) | 0.5598 m | 0.5598 (0.56) |
| JJA T5 | 4.346 C | 4.35 |
| GPP / NPP / RHSOM / NETNMIN | 68.966 / 33.657 / 51.771 / 0.0331 | identical to X3's own output |
16 common output files byte-identical over 70 yr (0 differ). **Restart caveat**: X3's end-of-eq restart cannot be used directly: dvmdostem forbids eq/pr from a restart and the sp+tr rebuild from the eq restart costs sp200 + tr10 = 210 yr x ~0.25 s = 55-62 s = **0.017 core-h** (over the 0.01 cap), so I used X3's own end-of-SP restart (the tr window then starts from the same state as X3). The eq/sp stages of the union are therefore not tested against bin_v4 here (§78 lineage test: 0/4 identical in spin-up). The first analysis (`an81x3.py`) used the wrong window (the 1940-70 baseline: 0.696 m); disclosed, fixed in `an81x3b.py`.

## 2 WINTERMIN (0 core-h): why net_raw is exactly 0 January-April (wt `src/Soil_Bgc.cpp`)
* **Frozen soil scalar.** `deltac` (~2260-2320): `if ts<0 rhmoist = bgcpar.rhmoistfrozen` else `getRhmoist(sws..)`; `bgcpar.rhmoistfrozen = rmf_override_on ? rmf_override_val : chtlu->rhmoistfrozen` (line ~2049). As written `rhmoistfrozen_override {}` (off): the CMT06 value 0.1970639 (7th block of `cmt_bgcsoil.txt`, line 132 of the params copy). With `thawfrac_decomp 1` (as written) the layer value is `E = f*eth + (1-f)*efr`, `efr = rhmoistfrozen*rhq10(min(ts,0))`, and `thawshare = f*eth/E` (0 for a fully frozen layer). **So C decomposition continues in frozen soil at 0.197 x Q10-reduced rate; N does not.**
* **N gate (the cause).** `deltan` (~2398-2416) calls `getNetmin` with `rh = rhsum*tfd_thawshare[il]` and `ts_gate = (thawshare>0) ? 1 : ts`; `getNetmin` (~2993) returns 0 unless soilts > 0. A fully frozen layer (thawshare 0, ts<0) therefore has gross, immobilisation and net exactly 0. This is a hard temperature + thawed-share gate on the whole N sub-model, not a moisture or liquid-water limitation.
* **Does the liquid-water cube (`knmoist`) gate both gross and immob?** No. `knmoist = getKnsoilmoist(sws)` (line ~1774; ksoil = vsm^3 for vsm>0, ~3062) enters only `getNimmob` (which returns 0 if liq<=0). Gross min = a*rh*s uses `rh` (the moisture response `getRhmoist` on the C side, times the thawshare and ts gates), not knmoist. Immob = b*rh*s (b = micbnup*nimmob*decay) so it also scales with rh, but has the extra knmoist factor. Both are zero in frozen layers through rh*thawshare and the ts gate.
* **Is the layer frozen in those months?** From existing output (an81a.json, sp y21-39, humic layer T Aug..Jul, F1): 2.39, 0.17, -1.43, -3.22, -5.4, -6.65, -7.52, -8.02, -7.53, -4.88, 0.0, 2.27 C. Fraction of years with T<0 is 100 % for Oct-May (0.58 for Jun, 0 Jul/Aug). INITA and B6 are the same. Gross and immob are confined to Jun-Oct (monthly gross L1-5, F1: Aug 0.233, Sep 0.137, Oct 0.027, Nov 0.006, Dec 0.001, Jan-Apr 0, May 0.008, Jun 0.143, Jul 0.256 g N m-2 month-1; fig158).
* **Existing default-off switches.** `rh_frozen_mode` exists (v5q-rh-frozen, `ModelData.cpp` ~614-625, `Soil_Bgc.h` 252/282; default 0, as written 0; requires thawfrac_decomp 1). Mode 1 = Schaefer-Jafarov unfrozen-water rate above the permafrost table (`rhFrozenEfr`) and it changes only `efr`, i.e. the C respiration of the frozen part; with f=0 thawshare stays 0, so **it does not open the N gate**. `rhmoistfrozen_override` only rescales the same frozen C rate. `nimmob_thawshare` modes 1 and 2 act only on partly thawed layers (line ~2407). **No existing switch allows winter N mineralisation**; it would need a new default-off code change (e.g. let `getNetmin` use the unfrozen-water/frozen share of rh instead of the ts>0 gate). Not done (no physics change).
* **What the model respires with no N counterpart (existing output, A arms, sp y21-39):** annual RHSOM F1 142.3 / INITA 151.2 / B6 149.3 gC; seen by the N routine (thawed share) 67.6 / 71.6 / 63.5; **52 / 53 / 57 % of respired C has no N flux**; Nov-Apr is 30 / 30 / 32 % of annual RHSOM.
* **What Shaver's winter mineralisation implies.** Shaver et al. (Table 5.2 text): buried-bag net min is positive on the annual Aug-Aug basis (0.43 sedge, 0.42 tussock); net immobilisation occurs in the growing season and net mineralisation only in winter; net min is about one third of plant need. Hence in the field the winter net term must exceed 0.42 (growing season is net negative), and the model, which has exactly zero N flux in Oct-May layers, cannot produce it by construction. The model's thaw-season immob/gross is 0.64-0.86 (L1-5, plain) which is consistent with Shaver's growing-season net immobilisation. **The anomalous term is the missing frozen-season gross mineralisation**, not the immobilisation. Illustration (`an81w.py`, NOT a model result, upper bound): the frozen-season respired C (74.7 / 79.5 / 85.8 gC) carrying the thawed-season gross N:C (gross/rh = 0.0126 / 0.0223 / 0.0108 g N g-1 C) would mineralise 0.94 / 1.82 / 0.92 g N m-2 yr-1 gross (net 0.33 / 0.36 / 0.33 at the thawed-season immob fraction), i.e. the same order as the 0.42 target, with the caveat that much of that C is respired in deep permafrost-influenced layers of lower N:C. No observed gross/immob values exist in `ref/`, so the comparison is only qualitative.

## 3 TRBAG: Aug-Aug bag-equivalent, transient over the Shaver 2014 years
Windows (`ref/` Table 5.2): Sag River wet sedge 1985-1989 (bag years Aug 1985-Jul 1990, n=5, obs 0.43); LTER acidic tussock 1990-2006 (bag years Aug 1990-Jul 2006, n=16, obs 0.42). tr year 0 = 1901. F1 and INITA from the sp restart copy, tr 106 yr; B6 from the eq restart copy, sp200 + tr106; `bageq_diag 1`; csv years 1985-2006. g N m-2 yr-1, mean ± sd over bag years. **Scored = net_raw (before the inorganic-N budget limit); the NETNMIN column and the limit-generated column are context and not scored.**
| arm | window | humic | fibric | L1-5 (scored) | L1-5 / obs | std NETNMIN L1-5 | limit-generated | yrs net_raw<0 |
|---|---|---|---|---|---|---|---|---|
| F1 A | TUSS (obs 0.42, n=16) | 0.018 ± 0.012 | 0.077 | 0.095 ± 0.013 | 0.23 | 0.095 | 0.000 | 0 |
| F1 A | SEDGE (obs 0.43, n=5) | 0.022 ± 0.008 | 0.075 | 0.098 ± 0.007 | 0.23 | 0.101 | 0.003 | 0 |
| F1 B | TUSS (obs 0.42, n=16) | 0.008 ± 0.001 | 0.045 | 0.053 ± 0.076 | 0.13 | 0.072 | 0.019 | 1 |
| F1 B | SEDGE (obs 0.43, n=5) | -0.062 ± 0.156 | 0.060 | -0.002 ± 0.155 | -0.01 | 0.076 | 0.078 | 1 |
| INITA A | TUSS (obs 0.42, n=16) | 0.017 ± 0.006 | 0.141 | 0.158 ± 0.020 | 0.38 | 0.159 | 0.000 | 0 |
| INITA A | SEDGE (obs 0.43, n=5) | 0.041 ± 0.049 | 0.135 | 0.178 ± 0.062 | 0.41 | 0.192 | 0.015 | 0 |
| INITA B | TUSS (obs 0.42, n=16) | 0.014 ± 0.005 | 0.108 | 0.122 ± 0.020 | 0.29 | 0.122 | 0.000 | 0 |
| INITA B | SEDGE (obs 0.43, n=5) | -0.051 ± 0.093 | 0.096 | 0.043 ± 0.105 | 0.10 | 0.121 | 0.078 | 2 |
| B6 A | TUSS (obs 0.42, n=16) | 0.009 ± 0.002 | 0.053 | 0.062 ± 0.007 | 0.15 | 0.062 | 0.000 | 0 |
| B6 A | SEDGE (obs 0.43, n=5) | 0.015 ± 0.009 | 0.048 | 0.064 ± 0.013 | 0.15 | 0.080 | 0.016 | 0 |
| B6 B | TUSS (obs 0.42, n=16) | 0.007 ± 0.001 | 0.044 | 0.051 ± 0.006 | 0.12 | 0.051 | 0.000 | 0 |
| B6 B | SEDGE (obs 0.43, n=5) | -0.059 ± 0.152 | 0.042 | -0.017 ± 0.151 | -0.04 | 0.056 | 0.073 | 1 |

Findings: (i) A arms: L1-5 net_raw 0.062-0.178, i.e. 0.15-0.41 of 0.42/0.43 (2.4-6.7x below); the humic layer (primary comparator) is 0.009-0.041 (4-10 % of obs); fibric carries most of L1-5. (ii) B arms (mode 1 on): in the tr windows net_raw is positive in most years and the TUSS means are 0.56 (F1), 0.77 (INITA) and 0.82 (B6) of the A arm; isolated years are strongly negative (F1_B 1987 -0.279, 2003 -0.232; INITA_B 1987 -0.083, 1988 -0.059; B6_B 1987 -0.288) and the limit generates about +0.3 in those years (SEDGE window mean limit-generated 0.073-0.078). Blackhole months 0 % (A) and 0.38 % (F1 B, B6 B). (iii) **Correction to §80**: the statement "B net_raw about 0 or negative, NETNMIN held up by the limit" described sp y21-39 from the end-of-eq restart (an early-sp transient, where it still holds: limit-generated +0.085..+0.120 = 104-163 % of NETNMIN). After sp200, in the tr windows it is true only in isolated years. The conclusion about the gap to 0.42 is unchanged. Figure 157.

### Steering (a): monthly gross and immob (A arms, sp y21-39 Aug-Jul, existing output; fig158)
| arm | layers | gross | immob | net_raw | immob/gross plain | immob/gross eff |
|---|---|---|---|---|---|---|
| F1 | humic | 0.424 | 0.318 | 0.030 | 0.75 | 0.84 |
| F1 | L1-5 | 0.812 | 0.519 | 0.100 | 0.64 | 0.71 |
| INITA | humic | 0.758 | 0.653 | 0.057 | 0.86 | 0.90 |
| INITA | L1-5 | 1.403 | 1.077 | 0.176 | 0.77 | 0.82 |
| B6 | humic | 0.364 | 0.264 | 0.020 | 0.72 | 0.86 |
| B6 | L1-5 | 0.671 | 0.431 | 0.063 | 0.64 | 0.76 |
Monthly series per arm and layer set are in `data/an81a.json`. Both terms vanish together outside Jun-Oct; the thaw-season ratio is plausible, the missing frozen-season gross is the anomaly (section 2). Plant N uptake in the model (sp): inorganic 2.08 / 2.06 / 1.71, organic 1.84 / 1.74 / 1.61; net_raw / inorganic uptake 0.026 / 0.046 / 0.019. Shaver's "net min about one third of plant need" would imply a need of ~1.3 g N m-2 yr-1; the model uptake is 2.5-3x that (caveat: includes NORG).

### Steering (c): budget limit and safety net conserve N; the B-arm NETNMIN it generates
`n_safetynet_conserve` is 2 in the as-written config (F1 `config.js` line 137; X3 also 2): Fix L1 (N owed after a safety-net event is debited from ORGN/AVLN: `conserveSafetyNetN`/`payNDebt`) + double-precision soil accumulation; TOL-N rescore max |r_N| <= 2.7 ulp32. The inorganic-N budget limit (`deltan` ~2455-2495: when avlnlost<0, `nminadj = totnextract - avlninput - totdzavln`, `rescaleNetNmin()` lines 51-63; guard G3 `n_netnmin_rescale_guard` default 0) rescales the layer netnmin; in `deltastate` ORGN -= netnmin and AVLN += netnmin, so the rescaled term is a pure ORGN->AVLN transfer: **N is conserved by construction, but the rescaled amount is not backed by decomposition flux.** Generated amount (net_post - net_raw, L1-5): B arms sp y21-39 +0.1095 (F1), +0.1201 (INITA), +0.0849 (B6) g N m-2 yr-1 (104-163 % of NETNMIN; 5-6 % of plant inorganic uptake; 2.5-3.7 % of rows rescaled; concentrated in Oct-Dec, Oct +0.056 / +0.083 / +0.062); in the tr windows 0.000-0.019 (TUSS) and 0.073-0.078 (SEDGE, driven by 1987/88). It stays out of all scored metrics (net_raw is scored).

## 4 SPINCONV: eq extended by 500 yr (mode 1 off, A arms)
Method: a default-off switch in `TEM.cpp` (env `TEM_EQ_FROM_RESTART`), with the eq-stage restart load added. Without the env var the original asserts fire (tested, rc 134). Runs on COPIES of the end-of-eq restarts (F1 N2_T_R78_FA, INITA N2_T_R79_IA, B6 N2_T_R79_BA), `-p 0 -e 500 -s 0 -t 0`, yearly output. Continuity at the join: MINEC step -17.9 -> -16.1 (F1), -10.9 -> -12.0 (INITA), -36.3 -> -37.9 (B6) gC m-2 yr-1; ORGN relative jump <= 8e-5. Drift = |OLS slope x 100| / mean, per 100-yr window (L2 gate quantity of tol80_defs.md TOL-L, unchanged: total soil C and total soil N <= 0.5 %/100 yr; L1 layer-count gate).
| arm | window | MINEC drift %/100 yr | total soil C | total soil N | L1 | L2 | gate |
|---|---|---|---|---|---|---|---|
| F1 A | before (eq yr 901-1000) | 2.231 | 2.038 | 0.497 | pass | fail | FAIL |
| F1 A | after (yr 1401-1500) | 0.934 | 0.855 | 0.548 | pass | fail (C, N) | FAIL |
| INITA A | before | 2.231 | 2.038 | 0.124 | pass | fail | FAIL |
| INITA A | after | 0.985 | 0.900 | 0.129 | pass | fail (C) | FAIL |
| B6 A (eq 700 yr before) | before (yr 601-700) | 3.621 | 3.343 | 0.104 | pass | fail | FAIL |
| B6 A | after (ext yr 401-500) | 1.710 | 1.604 | 0.115 | pass | fail (C) | FAIL |
Extension blocks (MINEC, %/100 yr, +100 ... +500): F1 -1.862, -1.580, -1.306, -1.102, -0.934; INITA -1.875, -1.603, -1.354, -1.158, -0.985; B6 -3.137, -2.688, -2.319, -1.991, -1.710. The convergence is real and monotone, a bit faster than the free prediction (predicted 1.04 / 1.08 / 1.80). Measured exponential tau on soil C: 576 / 612 / 681 yr (prediction 656 / 676 / 716). **The L2 gate does not pass after +500 yr.** From the measured tau a further ~**+310 (F1), +360 (INITA), +790 (B6) yr** would be needed for soil C <= 0.5 %/100 yr (0.215 s/yr: 0.019 / 0.022 / 0.047 core-h); F1 soil N drift is +0.548 and rising slowly (0.497 -> 0.548; the blocks go 0.522, 0.528, 0.542, 0.547, 0.548), so F1 N would still fail 0.5 on its own and needs a separate look. INITA layer count flickers between 19 and 21 (2 changes in the last window, 8 before) but the modal count is stable (L1 passes). Figure 159.

## Code change (disclose) and slips
* `src/TEM.cpp`: three edits, default off. The first two make the main assert and the eq-stage assert depend on `getenv("TEM_EQ_FROM_RESTART") != NULL` (this removes the "Cannot run EQ years when restarting" abort only when set); the third runs, in the eq stage, `update_from_ncfile` + `verify_logical_values` + `set_state_from_restartdata` when a restart is given and the env var is set. Off-state: identical behaviour (assert tested). On-state tested with `-e 3`. Not a physics change; physics untouched; the switch is a driver convenience for this test only; nothing adopted.
* Slips: (1) X3 window: first analysis used the wrong window (0.696 m vs 0.5598), found and fixed (an81x3b); (2) an81s0.py crashed on negative MINEC drift (an81s0b); (3) the `an81x3.py` KeyError on yearly NETNMIN (fixed in an81x3b); (4) the §80 `scp` slip was reported earlier; all §81 transfers used `vm.sh` + heredoc (`put81.sh`), no Auto-review block occurred; (5) the earlier SPINCONV planning rate (0.41 s/yr eq) was wrong for the lean yearly output, which is why B6 fits.
* The test site `N2_T_R81_S_TST` is a leftover 3-yr continuation test, not scored.

## Open items for Elchin
1. Winter N: decide whether to implement a default-off winter N mineralisation scheme (code change; the C side `rh_frozen_mode 1` already exists, the N gate does not). Illustration only; no run.
2. Layer gate: confirm that TOL-L's mineral soil C drift criterion needs ~+300 to +800 more eq years at the as-written setup (L2 fails at 1500 yr for all arms), or whether to redefine the gate; F1 soil N drift is increasing slowly.
3. EQ rate: eq +500 yr costs ~0.027 core-h per arm (0.215 s/yr) with a lean spec.
