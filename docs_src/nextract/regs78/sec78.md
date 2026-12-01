## §78 REGS1: regression stage 1 on CMT06, union build, config AS WRITTEN is the primary reference (0.5547 / 0.60 core-h, local only, nothing adopted)

Request (Elchin, widget t293s2421; decision t295s2437 "make as-written primary if X3 used the moss keys"; calibration-expert points a-e folded in). Mode 1 = `nimmob_thawshare 1` stays a CANDIDATE; X3 fl0.03 stays the record.

### 0. Branch taken and the evidence (read-only, `~/cal-cmt06`)
**Branch: AS-WRITTEN PRIMARY (the X3 records confirm the moss keys were active).**
* X3 fl0.03 was **not** run with the kit-pinned `5a55bb53 / fefa5558...` (the expert's inference) but with `~/cal-cmt06/bin_v4/dvmdostem_v4_43c28e8f`, md5 `7b850dc11241adaf743fd83179daba6d` (`WORK_NOTES_CMT06_fixAB_recal.md` s9; `j4/runs/R0_X3_fl03/metrics.json` `binary_md5` agrees; case.json md5 575c1846, ov.json md5 03575a57).
* The stage-1 `config_record.js` of that run shows: `thermal_solver 1`, `moss_water_scheme 1`, `moss_tc_scheme 2`, `moss_dyn 0`, `org_tc_scheme 1`, `snowmelt_heat_cap 1`, `richards_ksat_harmonic 1`, `richards_lowsat_deriv_fix 1`, `deep_carbon 1`, `energy_diag 1`, `rhmoistfrozen_override {}`. That binary implements all of them (the expert's config values were right, the binary id was not). X3 closure with them on: Enth max residual 2.7e-8 W m-2, C max annual 0.0119, water 0.06 %P.
* **Consequence (the lineage finding): X3's thermal fit is a fit of the NEW schemes (enthalpy solver, moss water 1, moss tc 2, org tc 1, snowmelt heat cap 1).** The record-lineage binaries `binP71/binM1RND/binROOTTF/binP29CNN` (p71/p75 trees, `-std=c++11`) ignore all 28 `model_settings` keys listed in `prepR78.py` (`NEW`, silently, unknown keys are not an error), so the s63-s76 thermal states (ALD 0.794 m, JJA T5 6.13 C on the F1 start) were computed under the legacy thermal physics that X3's fit does not describe.

### 1. ALDGAP (0 core-h, no runs): ALD 0.609 vs 0.794 m and JJA T5 -1.45 K
* Same F1 restart-eq, same config, same fixed 1 cm moss (moss_dyn 0), mode 0: record binary ALD 0.794 m, JJA T5 6.13 C; union build ALD 0.609 m, 4.68 C. The only difference is which keys the binary implements. **s76's "lineage difference" is sharpened: it is the thermal key set, not the code base as such.** Not caused by `moss_dyn` (0, the same fixed 1 cm), `rhmoistfrozen_override` (`{}`) or `energy_diag` (diagnostic only; not isolated by a run here). The candidates are the seven keys `thermal_solver 1` (documented ALD effect 0.07-0.46 m, "calibration invalidated"), `moss_water_scheme 1`, `moss_tc_scheme 2`, `org_tc_scheme 1`, `snowmelt_heat_cap 1`, `richards_ksat_harmonic 1`, `richards_lowsat_deriv_fix 1`.
* **Which key does what cannot be isolated without runs.** Isolating runs (union binR78, F1 restart-eq, sp40, same spec, one change each): R-all-legacy (all seven off; expect 0.794 if the keys explain everything; NOT guaranteed bit-equal to the record binary, see R2a below), then seven single switch-backs from the as-written config. 8 runs x about 20-25 s = about **0.04 core-h** (0.03-0.05). Not run (the task said 0 core-h; 0.0453 core-h are left).
* New evidence from this section, F1 chain re-equilibrated under the as-written keys: ALD 0.634 m (sp y21-40; 0.664 eq y900-999), JJA T5 4.25 C. The s76 figure 0.609 was the same keys applied to a restart-eq that had been spun up under legacy thermal.
* Does the as-written build reproduce X3's T5 and ALD? Qualitatively yes, X3 'win' (own params, tr window): JJA T5 4.35 C, ALD 0.560 m (yearly ALD flips between 0.51 and 0.61, layer-quantised), 'late' 5.09 C / 0.777 m. As-written A: 4.25 C (-0.10 K), ALD 0.63-0.66 (one layer step above X3 win). Record legacy: 6.13 C (+1.8 K), 0.794 m. Caveat: X3 has its own parameter edits (snwdenmax 250, nfactor, cmax, ...), another forcing window and F1 is the older calibration restart; this supports "the new schemes", it is not a reproduction. fig149.

### 2. Builds and tests (R0, R1)
* R0: new build dir `~/tem-dev/nextract/b78` (git-archive of wt HEAD 68cd3e21 + `external/` copied from wt; first attempt failed in 6 s because `git archive` omits the submodule dirs Fireweed/Burnup: counted). `-std=c++20 -Werror` build OK; `bins/binR78` md5 `c8c0abee2f1a7eb95398c6306931ae91`. Compile CPU 8.11 + 214.36 s (real 108 s on 2 cores).
* R1: unit suite **664 cases, 664 passed, 0 failed (659 + the 5 `nimmob_thawshare` cases)**; assertions 4,811,977, 4,811,969 passed, **8 failed = the same 8 expected-failure assertions as the s74 baseline, no new xfail**. Build+run 551.4 CPU s (real 282.6 s). Not run (cap): the `--order-by=rand` repeat and the stand-alone `test_rounddiag_v5q`.
* R2a (TVC_Warming_nfeed, 20+75 yr, binR78 with the 28 new keys absent, with and without `energy_diag`, vs binP71 OFF): **NOT bit-identical (0/4)**. Differences are small (ALD 3e-5 relative, GPP 0.2 %, NINPUT mean +0.5 %, HG variables NaN vs 0). Cause not isolated (other key defaults or code differences between the p71 tree and wt HEAD). The CMT06 legacy-key F1 chain (R2 continuity) was not run (cap, 0.13 core-h).

### 3. R4 gate set, F1 start, union as-written (A = mode 1 off, B = `nimmob_thawshare 1`; pr100 + eq1000 + sp200; `FA`, `FB`; fresh sites `N2_T_R78_FA/FB`, params copies of RBLD_F1, spec of MNPP_U0 for the thermal outputs)
Health: both exit 0, `run_status` 100, giveup diag empty, safety-net lines A 7 / B 3 (B no worse than A). **INITA and B6 were not run (cap): only one of the three CMT06 starts is covered.**

R3 closure (final model year of each stage and the first year excluded):

| item | tolerance | A off | B on | verdict |
|---|---|---|---|---|
| N per-year max abs, eq / sp (gN m-2 yr-1) | <= 1e-3 | 3.27e-4 / 3.14e-4 | 2.85e-4 / 2.15e-4 | pass |
| N cumulative over eq 1000 yr (restart store change - flux, g N) | <= 2e-2 | -4.85e-3 | +3.56e-3 | pass (inside the M1RND round-off envelope, max 6.6e-3) |
| C per-year max abs eq / sp (gC m-2 yr-1) | <= 0.01 | 0.01081 / 0.01305 | 0.01037 / 0.01310 | **FAIL as pre-set** (mean residual -4e-6..1.6e-3: no drift; the excess is the float32 quantum of the soil C stock, 1.19e5 gC, ulp 0.0078; X3 itself shows 0.0119 / 0.0111) |
| water max annual %P (water_daily.csv), pr / eq / sp | <= 0.1, |B-A| <= 0.005 | 0.0029 / 0.00024 / 0.00072 | - / 0.00029 / 0.00068 | pass |
| energy max abs res (J m-2 day-1), 474,500 days | <= 1e-2 | 1.26e-3 | 1.31e-3 | pass |
| unattributed / fallbacks | 0 / 0 | 0 / 0 | 0 / 0 | pass |

The C tolerance was set from the harness (95 yr, smaller stocks) and was not changed after the fact: it is reported as a FAIL with its cause. Whether to set a float32-aware C tolerance (e.g. 0.015) is Elchin's decision.

Gates, eq y900-999 (ON vs OFF); sp y181-199 in brackets where it differs in kind:

| quantity | A | B | B-A | verdict |
|---|---|---|---|---|
| NPP (gC m-2 yr-1) | 123.62 | 122.95 | -0.54 % | pass (+-5 %) |
| GPP | 274.8 | 274.2 | -0.22 % | pass |
| VEGC (gC m-2, December) | 407.06 | 407.80 | +0.18 % | pass |
| VEGNTOT | 7.260 | 7.279 | +0.26 % | pass |
| LAI | 1.099 | 1.100 | +0.10 % | pass |
| soil C | 118,585 | 118,566 | -0.02 % | pass |
| ORGN | 2313.2 | 2323.1 | +0.43 % | pass |
| organic share (NUPTAKEORG/(ST+LAB)) | 0.885 | 0.896 | +0.011 | B 0.006 above the 0.89 limit (0.82 +- 0.07): flag |
| **NETNMIN (gN m-2 yr-1), band 0.3-0.9, toward 0.42** | **0.117** | **0.080** | **-32 %** | **FAIL as pre-set: A is already outside the band and B moves AWAY from 0.42** |
| NIMMOB | 0.17 | 12.0 | - | not a flux (dimensionless month-mean fraction summed over layers, s54 correction); not scored |
| AVLN | 0.377 | 0.326 | -13.6 % | info |
| NLOST | 0.485 | 0.470 | -3.1 % | info |
| ORGN slope last 200 yr (gN yr-1) | 0.1175 | 0.1310 | +11 % | marginal: "no worse than A" not met; both still rising at yr 1000 |
| all 10 PFT-compartment VEGC entries with mass > 0.01 | | | 0.88-1.06 x A | pass (within x2) |

R5 layer gate: eq 19 layers in all 1000 yr in both arms, 0 switches (last 100: 0): **pass**. sp: A 4 switches (19 <-> 21 layers, about sp yr 35 and 124; 2 in the last 100), B 0; not a mode-1 effect (the OFF arm switches); outside the eq gate.

R6 T5 / ALD (B - A; pass <= 0.1 K and 2 cm; **REVIEW 0.1-0.5 K and 2-5 cm (new band)**; fail beyond):

| window | dALD (cm) | dT5 JJA | dT5 DJF | dT5 ann | dT50 ann | dT100 ann |
|---|---|---|---|---|---|---|
| eq y900-999 | +1.8 pass (close) | +0.018 pass | +0.048 pass | +0.023 pass | +0.021 pass | +0.020 pass |
| sp y21-40 | +1.3 pass | +0.009 pass | +0.006 pass | -0.001 pass | +0.001 pass | +0.005 pass |
| sp y181-199 | -0.3 pass | -0.024 pass | **-0.138 REVIEW** | -0.066 pass | -0.060 pass | -0.058 pass |

Single years differ by up to 15-19 cm (ALD is quantised at layer boundaries and flips 0.51/0.61/0.75 m); the window means are the metric. The one REVIEW is a 19-year DJF mean with identical ALD, i.e. interannual noise from different snow years, not a systematic shift (the eq 100-yr windows agree to 0.05 K).

R9 runtime (2 parallel runs, 1 core each): A 480 s, B 484 s, **B/A 1.008 pass** (<= 1.05).

**Mode 1 effect under the two thermal key sets (same F1 start)** (fig150): record lineage (RBLD_F1 off vs M1RND_M1 on, legacy thermal): NETNMIN 0.200 -> 0.256 (+28 %, toward 0.42), NPP 134.2 -> 147.5 (+9.8 %). As-written: NETNMIN 0.117 -> 0.080 (-32 %), NPP -0.5 %. And off vs off: as-written A has NPP -7.9 %, GPP -6.8 %, NETNMIN -41 % vs the record-lineage F1. (Caveat: M1RND_M1 and RBLD_F1 are two separate record runs; configs differ by `nimmob_thawshare` and the rounddiag accumulator.) **The sign and size of the mode 1 effect depend on the thermal scheme set. The s48-s76 thaw-depth-dependent N conclusions are therefore PROVISIONAL**: the thaw-front pool analysis, the mode 1 effect size (incl. "net min toward 0.42"), ROOTTF's insensitivity and the moss_dyn collapse; all were measured at ALD 0.794 m under legacy thermal physics. They need re-running on the as-written thermal state before they support a decision.

**Stage-1 verdict (as pre-set, against the as-written primary):** unit/closure/layer/T5-ALD/runtime pass on F1; **fail: C closure tolerance (float32 floor), NETNMIN gate (B moves away from 0.42; A already outside the band)**; flags: ORGN slope +11 %, organic share 0.006 over. Not adoptable on this evidence; the legacy-thermal case for mode 1 does not transfer. Nothing is adopted.

### 4. Proposal only (no code): unknown or unimplemented config keys
Today an unknown `model_settings` key is silently ignored (28 of them in the F1 config for the record binaries; this hid the thermal-scheme change from s63 to s76). Proposal: at config load compare the keys against the list the binary implements; by default print one `WARNING: ignored config keys: ...` line to stderr and into `config_record.js`; with `strict_config 1` (or `--strict-config`) make it fatal. Add the implemented-key-set md5 to the run record next to the binary md5, so a ledger can show which keys were live.

### 5. What is left (not run, cap) and cost basis (union chain pr100+eq1000+sp200 on 1 core = 480 s = 0.133 core-h)
INITA off/on 0.27; B6 off/on (pr100+eq700+diag) about 0.19; CMT06 legacy-key F1 chain (R2 continuity) 0.13; R1 rand-order + rounddiag test 0.05-0.15; ALDGAP isolation 8 runs about 0.04; stage 2 (calib8, R7-R10) about 0.39. Left under the cap: 0.0453.

### 6. Slips and corrections
(1) First build failed (missing submodule dirs in `git archive`), fixed by copying `external/` from the wt; the 8.11 s is counted. (2) The first F1 chains (v1) used the RBLD_F1 spec, which has no ALD/TLAYER; noticed at 63 s, killed, moved aside to `~/tem-dev/hg_t2/_aside/N2_T_R78_FA_v1/FB_v1` (mv only), time files kept as `x_FAv1/x_FBv1` and counted (0.035 core-h). (3) First scoring script (`an78.py`) mishandled the 10x10 output grid fill values (-9999) and summed a stock (VEGC monthly) as a flux; its output `an78_FA_FB.json` (on the VM) is superseded by `an78b/an78c`, no number from it is reported. (4) No rm was used in s78. (5) Ledger convention: compile/unit entries are user+sys CPU seconds (real time was half); analysis CPU (66 s) is counted.

### 7. Ledger (core-h = sum WALL/3600, cap 0.60, phase REGS1)
compile 8.11 + 214.36 s = 0.0618; unit suite 551.4 s = 0.1532; R2a two TVC runs 32 + 35 s = 0.0186; killed v1 chains 63 + 63 s = 0.0350; F1 chains FA 480 + FB 484 s = 0.2678; analysis 66 s = 0.0183; **total 0.5547 / 0.60**.

### Files (s78)
`docs_src/nextract/regs78/`: `sec78.md`, `src/` (`ledgerR78.py`, `buildR78*.sh`, `prepR78.py`, `runR78a.sh`, `runR78b.sh` (v1, killed), `runR78c.sh`, `an78.py` (superseded), `an78b.py`, `an78c.py`, `exp78.py`, `figR78.py`), `data/` (`an78b_FA_FB.json`, `an78c_C.json`, `ser78.json`); figures `hg_t2_fig148_r78_arms.png`, `fig149_r78_x3_thermal`, `fig150_r78_mode1_effect`.
VM: `~/tem-dev/hg_t2/{bins/binR78, sites2/N2_T_R78_*, regr78/, dataN78/, out/N2_T_R78_*.time, _aside/}`.
